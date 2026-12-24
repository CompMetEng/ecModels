"""Performance of an ecYeastGEM model, written to ``output/metrics.json``.

    python metrics.py                                  # models/ecYeastGEM.yml
    python metrics.py models/ecYeastGEM_stage2.yml     # before tuning

The error (``rmse``) is the distance that the tuning minimises, without its
prior term: the flux conditions of ``data/fluxData.tsv`` and the maximum growth
rates of ``data/maxGrowth.tsv``, weighted by ``max_growth_weight``. The kcats
are tuned to these data, so none of the numbers is an independent validation.
Fluxes are in mmol/gDW/h, growth rates in 1/h, uptake is positive.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import pandas as pd
from geckopy import ModelAdapter, load_ec_model, parse_kcat_source
from raven_toolbox.experiments import (
    compute_carbon_weights,
    experiment_distance,
    load_experiment_data,
    simulate_conditions,
)
from raven_toolbox.utils.solver import optimize_model

from anaerobic import make_anaerobic
from build import ROOT, read_base

GLUCOSE, OXYGEN, ETHANOL, CO2 = "r_1714", "r_1992", "r_1761", "r_1672"
POOL = "prot_pool_exchange"
GROWTH_RATES = (0.025, 0.05, 0.1, 0.15, 0.2, 0.25, 0.28, 0.3, 0.32, 0.35, 0.38, 0.4)
VAN_HOEK = "doi:10.1128/AEM.64.11.4226-4233.1998"


def fit(model, adapter) -> dict:
    """The error on the tuning data and the maximum growth rates."""
    params, data = adapter.params, load_experiment_data(ROOT / "data")
    rxn_ids = {params.bio_rxn, *data.zero_flux}
    for table in (data.flux_data, data.max_growth):
        rxn_ids.update(table.exch_rxn_ids)
    weights = compute_carbon_weights(model, rxn_ids, bio_rxn_id=params.bio_rxn)
    common = dict(zero_flux_rxns=data.zero_flux, bio_rxn_id=params.bio_rxn,
                  make_anaerobic=make_anaerobic, optimize=optimize_model)
    with model:
        model.objective = params.bio_rxn
        fluxes = simulate_conditions(model, data.flux_data, constrain=True, **common)
        growth = simulate_conditions(model, data.max_growth, constrain=False, **common)
    distance, _ = experiment_distance(
        data, flux_sims=fluxes, max_growth_sims=growth, carbon_weights=weights,
        max_growth_weight=params.evotune.max_growth_weight,
    )
    return {"rmse": round(float(distance), 4)}


def maximum_growth(model, bio_rxn: str) -> list[dict]:
    """Growth on an unlimited amount of each carbon source of ``maxGrowth.tsv``."""
    table = pd.read_csv(ROOT / "data" / "maxGrowth.tsv", sep="\t")
    rows = []
    for _, row in table.iterrows():
        with model:
            model.reactions.get_by_id(GLUCOSE).lower_bound = 0
            for column, value in row.items():
                if value == -1000:
                    rxn_id = column.split("(")[1].split(")")[0]
                    model.reactions.get_by_id(rxn_id).lower_bound = -1000
            model.objective = bio_rxn
            rows.append({"carbon_source": row["Condition"], "measured": float(row["grRate"]),
                         "model": round(model.slim_optimize(error_value=0.0), 4)})
    return rows


def anaerobic_growth(model, bio_rxn: str) -> float:
    """Growth on unlimited glucose without oxygen."""
    with model:
        make_anaerobic(model)
        model.reactions.get_by_id(GLUCOSE).lower_bound = -1000
        model.objective = bio_rxn
        return round(model.slim_optimize(error_value=0.0), 4)


def chemostat(model, bio_rxn: str) -> list[dict]:
    """Exchange fluxes at fixed growth rates, up to the highest one the model reaches:
    the least glucose, then the least protein."""
    rows = []
    for rate in GROWTH_RATES:
        with model:
            glucose = model.reactions.get_by_id(GLUCOSE)
            glucose.lower_bound = -1000
            model.reactions.get_by_id(bio_rxn).lower_bound = rate
            model.objective = GLUCOSE
            model.objective_direction = "max"
            uptake = model.slim_optimize()
            if math.isnan(uptake):  # the model cannot grow this fast
                break
            glucose.lower_bound = uptake * 1.0001
            model.objective = POOL
            model.objective_direction = "min"
            flux = model.optimize().fluxes
            rows.append({"growth": rate, "glucose": round(-flux[GLUCOSE], 3),
                         "oxygen": round(-flux[OXYGEN], 3), "ethanol": round(flux[ETHANOL], 3),
                         "co2": round(flux[CO2], 3)})
    return rows


def measured_chemostat() -> list[dict]:
    """The aerobic glucose chemostat of van Hoek et al. (1998) in ``fluxData.tsv``."""
    table = pd.read_csv(ROOT / "data" / "fluxData.tsv", sep="\t")
    table = table[table["source"].str.strip() == VAN_HOEK]
    column = {c.split("(")[1].split(")")[0]: c for c in table.columns if "(" in c}
    return [{"growth": float(r["grRate"]), "glucose": -r[column[GLUCOSE]],
             "oxygen": -r[column[OXYGEN]], "ethanol": r[column[ETHANOL]], "co2": r[column[CO2]]}
            for _, r in table.iterrows()]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", nargs="?", type=Path, default=ROOT / "models" / "ecYeastGEM.yml")
    parser.add_argument("--output", type=Path, default=ROOT / "output" / "metrics.json")
    args = parser.parse_args(argv)

    adapter = ModelAdapter.from_folder(ROOT)
    model = load_ec_model(args.model.resolve(), adapter=adapter)
    bio_rxn, base = adapter.params.bio_rxn, read_base()
    if base["version"] not in (model.id or ""):
        raise SystemExit(f"{args.model} ({model.id}) is not built from yeast-GEM {base['version']}.")
    metrics = {
        "model": args.model.name,
        "base": {"version": base["version"], "commit": base["commit"]},
        "built_with": {p: version(p) for p in ("geckopy", "raven-toolbox", "cobra", "cma")},
        "solver": model.solver.interface.__name__,
        "size": {"reactions": len(model.reactions), "enzymes": len(model.ec.enzymes),
                 "kcats": len(model.ec.rxns)},
        "protein_pool": round(max(abs(b) for b in model.reactions.get_by_id(POOL).bounds), 3),
        "kcat_sources": dict(sorted(Counter(
            parse_kcat_source(s).origin or "none" for s in model.ec.source).items())),
        "fit": fit(model, adapter),
        "maximum_growth": maximum_growth(model, bio_rxn),
        "anaerobic_growth": anaerobic_growth(model, bio_rxn),
        "chemostat": {"model": chemostat(model, bio_rxn), "measured": measured_chemostat(),
                      "source": VAN_HOEK},
    }
    args.output.write_text(json.dumps(metrics, indent=1) + "\n")
    print(json.dumps({k: v for k, v in metrics.items() if k != "chemostat"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
