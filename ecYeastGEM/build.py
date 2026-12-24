"""Build and tune ecYeastGEM from the yeast-GEM commit in ``base.toml``.

kcat predictions come from OpenKineticsPredictor, with the method of
``[kcat_sources.okp] method`` in ``model_adapter.toml``, and Stage 3 fits
kcats to measured growth rates and exchange fluxes with CMA-ES.

Each step checkpoints to ``models/`` or ``output/`` and is skipped when
its output already exists, so the long ones can be run separately::

    python build.py base        # annotated yeast-GEM of base.toml
    python build.py stage1      # yeast-GEM -> ecModel structure
    python build.py kcats       # EC codes, BRENDA, SMILES
    python build.py okp         # predict the pairs without a prediction
    python build.py stage2      # assign the kcats, protein pool
    python build.py screen      # kcat leverage screen
    python build.py tune        # CMA-ES, writes models/ecYeastGEM.yml
    python build.py all         # every step above, in order

``python build.py base --commit <sha>`` changes the base to another commit of
yeast-GEM. ``okp`` needs an OpenKineticsPredictor API key when enzyme-substrate
pairs have no stored prediction, from ``OKP_API_KEY`` or
``data/okpApiKey.txt`` (both untracked).
"""
from __future__ import annotations

import argparse
import hashlib
import logging
import multiprocessing
import os
import pickle
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
from cobra import Configuration as CobraConfiguration

from geckopy import (
    ModelAdapter,
    apply_complex_data,
    assign_kcats,
    fill_eccodes_from_database,
    find_met_smiles,
    kcats_from_brenda,
    kcats_from_okp,
    load_brenda_data,
    load_conventional_gem,
    load_dlkcat_ignore_lists,
    load_ec_model,
    load_phyl_dist,
    load_uniprot_tsv,
    make_ec_model,
    save_ec_model,
    set_prot_pool_size,
)
from geckopy.databases import download_phyl_dist, load_kegg_tsv
from geckopy.gather_kcats.kcat_assignment import default_okp_method
from geckopy.gather_kcats.kcat_sources import okp_file
from geckopy.gather_kcats.write_dlkcat_input import extract_enzyme_substrate_pairs
from geckopy.kcat_tuning import annotate_from_model, corrections_tsv
from geckopy.kcat_tuning.evotune import (
    cmaes_kcat_tuning,
    parsimony,
    screen_kcat_leverage,
    select_tunable_mask,
)

ROOT = Path(__file__).parent
DATA = ROOT / "data"
MODELS = ROOT / "models"
OUTPUT = ROOT / "output"

BASE_FILE = ROOT / "base.toml"
BASE_REPO = "https://github.com/SysBioChalmers/yeast-GEM.git"
#: The anaerobic condition of the same yeast-GEM commit as the model.
CONDITION = Path("data") / "conditions" / "anaerobic.yml"

NEW_PAIRS_TAG = "new"

logger = logging.getLogger("build")

sys.path.insert(0, str(ROOT))
from anaerobic import make_anaerobic  # noqa: E402


def read_base() -> dict:
    return tomllib.loads(BASE_FILE.read_text())


def base(commit: str | None) -> None:
    """Write yeast-GEM with its annotation to ``models/yeast-GEM.yml``.

    ``model/yeast-GEM.yml`` of yeast-GEM has no EC numbers or SMILES: they are
    in the annotation tables beside it. The model is therefore read with the
    ``yeastgem`` package of the same commit, which merges the tables. The
    anaerobic condition of that commit is copied as well.

    Without ``commit``, the commit in ``base.toml`` is used, and the result is
    checked against the checksum there. With another commit, ``base.toml`` is
    rewritten; checkpoints of the previous base have to be deleted first.
    """
    path = MODELS / "yeast-GEM.yml"
    recorded = read_base() if BASE_FILE.is_file() else {}
    if commit is None or commit == recorded.get("commit"):
        if path.is_file():
            check_base_model()
            logger.info("base: %s exists, skipping.", path.name)
            return
        commit = recorded["commit"]
    else:
        stale = [p for p in _checkpoints() if p.is_file()]
        if stale:
            raise SystemExit(
                "These files belong to the previous base; delete them first:\n"
                + "\n".join(str(p) for p in stale)
            )

    with tempfile.TemporaryDirectory() as tmp:
        for args in (["init", "-q"], ["fetch", "-q", "--depth", "1", BASE_REPO, commit],
                     ["checkout", "-q", "FETCH_HEAD"]):
            subprocess.run(["git", "-C", tmp, *args], check=True)
        full = subprocess.run(["git", "-C", tmp, "rev-parse", "HEAD"],
                              check=True, capture_output=True, text=True).stdout.strip()
        MODELS.mkdir(exist_ok=True)
        subprocess.run(
            [sys.executable, "-c", _ANNOTATE, str(path)], check=True, cwd=tmp,
            env={**os.environ, "YEAST_GEM_PATH": tmp,
                 "PYTHONPATH": str(Path(tmp) / "code" / "python")},
        )
        (ROOT / CONDITION).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(Path(tmp) / CONDITION, ROOT / CONDITION)
        version = next(
            line.split(":", 1)[1].strip().strip("\"'")
            for line in (Path(tmp) / "model" / "yeast-GEM.yml").read_text().splitlines()
            if line.strip().startswith(("version:", "- version:"))
        )
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if full == recorded.get("commit"):
        check_base_model()
    else:
        BASE_FILE.write_text(
            "# The yeast-GEM commit that ecYeastGEM is built from, and the checksum of\n"
            "# models/yeast-GEM.yml. Written by `python build.py base --commit <sha>`.\n"
            f'version = "{version}"\ncommit = "{full}"\nsha256 = "{digest}"\n'
        )
    logger.info("base: yeast-GEM %s (%s)", version, full[:7])


_ANNOTATE = """
import sys
from raven_toolbox.io import write_yaml_model
from yeastgem.io import load_yeast_yaml
write_yaml_model(load_yeast_yaml(), sys.argv[1])
"""


def _checkpoints() -> list[Path]:
    """The files that the steps skip on, all untracked."""
    return [
        MODELS / "yeast-GEM.yml", MODELS / "ecYeastGEM_stage1.yml",
        MODELS / "ecYeastGEM_stage2_smiles.yml", MODELS / "ecYeastGEM_stage2.yml",
        OUTPUT / "kcat_leverage_screen.pkl", OUTPUT / "evotune_result.pkl",
    ]


def check_base_model() -> None:
    """Stop when ``models/yeast-GEM.yml`` is not the model of ``base.toml``."""
    path = MODELS / "yeast-GEM.yml"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != read_base()["sha256"]:
        raise SystemExit(
            f"{path} (sha256 {digest}) is not the model of {BASE_FILE.name}: delete it "
            "and run `python build.py base`, with the versions in requirements.txt."
        )


def get_adapter() -> ModelAdapter:
    return ModelAdapter.from_folder(ROOT)


def _uniprot(adapter: ModelAdapter):
    return load_uniprot_tsv(DATA / "uniprot.tsv")


# --------------------------------------------------------------- stage 1


def stage1(adapter: ModelAdapter) -> None:
    """Expand yeast-GEM into an ecModel structure."""
    out = MODELS / "ecYeastGEM_stage1.yml"
    if out.is_file():
        logger.info("stage1: %s exists, skipping.", out.name)
        return

    check_base_model()
    model = load_conventional_gem(adapter)
    logger.info(
        "yeast-GEM: %d reactions, %d metabolites, %d genes",
        len(model.reactions), len(model.metabolites), len(model.genes),
    )

    ec_model = make_ec_model(model, adapter, uniprot_db=_uniprot(adapter))
    logger.info(
        "ecModel: %d reactions, %d enzymes",
        len(ec_model.reactions), len(ec_model.ec.enzymes),
    )

    apply_complex_data(ec_model, path=DATA / "ComplexPortal.json")
    save_ec_model(ec_model, out.name, adapter=adapter)


# ---------------------------------------------------------------- kcats


def kcats(adapter: ModelAdapter) -> None:
    """EC numbers, fuzzy BRENDA matching and metabolite SMILES.

    Writes ``data/kcats/brenda.tsv`` and a SMILES-annotated model.
    """
    model_out = MODELS / "ecYeastGEM_stage2_smiles.yml"
    if model_out.is_file():
        logger.info("kcats: %s exists, skipping.", model_out.name)
        return

    ec_model = load_ec_model("ecYeastGEM_stage1.yml", adapter=adapter)
    fill_eccodes_from_database(
        ec_model, _uniprot(adapter), kegg_db=load_kegg_tsv(DATA / "kegg.tsv"),
    )

    phyl_dist_path = adapter.get_phyl_dist_path()
    if not phyl_dist_path.is_file():
        download_phyl_dist(phyl_dist_path)
    matches = kcats_from_brenda(
        ec_model, brenda=load_brenda_data(adapter.get_brenda_db_folder()),
        phyl_dist=load_phyl_dist(phyl_dist_path), adapter=adapter,
    )
    logger.info("Fuzzy BRENDA matches: %d rows", len(matches))

    find_met_smiles(ec_model, cache_path=DATA / "smilesDB.tsv")
    save_ec_model(ec_model, model_out.name, adapter=adapter)


# ------------------------------------------------------------------ OKP


def okp_tag(adapter: ModelAdapter) -> str:
    """The file tag of the OKP method of the adapter, for example ``kinform_h``."""
    return okp_file(default_okp_method(adapter))[len("okp_"):]


def predictions_file(adapter: ModelAdapter) -> Path:
    """Every prediction of the OKP method obtained so far, one row per pair.

    It is the stored result of the job in ``data/OKP_job_<method>.txt``.
    """
    return DATA / f"OKP_output_{okp_tag(adapter)}.csv"


def missing_pairs(ec_model, adapter: ModelAdapter) -> pd.DataFrame:
    """The enzyme-substrate pairs of the model without a stored prediction."""
    pairs = extract_enzyme_substrate_pairs(ec_model, load_dlkcat_ignore_lists(DATA))
    pairs = pairs[pairs["sequence"].astype(str) != ""]
    file = predictions_file(adapter)
    if not file.is_file():
        return pairs
    stored = pd.read_csv(file, dtype=str, keep_default_na=False)
    known = set(zip(stored["Protein Sequence"], stored["Substrate"]))
    return pairs[[p not in known for p in zip(pairs["sequence"], pairs["smiles"])]]


def okp(adapter: ModelAdapter, allow_missing: bool) -> None:
    """Predict a kcat for every pair without one, and add it to the stored ones.

    Without a stored result for the method, a job for the whole model is
    submitted; otherwise one for the reactions with a pair that has no
    prediction, whose result is merged into the stored ones. Both wait for the
    job, and a run that stops while the job is in the queue continues with the
    same job. With ``allow_missing``, the pairs are listed and nothing is
    submitted.
    """
    method = default_okp_method(adapter)
    predictions = predictions_file(adapter)
    ec_model = load_ec_model("ecYeastGEM_stage2_smiles.yml", adapter=adapter)
    missing = missing_pairs(ec_model, adapter)
    n_pairs = len(missing[["sequence", "smiles"]].drop_duplicates())
    if not n_pairs:
        logger.info("okp: every enzyme-substrate pair has a prediction.")
        return
    listing = "; ".join(
        f"{gene} + {substrate}" for gene, substrate in
        sorted(set(zip(missing["gene"], missing["substrate"])))
    )
    logger.warning("%d enzyme-substrate pairs have no prediction: %s", n_pairs, listing)
    if allow_missing:
        return

    if not predictions.is_file():
        _, done = kcats_from_okp(ec_model, adapter=adapter, wait=True, save=False)
        if not done:
            raise SystemExit("The OKP job has not finished; run `python build.py okp` again later.")
        logger.info("%s predictions for the whole model: %s", method, predictions.name)
        if len(left := missing_pairs(ec_model, adapter)):
            raise SystemExit(f"The predictor returned no kcat for {len(left)} pairs.")
        return

    job_file = DATA / f"OKP_job_{okp_tag(adapter)}__{NEW_PAIRS_TAG}.txt"
    _, done = kcats_from_okp(
        ec_model, adapter=adapter, wait=True, save=False, job_tag=NEW_PAIRS_TAG,
        ec_rxns=None if job_file.is_file() else sorted(set(missing["rxn_id"])),
    )
    if not done:
        raise SystemExit("The OKP job has not finished; run `python build.py okp` again later.")
    new_file = DATA / f"OKP_output_{okp_tag(adapter)}__{NEW_PAIRS_TAG}.csv"
    merged = pd.concat(
        [pd.read_csv(f, dtype=str, keep_default_na=False) for f in (predictions, new_file)]
    ).drop_duplicates(["Protein Sequence", "Substrate"])
    merged.to_csv(predictions, index=False, lineterminator="\n")
    for file in (job_file, new_file, DATA / f"OKP_query_{NEW_PAIRS_TAG}.csv"):
        file.unlink(missing_ok=True)
    if len(left := missing_pairs(ec_model, adapter)):
        raise SystemExit(f"The predictor returned no kcat for {len(left)} pairs.")


def stage2(adapter: ModelAdapter, allow_missing: bool) -> None:
    """Assign the kcats, write them into the stoichiometry, set the protein pool.

    ``[kcat_assignment]`` in ``model_adapter.toml`` sets the order of the
    sources. The decision per reaction is written to ``output/``.
    """
    out = MODELS / "ecYeastGEM_stage2.yml"
    if out.is_file():
        logger.info("stage2: %s exists, skipping.", out.name)
        return

    ec_model = load_ec_model("ecYeastGEM_stage2_smiles.yml", adapter=adapter)
    if len(missing_pairs(ec_model, adapter)) and not allow_missing:
        raise SystemExit("Enzyme-substrate pairs without a prediction; run `python build.py okp`.")
    predictions, _ = kcats_from_okp(ec_model, use_stored=True, adapter=adapter)
    logger.info("OKP (%s) predictions: %d rows", default_okp_method(adapter), len(predictions))
    decisions, _ = assign_kcats(ec_model, uniprot_db=_uniprot(adapter), adapter=adapter)
    logger.info("kcats per stage:\n%s", decisions["stage"].value_counts().to_string())

    params = adapter.params
    set_prot_pool_size(
        ec_model, p_tot=params.p_tot, f=params.f, sigma=params.sigma,
    )
    save_ec_model(ec_model, out.name, adapter=adapter)

    ec_model.reactions.get_by_id(params.c_source).lower_bound = -1000
    ec_model.objective = params.bio_rxn
    growth = ec_model.optimize().fluxes[params.bio_rxn]
    logger.info(
        "Untuned growth rate on unlimited glucose: %.4f /hour (reference %.2f)",
        growth, params.gr_exp,
    )


# ------------------------------------------------------- Stage 3: tuning


def screen(adapter: ModelAdapter, n_proc: int) -> None:
    """Rank kcats by how much the measured data can speak to them.

    Skipped when the screen is already on disk as
    ``output/kcat_leverage_screen.pkl``, the copy ``tune`` reads. The
    tracked TSV beside it is the report and does not count.
    """
    out = OUTPUT / "kcat_leverage_screen.pkl"
    if out.is_file():
        logger.info("screen: %s exists, skipping.", out.name)
        return
    ec_model = load_ec_model("ecYeastGEM_stage2.yml", adapter=adapter)
    table = screen_kcat_leverage(
        ec_model, adapter=adapter, make_anaerobic=make_anaerobic,
        n_proc=n_proc,
    )
    table.drop(columns="_positions").to_csv(
        OUTPUT / "kcat_leverage_screen.tsv", sep="\t", index=False,
    )
    table.to_pickle(out)
    logger.info("Screened %d kcat groups", len(table))


def tune(
    adapter: ModelAdapter, n_proc: int, seed: int, target_impact_share: float,
) -> None:
    """Fit the high-leverage kcats to the measured data with CMA-ES.

    ``target_impact_share`` is the fraction of the total achievable
    improvement the searched kcats must carry (see ``select_tunable_mask``).
    """
    out = MODELS / "ecYeastGEM.yml"
    result_file = OUTPUT / "evotune_result.pkl"
    if result_file.is_file():
        logger.info("tune: %s exists, skipping.", result_file.name)
        return

    ec_model = load_ec_model("ecYeastGEM_stage2.yml", adapter=adapter)
    table = pd.read_pickle(OUTPUT / "kcat_leverage_screen.pkl")
    mask = select_tunable_mask(
        ec_model, table, target_impact_share=target_impact_share,
    )
    logger.info("Tuning %d of %d kcats", int(mask.sum()), len(mask))

    result = cmaes_kcat_tuning(
        ec_model, adapter=adapter, screen=table, tunable_mask=mask,
        make_anaerobic=make_anaerobic, n_proc=n_proc, seed=seed,
    )
    save_ec_model(ec_model, out.name, adapter=adapter)
    # Before anything that can fail: hours of search live in `result`,
    # and nothing else on disk holds the kcat vector it settled on.
    with open(OUTPUT / "evotune_result.pkl", "wb") as fh:
        pickle.dump(result, fh)
    _report(result, ec_model, table, seed)


def _report(result, ec_model, table, seed: int) -> None:
    """Write the artifacts a reviewer reads instead of the kcat vector."""
    leverage_by_rxn = dict(zip(table["rxn_id"], table["leverage"]))
    leverage = np.array([leverage_by_rxn.get(r, 0.0) for r in result.rxns])

    # annotate_from_model also returns `sources`, which corrections()
    # takes from result.groups itself and rejects as a keyword.
    annotations = annotate_from_model(ec_model, result.rxns)
    rows = result.corrections(
        leverage=leverage,
        names=annotations["names"], ec_codes=annotations["ec_codes"],
    )
    (OUTPUT / "corrections.tsv").write_text(corrections_tsv(rows))

    pd.DataFrame({
        "generation": np.arange(1, len(result.rmse_trace) + 1),
        "rmse": result.rmse_trace,
        "objective": result.objective_trace,
    }).to_csv(OUTPUT / "cmaes_trace.tsv", sep="\t", index=False)

    n_changed = parsimony.n_changed(result.new_kcat, result.old_kcat)
    summary = [
        f"seed: {seed}",
        f"generations: {result.n_generations}",
        f"converged: {result.converged}",
        f"rmse after generation 1: {result.rmse_trace[0]:.4f}",
        f"rmse: {min(result.rmse_trace):.4f}",
        f"kcats searched: {len(result.rxns)}",
        f"kcats changed: {n_changed}",
        f"corrections listed: {len(rows)}",
    ]
    for group, moves in parsimony.source_movement(
        result.new_kcat, result.old_kcat, result.groups,
        order=sorted(set(result.groups)),
    ).items():
        summary.append(f"movement[{group}]: {moves}")
    (OUTPUT / "tuning_summary.txt").write_text("\n".join(summary) + "\n")
    logger.info("\n%s", "\n".join(summary))


# ------------------------------------------------------------------ main

STEPS = {
    "base": lambda a, args: base(args.commit),
    "stage1": lambda a, args: stage1(a),
    "kcats": lambda a, args: kcats(a),
    "okp": lambda a, args: okp(a, args.allow_missing),
    "stage2": lambda a, args: stage2(a, args.allow_missing),
    "screen": lambda a, args: screen(a, args.n_proc),
    "tune": lambda a, args: tune(
        a, args.n_proc, args.seed, args.target_impact_share,
    ),
}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=[*STEPS, "all"])
    parser.add_argument("--n-proc", type=int, default=8)
    parser.add_argument(
        "--solver", default="highs",
        help="LP solver of every step (default: highs, which requirements.txt pins)",
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--target-impact-share", type=float, default=0.95,
        help="fraction of the achievable improvement the tuned kcats carry",
    )
    parser.add_argument(
        "--commit", help="yeast-GEM commit for the step `base` (default: that of base.toml)",
    )
    parser.add_argument(
        "--allow-missing", action="store_true",
        help="build without predicting new enzyme-substrate pairs; for tests only",
    )
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    # Python 3.14 defaults to the forkserver start method, whose helper
    # process dies under Slurm and takes cobra's ProcessPool with it
    # (ConnectionResetError mid-run). The screen and the tuner are the
    # only parallel steps and both are plain forks of a read-only model.
    if "fork" in multiprocessing.get_all_start_methods():
        multiprocessing.set_start_method("fork", force=True)
    OUTPUT.mkdir(exist_ok=True)
    CobraConfiguration().solver = args.solver

    adapter = get_adapter()
    for name in (STEPS if args.step == "all" else [args.step]):
        logger.info("=== %s ===", name)
        STEPS[name](adapter, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
