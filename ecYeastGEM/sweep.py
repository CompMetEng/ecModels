"""Tune at several ``target_impact_share`` values and report the fit of each.

    python sweep.py 0.2 0.5 0.9 --output output/mask_size_sweep.tsv

The screen of ``output/kcat_leverage_screen.pkl`` is reused, so only the
tuning reruns per share and seed. The result says how the fit depends on how
many kcats are searched, which is what the default share rests on.
"""
from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd
from cobra import Configuration as CobraConfiguration
from geckopy import load_ec_model
from geckopy.kcat_tuning.evotune import sweep_tunable_mask_size

from anaerobic import make_anaerobic
from build import MODELS, OUTPUT, get_adapter

logger = logging.getLogger("sweep")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shares", type=float, nargs="+")
    parser.add_argument("--seeds", type=int, nargs="+", default=[0, 1])
    parser.add_argument("--n-proc", type=int, default=8)
    parser.add_argument("--solver", default="highs")
    parser.add_argument("--output", type=Path, default=OUTPUT / "mask_size_sweep.tsv")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    CobraConfiguration().solver = args.solver
    adapter = get_adapter()
    model = load_ec_model(MODELS / "ecYeastGEM_stage2.yml", adapter=adapter)
    screen = pd.read_pickle(OUTPUT / "kcat_leverage_screen.pkl")
    points = sweep_tunable_mask_size(
        model, adapter=adapter, make_anaerobic=make_anaerobic, screen=screen,
        target_impact_shares=sorted(args.shares), seeds=args.seeds, n_proc=args.n_proc,
    )
    table = pd.DataFrame([vars(p) if hasattr(p, "__dict__") else p._asdict() for p in points])
    table.to_csv(args.output, sep="\t", index=False)
    logger.info("\n%s", table.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
