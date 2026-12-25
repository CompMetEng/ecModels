"""Compare the corrections of two tuning seeds, for ``output/seed_reproducibility.txt``.

    python seed_report.py output/corrections.tsv <other seed>/corrections.tsv

Both files are written by ``build.py tune``; the first is the seed of
``models/ecYeastGEM.yml``. The report says how far the two runs agree on the
kcats they searched: where they disagree, the objective is flat in that
direction.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def summary(corrections: Path) -> dict:
    """The seed, the fit and the tunable count of the run beside ``corrections``."""
    file = corrections.parent / "tuning_summary.txt"
    rows = dict(line.split(": ", 1) for line in file.read_text().splitlines() if ": " in line)
    return {"seed": rows["seed"], "rmse": rows["rmse"], "searched": rows["kcats searched"]}


def _direction(table: pd.DataFrame, seed: str) -> pd.Series:
    """Whether the kcat moved up or down, per correction: ``fold_change`` is a magnitude."""
    return np.sign(np.log(table[f"kcat_{seed}"] / table[f"kcat_prior_{seed}"]))


def agreement(table: pd.DataFrame, n: int) -> dict:
    """Agreement over the ``n`` corrections with the highest leverage at seed 0."""
    top = table.head(n)
    same = _direction(top, "a") == _direction(top, "b")
    ratio = np.maximum(top["kcat_a"] / top["kcat_b"], top["kcat_b"] / top["kcat_a"])
    return {"n": n, "same_direction": 100 * same.mean(), "median_ratio": ratio.median(),
            "within_2fold": 100 * (ratio < 2).mean()}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path, help="corrections.tsv of the seed of the model")
    parser.add_argument("second", type=Path, help="corrections.tsv of the other seed")
    parser.add_argument("--output", type=Path, default=Path("output/seed_reproducibility.txt"))
    args = parser.parse_args(argv)

    a = pd.read_csv(args.first, sep="\t").sort_values("leverage", ascending=False)
    b = pd.read_csv(args.second, sep="\t")
    table = a.merge(b, on="rxn_id", suffixes=("_a", "_b"))
    table = table.rename(columns={"kcat_tuned_a": "kcat_a", "kcat_tuned_b": "kcat_b"})
    first, second = summary(args.first), summary(args.second)
    lines = [
        "Cross-seed reproducibility of the tuned kcats.",
        "",
        f"Seed {first['seed']} is the run in models/ecYeastGEM.yml; seed {second['seed']} repeats"
        f" it with the same settings and tunable set ({first['searched']} kcats). The two reach"
        f" similar fits (rmse {first['rmse']} and {second['rmse']}), and the search leaves several"
        " kcats undetermined: where the seeds disagree on a kcat, the objective is flat in that"
        " direction.",
        "",
        f"Corrections at seed {first['seed']}: {len(a)}; at seed {second['seed']}: {len(b)};"
        f" in both: {len(table)}.",
        "",
        "Agreement over the top N corrections ranked by leverage:",
        "",
        f"{'N':>6}  {'same direction':>14}  {'median disagreement':>19}  {'within 2-fold':>13}",
    ]
    for n in [x for x in (10, 25, 50) if x < len(table)] + [len(table)]:
        r = agreement(table, n)
        lines.append(f"{r['n']:>6}  {r['same_direction']:>13.0f}%  {r['median_ratio']:>18.2f}x"
                     f"  {r['within_2fold']:>12.0f}%")

    big = table[table["fold_change_a"] > 2]
    if len(big):
        same = (_direction(big, "a") == _direction(big, "b")).sum()
        ratio = np.maximum(big["kcat_a"] / big["kcat_b"], big["kcat_b"] / big["kcat_a"])
        lines += ["", f"Among the {len(big)} corrections beyond 2-fold at seed 0, {same} "
                      f"({100 * same / len(big):.0f}%) go the same direction at seed 1, "
                      f"{(ratio < 2).sum()} ({100 * (ratio < 2).mean():.0f}%) land within 2-fold "
                      f"of each other and {(ratio < 5).sum()} ({100 * (ratio < 5).mean():.0f}%) "
                      f"within 5-fold."]
    huge = table[table["fold_change_a"] > 5]
    if len(huge):
        lines += ["", f"The {len(huge)} corrections beyond 5-fold at seed 0, seed 0 vs seed 1:", "",
                  f"{'reaction':<20} {'prior':>11} {'seed 0':>11} {'seed 1':>11}"]
        for _, r in huge.iterrows():
            lines.append(f"{r['rxn_id']:<20} {r['kcat_prior_a']:>11.4g} {r['kcat_a']:>11.4g} "
                         f"{r['kcat_b']:>11.4g}")
    args.output.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
