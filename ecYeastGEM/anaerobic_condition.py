"""Anaerobic switch for the yeast-GEM ecModel, driven by yeast-GEM's anaerobic condition.

`data/anaerobic.yml` is a copy of yeast-GEM's `data/conditions/anaerobic.yml`
(see the README for the commit). :func:`make_anaerobic` applies it with
raven-toolbox's `apply_condition`, whose `copies: true` bounds also close the
`_REV`, `_EXP_<n>` and `_REV_EXP_<n>` copies a reaction has in an
enzyme-constrained model, and then switches the protein pseudoreaction to the
anaerobic amino acid composition of `data/aminoAcid_Bjorkeroth2020.tsv`
(`amino_acid_ratio: anaerobic` in the condition file; `apply_condition` leaves
that step to the caller).

Pass :func:`make_anaerobic` to `cmaes_kcat_tuning(make_anaerobic=...)`. It is a
module-level function, so it survives pickling to the scoring pool's workers,
and every change goes through the cobra API, so all of them revert when the
caller's `with model:` block ends.
"""
from __future__ import annotations

import csv
import functools
import re
from pathlib import Path
from typing import TYPE_CHECKING, Any

from raven_toolbox.conditions import apply_condition, load_condition

if TYPE_CHECKING:
    from geckopy import EcModel

DATA = Path(__file__).parent / "data"
CONDITION_FILE = DATA / "anaerobic.yml"
AMINO_ACID_FILE = DATA / "aminoAcid_Bjorkeroth2020.tsv"

PROTEIN_RXN = "r_4047"  # protein pseudoreaction
PROTON = "s_0794"  # H+ [cytoplasm]
_PROTEIN_MET_NAME = "protein"  # product of the protein pseudoreaction

# Atomic weights as in yeast-GEM's sumBioMass.m; the generic residue R weighs 0.
_ELEMENT_WEIGHTS = {
    "C": 12.01, "H": 1.008, "N": 14.007, "O": 15.999, "P": 30.974,
    "S": 32.06, "R": 0.0, "Fe": 55.845, "K": 39.098, "Na": 22.99,
    "Cl": 35.45, "Mn": 54.938, "Zn": 65.38, "Ca": 40.078, "Mg": 24.305,
    "Cu": 63.546,
}
_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]*)(\d*)")


@functools.lru_cache(maxsize=1)
def _condition() -> dict[str, Any]:
    return load_condition(CONDITION_FILE)


@functools.lru_cache(maxsize=1)
def _amino_acids() -> tuple[tuple[str, str, float], ...]:
    """(amino acid, charged tRNA, anaerobic mmol/gDW fraction) rows of the table."""
    rows = []
    with open(AMINO_ACID_FILE, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for row in reader:
            if row and row[0].strip():
                rows.append((row[1], row[2], float(row[5])))
    return tuple(rows)


def _formula_weight(met) -> float:
    weight = 0.0
    for element, count in _FORMULA_TOKEN.findall(met.formula):
        weight += (int(count) if count else 1) * _ELEMENT_WEIGHTS[element]
    return weight


def _protein_mass(rxn) -> float:
    """Protein fraction [g/gDW]: substrate molecular weights of the protein
    pseudoreaction, with two protons removed per charged tRNA."""
    return sum(
        -c * (_formula_weight(m) - 2.016) for m, c in rxn.metabolites.items() if c < 0
    ) / 1000.0


def _set_coefficient(rxn, met, value: float) -> None:
    change = float(value) - rxn.metabolites.get(met, 0.0)
    if change != 0.0:
        rxn.add_metabolites({met: change}, combine=True)


def set_anaerobic_amino_acid_ratio(model: "EcModel") -> None:
    """Set the amino acid composition of the protein pseudoreaction to the
    anaerobic column, rescaled to the protein mass it had before, with H+
    balancing the charge."""
    rxn = model.reactions.get_by_id(PROTEIN_RXN)
    proton = model.metabolites.get_by_id(PROTON)
    target = _protein_mass(rxn)
    for substrate_id, product_id, ratio in _amino_acids():
        _set_coefficient(rxn, model.metabolites.get_by_id(substrate_id), -ratio)
        _set_coefficient(rxn, model.metabolites.get_by_id(product_id), ratio)
    factor = target / _protein_mass(rxn)
    deltas = {
        m: (factor - 1.0) * c
        for m, c in rxn.metabolites.items()
        if m.name != _PROTEIN_MET_NAME
    }
    if deltas:
        rxn.add_metabolites(deltas, combine=True)
    _set_coefficient(rxn, proton, 0.0)
    total = sum((m.charge or 0) * c for m, c in rxn.metabolites.items())
    _set_coefficient(rxn, proton, -total)


def make_anaerobic(model: "EcModel") -> None:
    """Constrain a yeast-GEM ecModel to anaerobic conditions, in place."""
    set_anaerobic_amino_acid_ratio(model)
    apply_condition(model, _condition())
