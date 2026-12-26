"""Anaerobic conditions for the yeast-GEM ecModel.

:func:`make_anaerobic` applies ``data/conditions/anaerobic.yml``, the anaerobic
condition of the yeast-GEM commit in ``base.toml``. A reaction that the
condition blocks is also blocked in the copies it has in an enzyme-constrained
model (``_REV``, ``_EXP_<n>``).

Pass :func:`make_anaerobic` to ``cmaes_kcat_tuning(make_anaerobic=...)``. It is
a module-level function, so the worker processes of the tuning can load it.
Every change goes through the cobra API, so all of them revert when the context
of the model (``with model:``) ends.
"""
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

from raven_toolbox.conditions import apply_condition, load_condition

if TYPE_CHECKING:
    from geckopy import EcModel

CONDITION_FILE = Path(__file__).parent / "data" / "conditions" / "anaerobic.yml"


@lru_cache(maxsize=1)
def _condition() -> dict:
    condition = load_condition(CONDITION_FILE)
    for bound in condition["bounds"]:
        if bound.get("lb") == 0 and bound.get("ub") == 0:
            bound["copies"] = True
    return condition


def make_anaerobic(model: "EcModel") -> None:
    """Constrain a yeast-GEM ecModel to anaerobic conditions, in place."""
    apply_condition(model, _condition())
