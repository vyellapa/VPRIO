"""ACMG/AMP class names and Bayesian points (Tavtigian et al. 2018, 2020) from met criterion codes.

fastVEP's class is the classification of record. Points are computed here only to sort and to
show how strong the evidence behind a call is; they never change a class.
"""

from __future__ import annotations

import re
from typing import Iterable

CLASS_RANK = {"P": 5, "LP": 4, "VUS": 3, "LB": 2, "B": 1}

_ALIASES = {
    "p": "P",
    "pathogenic": "P",
    "lp": "LP",
    "likely_pathogenic": "LP",
    "vus": "VUS",
    "uncertain_significance": "VUS",
    "lb": "LB",
    "likely_benign": "LB",
    "b": "B",
    "benign": "B",
}

_DEFAULT_POINTS = {"PVS": 8, "PS": 4, "PM": 2, "PP": 1, "BA": 8, "BS": 4, "BP": 1}
_SUFFIX_POINTS = {
    "supporting": 1,
    "moderate": 2,
    "strong": 4,
    "verystrong": 8,
    "very_strong": 8,
    "vstrong": 8,
    "standalone": 8,
    "stand_alone": 8,
}
_CODE_RE = re.compile(r"^(PVS|PS|PM|PP|BA|BS|BP)(\d+)(?:_(.+))?$", re.IGNORECASE)


def normalise_class(value: str | None) -> str | None:
    """'Likely_pathogenic', 'LIKELY_PATHOGENIC', 'likely pathogenic' and 'LP' all become 'LP'."""
    if not value:
        return None
    return _ALIASES.get(value.strip().lower().replace("-", "_").replace(" ", "_"))


def criterion_points(code: str) -> int:
    """Signed points of one met criterion: PM2_Supporting is +1, PVS1 +8, BS1 -4, BA1 -8."""
    m = _CODE_RE.match(code.strip())
    if not m:
        return 0
    prefix, suffix = m.group(1).upper(), m.group(3)
    value = _DEFAULT_POINTS[prefix]
    if suffix:
        value = _SUFFIX_POINTS.get(suffix.lower(), value)
    return value if prefix.startswith("P") else -value


def total_points(codes: Iterable[str]) -> int:
    return sum(criterion_points(c) for c in codes)
