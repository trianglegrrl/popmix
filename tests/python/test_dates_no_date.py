"""DATES says when its fit gives no date (hardening/sweep_dates.py).

A curve whose ancestry LD rises with distance, or whose best fit is at
the edge of the decays searched, determines no date; popmix still reports
the fit's decay, so it warns that the number is not a date. DATES prints
one with no warning (DEVIATIONS.md, DATES: optimizer).
"""

from __future__ import annotations

import warnings
from pathlib import Path

import popmix as pm

ROOT = Path(__file__).parents[2]
SMALL = str(ROOT / "tests" / "golden" / "dates" / "family_chr20_22")


def caught(f) -> list[str]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f()
    return [str(x.message) for x in w if issubclass(x.category, pm.PopmixWarning)]


def test_a_fit_at_the_edge_of_the_search_warns_it_is_not_a_date():
    # Simulation.1 from Simulation, its own simulated sibling, and Yoruba:
    # the error is least at the smallest decay searched
    result = None

    def run():
        nonlocal result
        result = pm.dates(SMALL, "Simulation.1", ["Yoruba", "Simulation"], jackknife=False)

    messages = caught(run)
    assert result.fit.decay_rate < 0.00011
    assert ("DATES: the best fit is at the edge of the decay searched (0.0001 to 20000 generations at this bin "
            "width), so the LD curve determines no date: the 0.0001 generations reported is not a date") in messages


def test_a_fit_that_dates_the_admixture_does_not_warn():
    messages = caught(lambda: pm.dates(SMALL, "Simulation.1", ["French", "Yoruba"], jackknife=False))
    assert [m for m in messages if "not a date" in m] == []
