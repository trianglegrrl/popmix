"""ROLLOFF says when its fit gives no date (hardening/sweep_rolloff.py).

popmix fits C + A exp(-m d) over decays from 0.01 generations to where the
exponential has fallen by e^30 at the nearest fitted bin (6000 generations
from 0.5 cM). It searched only to 500 before, short of nls's 921 in
rolloff011. A best fit at either end of that range, or a curve rising with
distance, determines no date, so popmix warns as it does for DATES.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import pytest

import popmix as pm

ROOT = Path(__file__).parents[2]
SMALL = str(ROOT / "tests" / "golden" / "dates" / "family_chr20_22")

pytestmark = pytest.mark.skipif(not Path(f"{SMALL}.geno").exists(), reason="test data not available")


def caught(f) -> list[str]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f()
    return [str(x.message) for x in w if issubclass(x.category, pm.PopmixWarning)]


def test_a_fit_at_the_edge_of_the_search_warns_it_is_not_a_date():
    # Simulation.1 from Simulation, its own simulated sibling, and Yoruba:
    # the error is least at the largest decay searched
    messages = caught(lambda: pm.rolloff(SMALL, "Simulation.1", ["Yoruba", "Simulation"], chithresh=0.0))
    assert ("ROLLOFF: the best fit is at the edge of the decay searched (0.0100 to 6000 generations), so the LD "
            "curve determines no date: the 6000.0000 generations reported is not a date") in messages


def test_a_fit_that_dates_the_admixture_does_not_warn():
    messages = caught(lambda: pm.rolloff(SMALL, "Simulation.1", ["French", "Yoruba"]))
    assert [m for m in messages if "not a date" in m] == []


def test_left_out_fits_that_give_no_date_are_named():
    # hardening/sweep_rolloff.py rolloff002: nls failed with chromosomes 1
    # and 11 left out, where popmix's fits are at the edge or rising; here
    # the curves without chromosome 20 and without 22 are as flat as the
    # full one
    messages = caught(lambda: pm.rolloff(SMALL, "Simulation.1", ["Yoruba", "Simulation"], chithresh=0.0))
    assert ("ROLLOFF: with chromosome 20, 22 left out the curve determines no date (its LD rises with "
            "distance, or its best fit is at the edge of the decay searched), so the jackknife built from those "
            "fits does not measure the date's error") in messages
