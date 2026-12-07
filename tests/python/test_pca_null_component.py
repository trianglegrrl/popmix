"""A principal component with eigenvalue 0 (hardening/ancient_pool.py).

n PCA samples span n - 1 components. smartpca prints an n-th, with
eigenvalue 0 and arbitrary coordinates, and with lsqproject regresses each
projected sample on it too, so every projected coordinate is arbitrary
(popmix and smartpca then differ in all of them). popmix warns.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import popmix as pm

SMALL = str(Path(__file__).parents[2] / "tests" / "golden" / "dates" / "family_chr20_22")


def caught(n_components: int) -> list[str]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        pm.smartpca(SMALL, ["Simulation.1"], n_components=n_components, outlier_iterations=0)
    return [str(x.message) for x in w if "eigenvalue 0" in str(x.message)]


def test_as_many_components_as_samples_warns():
    assert caught(4) == ["PCA: PC4 (of 4 asked for) has eigenvalue 0, so its coordinates are arbitrary: ask for "
                         "at most 3 components"]


def test_fewer_components_than_samples_do_not_warn():
    assert caught(3) == []
