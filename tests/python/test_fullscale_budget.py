"""The full-scale regression budget (TASKS.md Q6, section E).

hardening/fullscale.py records each step's wall time and peak memory on all
of AADR and the genome-wide 1000 Genomes 30x calls;
hardening/fullscale_budget.json keeps what Q6 measured. A later run on the
same machine type, with --budget, names each step that takes more than 1.5
times the time or 1.25 times the memory it took then, or that no longer
finishes.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "hardening"))

import fullscale  # noqa: E402

BUDGET = {"a_pca": {"exit": 0, "wall_s": 100.0, "peak_rss_gb": 8.0},
          "a_dates": {"exit": 1, "wall_s": 10.0, "peak_rss_gb": 1.0}}


def step(name: str, exit: int, wall: float, rss: float) -> dict:
    return {"step": name, "exit": exit, "wall_s": wall, "peak_rss_gb": rss}


def test_a_run_within_the_budget_passes():
    assert fullscale.over_budget([step("a_pca", 0, 149.0, 9.9), step("a_dates", 1, 3.0, 0.5)], BUDGET) == []


def test_a_slower_step_is_named():
    assert fullscale.over_budget([step("a_pca", 0, 151.0, 8.0)], BUDGET) == \
        ["a_pca: 151.0 s, over the budget of 150.0 s (1.5 x 100.0 s)"]


def test_a_step_using_more_memory_is_named():
    assert fullscale.over_budget([step("a_pca", 0, 100.0, 10.1)], BUDGET) == \
        ["a_pca: 10.1 GB, over the budget of 10.0 GB (1.25 x 8.0 GB)"]


def test_a_step_that_no_longer_ends_as_it_did_is_named():
    assert fullscale.over_budget([step("a_pca", 137, 100.0, 8.0)], BUDGET) == \
        ["a_pca: exit 137, where the budget's run exited 0"]


def test_the_committed_budget_holds_every_step_q6_ran():
    budget = json.loads((ROOT / "hardening" / "fullscale_budget.json").read_text(encoding="utf-8"))
    assert {"a_samples", "a_extract_f2_497", "a_pca", "a_king", "a_read", "g_convertf", "g_extract_f2"} <= \
        set(budget["steps"])
