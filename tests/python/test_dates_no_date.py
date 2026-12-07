"""DATES says when its fit gives no date (hardening/sweep_dates.py).

A curve whose ancestry LD rises with distance, or whose best fit is at
the edge of the decays searched, determines no date; popmix still reports
the fit's decay, so it warns that the number is not a date. DATES prints
one with no warning (DEVIATIONS.md, DATES: optimizer).
"""

from __future__ import annotations

import random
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
    assert ("DATES: the best fit is at the edge of the decay searched (0.0001 to 20000 generations), "
            "so the LD curve determines no date: the 0.0001 generations reported is not a date") in messages


def test_a_fit_that_dates_the_admixture_does_not_warn():
    messages = caught(lambda: pm.dates(SMALL, "Simulation.1", ["French", "Yoruba"], jackknife=False))
    assert [m for m in messages if "not a date" in m] == []


LEFT_OUT = ("left out the curve determines no date (its LD rises with distance, or its best fit is at the edge of "
            "the decay searched), so the jackknife built from those fits does not measure the date's error")


def test_left_out_fits_that_give_no_date_are_named():
    messages = caught(lambda: pm.dates(SMALL, "Simulation.1", ["Yoruba", "Simulation"]))
    assert f"DATES: with chromosome 21 or 22 {LEFT_OUT}" in messages


def test_left_out_fits_that_date_the_admixture_do_not_warn():
    messages = caught(lambda: pm.dates(SMALL, "Simulation.1", ["French", "Yoruba"]))
    assert [m for m in messages if "left out" in m] == []


def _sparse(tmp_path: Path) -> str:
    """Two chromosomes of SNPs 0.37 cM apart (hardening/ancient_pool.py: a
    sample with a few thousand SNPs): most 0.1 cM bins hold no SNP pair."""
    rng = random.Random(5)
    samples = [(f"{p}{i}", p) for p in ("A", "B", "X") for i in range(10)]
    snps, geno = [], []
    for chrom in (1, 2):
        for k in range(250):
            cm = 0.37 * k
            snps.append(f"rs{chrom}_{k}\t{chrom}\t{cm / 100:.6f}\t{1 + int(cm * 1e6)}\tA\tG")
            geno.append("".join(rng.choice("012") for _ in samples))
    prefix = tmp_path / "sparse"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def test_bins_without_snp_pairs_warn_that_the_curve_is_too_sparse(tmp_path):
    messages = caught(lambda: pm.dates(_sparse(tmp_path), "X", ["A", "B"], jackknife=False))
    sparse = [m for m in messages if "have no SNP pair" in m]
    assert len(sparse) == 1
    assert sparse[0].startswith("DATES: ")
    assert sparse[0].endswith(" LD bins fitted have no SNP pair, so their LD is 0 for want of data and the fit is "
                              "pulled toward no LD: the curve is too sparse to date (too few SNPs called in the "
                              "admixed population and both sources)")


def test_a_dense_curve_does_not_warn_of_empty_bins():
    messages = caught(lambda: pm.dates(SMALL, "Simulation.1", ["French", "Yoruba"], jackknife=False))
    assert [m for m in messages if "have no SNP pair" in m] == []
