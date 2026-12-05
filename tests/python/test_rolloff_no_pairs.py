"""ROLLOFF without SNP pairs (hardening/sweep_rolloff.py).

When no pair of SNPs within maxdis passes ROLLOFF's filters every bin is
empty: ROLLOFF writes zeros and its fit fails, so expfit.sh gives no date.
popmix fitted the zeros, giving 0.01 generations with an SE of 4e-18; it
now says there is nothing to fit. A chromosome without pairs has no
curve of its own, so ROLLOFF leaves it out of the jackknife; popmix counted
it, with a left-out curve the same as the full one.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

import popmix as pm


def _spread_out(tmp_path: Path) -> str:
    """176 SNPs half a Morgan apart (no pair within 0.2 Morgans), 168 of them
    passing ROLLOFF's filters; source A fixed for one allele, B for the
    other, 10 admixed samples at random."""
    rng = random.Random(7)
    samples = [(f"A{i}", "SourceA") for i in range(10)] + [(f"B{i}", "SourceB") for i in range(10)] + \
        [(f"X{i}", "Admixed") for i in range(10)]
    snps, geno = [], []
    for chrom in range(1, 23):
        for k in range(8):
            snps.append(f"rs{chrom}_{k}\t{chrom}\t{0.5 * k:.6f}\t{1 + 50_000_000 * k}\tA\tG")
            geno.append("2" * 10 + "0" * 10 + "".join(rng.choice("012") for _ in range(10)))
    prefix = tmp_path / "spread"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


NO_PAIRS = (r"ROLLOFF found no SNP pairs within maxdis \(0\.2 Morgans\) that pass its filters, among 168 SNPs: "
            r"there is no LD curve to fit")


def test_no_snp_pairs_within_maxdis_is_refused(tmp_path):
    prefix = _spread_out(tmp_path)
    with pytest.raises(pm.InputError, match=NO_PAIRS + "$"):
        pm.rolloff(prefix, "Admixed", ["SourceA", "SourceB"], maxdis=0.2, chithresh=0.0)


def _three_dense_one_spread(tmp_path: Path) -> str:
    """Chromosomes 1 to 3 with 40 SNPs 0.1 cM apart, chromosome 4 with 8
    SNPs half a Morgan apart (no pair within maxdis)."""
    rng = random.Random(11)
    samples = [(f"A{i}", "SourceA") for i in range(10)] + [(f"B{i}", "SourceB") for i in range(10)] + \
        [(f"X{i}", "Admixed") for i in range(20)]
    snps, geno = [], []
    for chrom, n, step in [(1, 40, 0.001), (2, 40, 0.001), (3, 40, 0.001), (4, 8, 0.5)]:
        for k in range(n):
            snps.append(f"rs{chrom}_{k}\t{chrom}\t{step * k:.6f}\t{1 + int(step * k * 1e8)}\tA\tG")
            geno.append("2" * 10 + "0" * 10 + "".join(rng.choice("012") for _ in range(20)))
    prefix = tmp_path / "mixed"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def test_a_chromosome_without_pairs_is_left_out_of_the_jackknife(tmp_path):
    r = pm.rolloff(_three_dense_one_spread(tmp_path), "Admixed", ["SourceA", "SourceB"], maxdis=0.02,
                   chithresh=0.0)
    assert r.chromosomes == ["1", "2", "3"]
    assert len(r.jackknife_bins) == 3


def test_with_chithresh_the_refusal_names_the_reference_samples_it_needs(tmp_path):
    # hardening/sweep_rolloff.py: most ancient references have fewer than
    # minparentcount samples, so ROLLOFF drops every pair when chithresh > 0
    prefix = _spread_out(tmp_path)
    with pytest.raises(pm.InputError, match=NO_PAIRS + r" \(with chithresh above 0 a pair also needs minparentcount "
                                            r"\(10\) samples of each reference called at both SNPs; the references "
                                            r"have 10 and 10 samples\)$"):
        pm.rolloff(prefix, "Admixed", ["SourceA", "SourceB"], maxdis=0.2)
