"""DATES and ROLLOFF refuse data with no genetic map (TASKS.md Q6).

Both date admixture from the decay of LD with genetic distance. The 1000
Genomes 30x VCFs, like most VCFs, carry no genetic position: converted,
every SNP is at 0 cM, every pair of SNPs on a chromosome at distance 0.
DATES on ASW from YRI and CEU there ran for over 12 minutes and took 60 GB
before it was stopped; ROLLOFF would visit every pair of SNPs on each
chromosome. Both now stop at once and say what is missing.
"""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest

import popmix as pm

NO_MAP = r"needs a genetic map: every SNP of .* is at the same genetic position"


def _no_map(tmp_path: Path) -> str:
    """Two sources and an admixed population at 2 x 300 SNPs, every SNP at
    0 cM (base-pair positions set, as a converted VCF has them)."""
    rng = random.Random(3)
    samples = [(f"A{i}", "SourceA") for i in range(10)] + [(f"B{i}", "SourceB") for i in range(10)] + \
        [(f"X{i}", "Admixed") for i in range(10)]
    snps, geno = [], []
    for chrom in (1, 2):
        for k in range(300):
            snps.append(f"rs{chrom}_{k}\t{chrom}\t0\t{1 + 50_000 * k}\tA\tG")
            geno.append("".join(rng.choice("012") for _ in samples))
    prefix = tmp_path / "nomap"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def test_dates_refuses_data_with_no_map(tmp_path):
    with pytest.raises(pm.InputError, match="DATES " + NO_MAP):
        pm.dates(_no_map(tmp_path), "Admixed", ["SourceA", "SourceB"], jackknife=False)


def test_rolloff_refuses_data_with_no_map(tmp_path):
    with pytest.raises(pm.InputError, match="ROLLOFF " + NO_MAP):
        pm.rolloff(_no_map(tmp_path), "Admixed", ["SourceA", "SourceB"])


def test_the_message_says_how_to_add_one(tmp_path):
    with pytest.raises(pm.InputError, match=r"interpolate genetic positions from a genetic map"):
        pm.dates(_no_map(tmp_path), "Admixed", ["SourceA", "SourceB"], jackknife=False)


def test_the_cli_refuses(tmp_path):
    r = subprocess.run(["popmix", "dates", "-i", _no_map(tmp_path), "--admixed", "Admixed", "--sources",
                        "SourceA,SourceB"], capture_output=True, text=True)
    assert r.returncode != 0
    assert "needs a genetic map" in r.stderr
