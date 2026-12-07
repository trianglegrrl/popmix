"""Merging files on different genome builds is refused (TASKS.md Q5).

merge pairs SNPs by chromosome and position, so a file on GRCh37 merged
with one on GRCh38 pairs SNPs that only share a coordinate. On chromosome
22, AADR (GRCh37) against the GRCh38 1000 Genomes 30x calls disagreed on
the alleles of 140 of 369 shared positions, and the 229 kept agreed on 39%
of the genotypes of the 40 people in both; against 1000 Genomes phase 3
(GRCh37) 9 of 15,629 disagreed and 99.9% of genotypes agreed. popmix
refuses a merge whose alleles disagree at more than 10% of the shared SNPs.
"""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest

import popmix as pm

ALLELES = ["AG", "GA", "CT", "TC", "AC", "CA", "GT", "TG"]


def write(prefix: Path, snps: list[tuple[int, str]], population: str, rng: random.Random) -> str:
    """EIGENSTRAT files of 10 samples of `population` at `snps`, (position, alleles) on chromosome 1."""
    prefix.with_suffix(".snp").write_text(
        "".join(f"rs{prefix.name}_{k}\t1\t{pos / 1e8:.6f}\t{pos}\t{a[0]}\t{a[1]}\n"
                for k, (pos, a) in enumerate(snps)), encoding="utf-8")
    prefix.with_suffix(".geno").write_text(
        "".join("".join(rng.choice("012") for _ in range(10)) + "\n" for _ in snps), encoding="utf-8")
    prefix.with_suffix(".ind").write_text("".join(f"{population}{i}\tU\t{population}\n" for i in range(10)),
                                          encoding="utf-8")
    return str(prefix)


def builds(tmp_path: Path, same_build: bool) -> tuple[str, str]:
    """File A of 300 SNPs; file B the same SNPs (alleles swapped at random) on
    one build, or 300 unrelated SNPs that happen to sit at A's coordinates on
    another."""
    rng = random.Random(7)
    a = [(1000 * k, rng.choice(ALLELES)) for k in range(1, 301)]
    b = [(pos, rng.choice([al, al[::-1]]) if same_build else rng.choice(ALLELES)) for pos, al in a]
    return write(tmp_path / "a", a, "A", rng), write(tmp_path / "b", b, "B", rng)


def test_merging_another_build_is_refused(tmp_path):
    a, b = builds(tmp_path, same_build=False)
    with pytest.raises(ValueError, match=r"file A and file B disagree on the alleles of \d+ of the 300 comparable SNPs at "
                                         r"positions they share \(\d+%\).*different genome builds"):
        pm.merge(a, b, str(tmp_path / "m"), "eigenstrat")


def test_a_refused_merge_writes_nothing(tmp_path):
    a, b = builds(tmp_path, same_build=False)
    with pytest.raises(ValueError):
        pm.merge(a, b, str(tmp_path / "m"), "eigenstrat")
    assert not (tmp_path / "m.geno").exists()


def test_merging_one_build_keeps_every_snp(tmp_path):
    a, b = builds(tmp_path, same_build=True)
    stats = pm.merge(a, b, str(tmp_path / "m"), "eigenstrat")
    assert stats["snps_merged"] == 300


def test_the_cli_refuses_another_build(tmp_path):
    a, b = builds(tmp_path, same_build=False)
    r = subprocess.run(["popmix", "merge", "-a", a, "-b", b, "-o", str(tmp_path / "m"), "-of", "eigenstrat"],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "lift one over to the other's build before merging" in " ".join(r.stderr.split())
