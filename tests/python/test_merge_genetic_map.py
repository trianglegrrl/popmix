"""A merge keeps the genetic map of whichever file has one.

A merged SNP is file A's record. Merging your own VCF (A) with a reference
panel (B), the order README.md's walkthrough first gave, left every SNP at
0 cM, as a VCF's are, and the DATES and ROLLOFF that follow refused the
merged data. When file A has no map, file B's is used.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

import popmix as pm

SMALL = "tests/golden/dates/family_chr20_22"


def popmix(*args: str) -> None:
    subprocess.run(["popmix", *args], check=True, capture_output=True)


@pytest.fixture(scope="module")
def merged(tmp_path_factory) -> tuple[str, str]:
    """The admixed samples as a VCF (no map), merged first with the sources."""
    d = tmp_path_factory.mktemp("merge_map")
    popmix("convertf", "-i", SMALL, "-o", str(d / "admixed.vcf"), "-of", "vcf", "--populations", "Simulation.1")
    popmix("convertf", "-i", SMALL, "-o", str(d / "sources"), "-of", "eigenstrat", "--populations", "French,Yoruba")
    popmix("merge", "-a", str(d / "admixed.vcf"), "-b", str(d / "sources"), "-o", str(d / "merged"),
           "-of", "eigenstrat")
    return str(d / "merged"), str(d / "sources")


def test_the_merged_snps_keep_the_sources_map(merged):
    out, sources = merged
    cm = {line.split()[0]: line.split()[2] for line in Path(f"{sources}.snp").read_text(encoding="utf-8").splitlines()}
    rows = [line.split() for line in Path(f"{out}.snp").read_text(encoding="utf-8").splitlines()]
    assert [r[2] for r in rows] == [cm[r[0]] for r in rows]


def test_dates_runs_on_the_merged_data(merged):
    out, _ = merged
    relabel = Path(out).parent / "relabel"
    ids = [line.split()[0] for line in Path(f"{out}.ind").read_text(encoding="utf-8").splitlines()]
    # a VCF's samples are their own populations: put the admixed ones together
    relabel.write_text("".join(f"{i} Admixed\n" for i in ids[:4]), encoding="utf-8")
    popmix("convertf", "-i", out, "-o", f"{out}_labelled", "-of", "eigenstrat", "--relabel", str(relabel))
    result = pm.dates(f"{out}_labelled", "Admixed", ["French", "Yoruba"], jackknife=False)
    assert result.fit.decay_rate > 0
