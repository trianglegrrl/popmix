"""ROLLOFF reads any format with a genetic map, not only EIGENSTRAT's .snp.

Its jackknife weights count each chromosome's SNPs, which it read from
PREFIX.snp whatever the format: a PLINK set, whose map is in its .bim, failed
with "File not found: PREFIX.snp". The same data as PLINK and as EIGENSTRAT
now give the same result.
"""

from __future__ import annotations

import subprocess

import numpy as np
import pytest

import popmix as pm

SMALL = "tests/golden/dates/family_chr20_22"


@pytest.fixture(scope="module")
def plink(tmp_path_factory) -> str:
    out = tmp_path_factory.mktemp("plink") / "fam"
    subprocess.run(["popmix", "convertf", "-i", SMALL, "-o", str(out), "-of", "plink"], check=True,
                   capture_output=True)
    return str(out)


def test_rolloff_reads_plink(plink):
    ours = pm.rolloff(plink, "Simulation.1", ["French", "Yoruba"])
    theirs = pm.rolloff(SMALL, "Simulation.1", ["French", "Yoruba"])
    assert ours.decay == theirs.decay


def test_its_jackknife_is_the_same(plink):
    ours = pm.rolloff(plink, "Simulation.1", ["French", "Yoruba"])
    theirs = pm.rolloff(SMALL, "Simulation.1", ["French", "Yoruba"])
    np.testing.assert_array_equal(np.asarray(ours.bins["zscore"]), np.asarray(theirs.bins["zscore"]))


def test_the_cli_reads_plink(plink):
    r = subprocess.run(["popmix", "rolloff", "-i", plink, "--admixed", "Simulation.1", "--sources", "French,Yoruba"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
