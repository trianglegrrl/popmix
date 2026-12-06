"""TGENO is read a chunk of SNPs at a time, as PACKEDANCESTRYMAP is (TASKS.md Q6).

AADR v66 is distributed as TGENO, which stores genotypes sample by sample.
Every command that reads genotypes (coverage, f3, f4, SFS, kinship, PCA,
ADMIXTURE) read a TGENO whole into memory, transposed one genotype at a
time: on all of AADR (23,089 samples x 1.23M SNPs) `popmix samples` took 15
minutes and 34 GB. It now streams it, and finds each sample's ploidy from
its own record. Each result here must equal the same command's on a
PACKEDANCESTRYMAP copy, on data with a pseudo-haploid population.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import popmix as pm

SMALL = "tests/golden/dates/family_chr20_22"
POPS = ["French", "Yoruba", "Simulation", "Simulation.1"]


@pytest.fixture(scope="module")
def copies(tmp_path_factory) -> tuple[str, str]:
    """The small data with Simulation.1 made pseudo-haploid (each het call
    made homozygous), as TGENO and as PACKEDANCESTRYMAP."""
    d = tmp_path_factory.mktemp("tgeno_streamed")
    text = d / "text"
    subprocess.run(["popmix", "convertf", "-i", SMALL, "-o", str(text), "-of", "eigenstrat"], check=True,
                   capture_output=True)
    inds = Path(f"{text}.ind").read_text(encoding="utf-8").splitlines()
    cols = [i for i, line in enumerate(inds) if line.split()[2] == "Simulation.1"]
    rows = []
    for j, line in enumerate(Path(f"{text}.geno").read_text(encoding="utf-8").splitlines()):
        row = list(line)
        for i in cols:
            if row[i] == "1":
                row[i] = "2" if (i + j) % 2 else "0"
        rows.append("".join(row))
    Path(f"{text}.geno").write_text("\n".join(rows) + "\n", encoding="utf-8")
    out = []
    for fmt in ("tgeno", "packedancestrymap"):
        subprocess.run(["popmix", "convertf", "-i", str(text), "-o", str(d / fmt), "-of", fmt], check=True,
                       capture_output=True)
        out.append(str(d / fmt))
    assert pm.detect_format(out[0]) == "TGENO"
    return out[0], out[1]


def test_coverage_and_ploidy(copies):
    tgeno, packed = (pm.sample_coverage(p) for p in copies)
    pd.testing.assert_frame_equal(tgeno, packed)


def test_the_pseudohaploid_population_is_found_pseudohaploid(copies):
    table = pm.sample_coverage(copies[0])
    assert set(table.loc[table["pop"] == "Simulation.1", "ploidy"]) == {1}


def test_f4(copies):
    tgeno, packed = (pm.qpdstat(p, POPS[0], POPS[1], POPS[2], POPS[3]) for p in copies)
    pd.testing.assert_frame_equal(tgeno, packed)


def test_f3(copies):
    tgeno, packed = (pm.qp3pop(p, POPS[3], POPS[0], POPS[1]) for p in copies)
    pd.testing.assert_frame_equal(tgeno, packed)


def test_sfs(copies):
    tgeno, packed = (pm.sfs(p, ["French", "Yoruba"]) for p in copies)
    np.testing.assert_array_equal(np.asarray(tgeno.data), np.asarray(packed.data))


def test_king(copies):
    tgeno, packed = (pm.king(p, ["French", "Yoruba"]) for p in copies)
    pd.testing.assert_frame_equal(tgeno, packed)


def test_read(copies):
    tgeno, packed = (pm.read_kinship(p, ["Simulation.1"]) for p in copies)
    pd.testing.assert_frame_equal(tgeno, packed)


def test_pca(copies):
    tgeno, packed = (pm.smartpca(p, ["French", "Yoruba", "Simulation"], ["Simulation.1"], n_components=2,
                                 outlier_iterations=0) for p in copies)
    np.testing.assert_array_equal(tgeno.eigenvalues, packed.eigenvalues)
    pd.testing.assert_frame_equal(tgeno.coords, packed.coords)


def test_admixture(copies):
    tgeno, packed = (pm.admixture(p, 2, ["French", "Yoruba"]) for p in copies)
    np.testing.assert_array_equal(np.asarray(tgeno.Q), np.asarray(packed.Q))


def test_f2_blocks(copies):
    """f2 extraction reads a TGENO a chromosome at a time (three here)."""
    tgeno, packed = (pm.extract_f2(p, POPS) for p in copies)
    assert list(tgeno.block_lengths) == list(packed.block_lengths)
    for i, a in enumerate(POPS):
        for b in POPS[i + 1:]:
            assert tgeno.f2(a, b) == packed.f2(a, b), (a, b)


def test_f2_directory(copies, tmp_path):
    for p, name in zip(copies, ("tgeno", "packed")):
        pm.extract_f2_to_dir(p, str(tmp_path / name), POPS)
    for f in sorted((tmp_path / "packed").glob("*.npy")):
        np.testing.assert_array_equal(np.load(tmp_path / "tgeno" / f.name), np.load(f), err_msg=f.name)
