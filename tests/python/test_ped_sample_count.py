"""A PED set whose .pedind and .ped disagree on the samples is refused.

The .ped holds a line per sample of the .pedind. With more lines, popmix
panicked on an index past the samples; with fewer, the samples without a
line read as homozygous at every SNP. Both are now errors that say which.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import popmix as pm

MAP = "1 s1 0.01 100 C T\n1 s2 0.02 200 G A\n"
PED = "P a 0 0 0 -9 C C G A\nP b 0 0 0 -9 C T A A\nP c 0 0 0 -9 T T G G\n"


def ped_set(tmp_path: Path, pedind: str) -> str:
    prefix = tmp_path / "x"
    Path(f"{prefix}.map").write_text(MAP, encoding="utf-8")
    Path(f"{prefix}.ped").write_text(PED, encoding="utf-8")
    Path(f"{prefix}.pedind").write_text(pedind, encoding="utf-8")
    return str(prefix)


def test_more_ped_lines_than_samples(tmp_path):
    prefix = ped_set(tmp_path, "P a 0 0 0 -9\nP b 0 0 0 -9\n")
    with pytest.raises(pm.InputError, match=r"at line 3: the \.ped has more lines than the 2 samples in the \.pedind"):
        pm.read_genotypes(prefix)


def test_fewer_ped_lines_than_samples(tmp_path):
    prefix = ped_set(tmp_path, "P a 0 0 0 -9\nP b 0 0 0 -9\nP c 0 0 0 -9\nP d 0 0 0 -9\n")
    with pytest.raises(pm.InputError, match=r"the \.ped has 3 lines, fewer than the 4 samples in the \.pedind"):
        pm.read_genotypes(prefix)


def test_matching_samples_read(tmp_path):
    prefix = ped_set(tmp_path, "P a 0 0 0 -9\nP b 0 0 0 -9\nP c 0 0 0 -9\n")
    assert pm.read_genotypes(prefix).n_samples == 3
