"""f2 extraction when no SNP passes the filters (hardening/ancient_pool.py).

With maxmiss 0 a SNP needs a genotype in every population, and a few
low-coverage ancient samples share none. admixtools2 stops ("No SNPs
remain! Select fewer populations, in particular fewer populations with low
coverage!"); popmix returned f2 blocks with no blocks, whose statistics
were None, and warned of other things.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import popmix as pm

NO_SNPS = (r"no SNP passes the filters for these 3 populations, so there are no f2 blocks: with maxmiss 0 a SNP "
           r"needs a genotype in every population \(raise maxmiss, or leave out the populations with the least "
           r"data\)$")


def _never_together(tmp_path: Path) -> str:
    """40 SNPs; A and B always called, C called at none of them."""
    samples = [(f"A{i}", "A") for i in range(4)] + [(f"B{i}", "B") for i in range(4)] + [("C0", "C"), ("C1", "C")]
    snps = [f"rs{k}\t1\t{0.001 * k:.6f}\t{1000 + 100 * k}\tA\tG" for k in range(40)]
    geno = ["2011" + "0210" + "99" for _ in range(40)]
    prefix = tmp_path / "sparse"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def test_extract_f2_refuses_when_no_snp_passes(tmp_path):
    with pytest.raises(pm.InputError, match=NO_SNPS):
        pm.extract_f2(_never_together(tmp_path), ["A", "B", "C"])


def test_extract_f2_to_dir_refuses_when_no_snp_passes(tmp_path):
    with pytest.raises(pm.InputError, match=NO_SNPS):
        pm.extract_f2_to_dir(_never_together(tmp_path), str(tmp_path / "f2"), ["A", "B", "C"])


def test_the_populations_with_data_still_extract(tmp_path):
    f2 = pm.extract_f2(_never_together(tmp_path), ["A", "B"])
    assert sum(f2.block_lengths) == 40


def _disjoint(tmp_path: Path) -> str:
    """40 SNPs; A and B always called, C only at even SNPs, D only at odd
    ones: C and D share none."""
    samples = [(f"A{i}", "A") for i in range(4)] + [(f"B{i}", "B") for i in range(4)] + \
        [("C0", "C"), ("D0", "D")]
    snps = [f"rs{k}\t1\t{0.001 * k:.6f}\t{1000 + 100 * k}\tA\tG" for k in range(40)]
    geno = ["2011" + "0210" + ("29" if k % 2 == 0 else "92") for k in range(40)]
    prefix = tmp_path / "disjoint"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


DROPPED = (r"no f2 block is left for these 4 populations: no SNP passes the filters, or every block holds a "
           r"pair of populations with no SNP called in both, so its f2 is undefined and the block is dropped \(as "
           r"admixtools2 drops it\); leave out the populations with the least data \(popmix samples lists "
           r"each sample's calls\)$")


def test_blocks_dropped_for_a_pair_with_no_snp_in_common_are_said(tmp_path):
    """AADR's 3,898 groups at maxmiss 1 (TASKS.md Q6): SNPs pass, but every
    block has a pair of single low-coverage samples with no SNP in common.
    popmix said no SNP passed."""
    with pytest.raises(pm.InputError, match=DROPPED):
        pm.extract_f2(_disjoint(tmp_path), ["A", "B", "C", "D"], maxmiss=1.0)


def test_a_directory_refused_is_left_without_arrays(tmp_path):
    """The refusal came after 79 GB of arrays were written, and left them."""
    out = tmp_path / "f2"
    with pytest.raises(pm.InputError, match=DROPPED):
        pm.extract_f2_to_dir(_disjoint(tmp_path), str(out), ["A", "B", "C", "D"], maxmiss=1.0)
    assert sorted(p.name for p in out.glob("*.npy")) == []
