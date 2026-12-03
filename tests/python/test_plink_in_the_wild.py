"""PLINK sets as they come from the wild (TASKS.md Q1).

Position 0 is how PLINK writes a SNP with no known position; sorted, those
come first on their chromosome and are read. One in the middle of a
chromosome was refused as unsorted without a word about position 0. SNP
IDs given as `.` or repeated are read as the SNPs they are, by position.
"""

from __future__ import annotations

import pytest

import popmix as pm

N_SNPS = 30


@pytest.fixture
def plink_set(tmp_path):
    names = [f"s{i}" for i in range(6)]
    rows = "".join(
        f"{1 + i // 10}\t{1000 * (i + 1)}\trs{i}\tA\tG\t.\tPASS\t.\tGT"
        + "".join("\t" + ("0/0", "0/1", "1/1")[(i + j) % 3] for j in range(6)) + "\n"
        for i in range(N_SNPS)
    )
    vcf = tmp_path / "x.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                   + "\t".join(names) + "\n" + rows, encoding="utf-8")
    pm.convertf(str(vcf), str(tmp_path / "p"), output_format="plink", relabel={
        "s0": "A", "s1": "A", "s2": "B", "s3": "B", "s4": "C", "s5": "C"})
    return tmp_path / "p"


def edit_bim(prefix, edit) -> None:
    bim = prefix.with_suffix(".bim")
    rows = [line.split("\t") for line in bim.read_text(encoding="utf-8").splitlines()]
    for i, row in enumerate(rows):
        edit(i, row)
    bim.write_text("".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")


def test_position_0_in_the_middle_of_a_chromosome_is_named_as_such(plink_set):
    edit_bim(plink_set, lambda i, row: row.__setitem__(3, "0") if i == 15 else None)
    with pytest.raises(ValueError, match="position 0 comes after") as err:
        pm.extract_f2(str(plink_set), ["A", "B", "C"])
    assert "no known position" in str(err.value)


def test_position_0_first_on_its_chromosome_is_read(plink_set):
    whole = pm.extract_f2(str(plink_set), ["A", "B", "C"])
    edit_bim(plink_set, lambda i, row: row.__setitem__(3, "0") if i == 10 else None)
    edited = pm.extract_f2(str(plink_set), ["A", "B", "C"])
    assert sum(edited.block_lengths) == sum(whole.block_lengths) == N_SNPS


@pytest.mark.parametrize("snp_id", [".", "rs_same"])
def test_repeated_snp_ids_are_read_as_their_snps(plink_set, snp_id):
    whole = pm.extract_f2(str(plink_set), ["A", "B", "C"])
    edit_bim(plink_set, lambda i, row: row.__setitem__(1, snp_id))
    edited = pm.extract_f2(str(plink_set), ["A", "B", "C"])
    assert edited.block_lengths == whole.block_lengths
    assert pm.dataset_info(str(plink_set))["n_snps"] == N_SNPS
