"""A sample listed twice is refused, not counted twice (TASKS.md Q2).

Found by hardening/invariance.py on AADR: an .ind with one Han sample
listed again (a second line, a second genotype column) was read without a
word, the sample counted twice, every f2 block of Han changed. A sample
file names each sample once: an EIGENSTRAT .ind and a VCF header by ID, a
PLINK .fam or PED by family and ID together (family data reuses IIDs such
as `1` in every family).
"""

from __future__ import annotations

import pytest

import popmix as pm


def vcf_text(names: list[str]) -> str:
    rows = "".join(
        f"1\t{1000 * (i + 1)}\trs{i}\tA\tG\t.\tPASS\t.\tGT" + "".join(
            "\t" + ("0/0", "0/1", "1/1")[(i + j) % 3] for j in range(len(names))) + "\n"
        for i in range(20)
    )
    return ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(names) + "\n" + rows)


@pytest.fixture
def plink_set(tmp_path):
    vcf = tmp_path / "x.vcf"
    vcf.write_text(vcf_text(["s0", "s1", "s2", "s3"]), encoding="utf-8")
    pm.convertf(str(vcf), str(tmp_path / "p"), output_format="plink",
                relabel={"s0": "A", "s1": "A", "s2": "B", "s3": "B"})
    return tmp_path / "p"


def test_a_vcf_naming_a_sample_twice_is_refused(tmp_path):
    vcf = tmp_path / "x.vcf"
    vcf.write_text(vcf_text(["s0", "s1", "s0"]), encoding="utf-8")
    with pytest.raises(ValueError, match="'s0' is listed twice") as err:
        pm.read_vcf(str(vcf))
    assert "counted twice" in str(err.value)


def test_an_ind_listing_a_sample_twice_is_refused_at_its_line(plink_set, tmp_path):
    pm.convertf(str(plink_set), str(tmp_path / "e"), output_format="packedancestrymap")
    ind = tmp_path / "e.ind"
    lines = ind.read_text(encoding="utf-8").splitlines()
    ind.write_text("\n".join([*lines[:3], lines[0]]) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="line 4") as err:
        pm.extract_f2(str(tmp_path / "e"), ["A", "B"])
    assert "'s0' is listed twice (first on line 1)" in str(err.value)


def test_a_fam_listing_a_family_and_id_twice_is_refused(plink_set):
    fam = plink_set.with_suffix(".fam")
    lines = fam.read_text(encoding="utf-8").splitlines()
    lines[3] = lines[0]
    fam.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="'A s0' is listed twice"):
        pm.dataset_info(str(plink_set))


def test_a_fam_reusing_an_id_in_another_family_is_read(plink_set):
    fam = plink_set.with_suffix(".fam")
    lines = fam.read_text(encoding="utf-8").splitlines()
    lines[3] = lines[3].replace("s3", "s0")
    fam.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert pm.dataset_info(str(plink_set))["n_samples"] == 4
