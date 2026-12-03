"""VCF files as they come from the wild (TASKS.md Q1).

Found by hardening/real_files.py on public files: gnomAD's .vcf.bgz was not
taken for a VCF, a sites-only VCF (ClinVar, dbSNP) was refused with a
message about header columns, a data line short of samples gave a bare
column count, and listing a VCF's samples read every genotype in it.
"""

from __future__ import annotations

import gzip

import pytest

import popmix as pm

HEAD = (
    "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


def vcf_text(n_snps: int = 5) -> str:
    rows = "".join(f"1\t{1000 * (i + 1)}\trs{i}\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\n" for i in range(n_snps))
    return HEAD + COLUMNS + "\tFORMAT\ts0\ts1\n" + rows


@pytest.mark.parametrize("name", ["x.vcf.bgz", "x.VCF.BGZ"])
def test_a_vcf_bgz_is_a_vcf_by_its_path(tmp_path, name):
    path = tmp_path / name
    path.write_bytes(gzip.compress(vcf_text().encode()))
    info = pm.dataset_info(str(path))
    assert info["format"] == "vcf"
    assert info["n_snps"] == 5
    assert pm.read_vcf(str(path)).n_snps == 5


def test_a_vcf_bgz_is_found_by_its_prefix(tmp_path):
    (tmp_path / "x.vcf.bgz").write_bytes(gzip.compress(vcf_text().encode()))
    assert pm.dataset_info(str(tmp_path / "x"))["n_samples"] == 2


def test_a_gzipped_vcf_named_vcf_is_read_by_its_contents(tmp_path):
    path = tmp_path / "x.vcf"
    path.write_bytes(gzip.compress(vcf_text().encode()))
    assert pm.read_vcf(str(path)).n_snps == 5


def test_a_sites_only_vcf_is_refused_as_one(tmp_path):
    path = tmp_path / "sites.vcf"
    path.write_text(HEAD + COLUMNS + "\n1\t1000\trs0\tA\tG\t.\tPASS\t.\n", encoding="utf-8")
    with pytest.raises(ValueError, match="sites-only VCF") as err:
        pm.dataset_info(str(path))
    assert "no genotypes" in str(err.value)


def test_a_data_line_short_of_samples_names_the_header_samples(tmp_path):
    path = tmp_path / "x.vcf"
    text = vcf_text().replace("\t0/1\t1/1\n", "\t0/1\n", 1)
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="line 5") as err:
        pm.read_vcf(str(path))
    assert "the header names 2 samples" in str(err.value)
    assert "1 sample column" in str(err.value)


def test_a_vcf_s_samples_are_listed_from_its_header_alone(tmp_path):
    # a damaged data line: the samples are still listed, the genotypes refused
    path = tmp_path / "x.vcf"
    path.write_text(vcf_text().replace("0/1", "0/7", 1), encoding="utf-8")
    assert pm.list_populations(str(path)) == [("s0", 1), ("s1", 1)]
    with pytest.raises(ValueError, match="invalid genotype"):
        pm.read_vcf(str(path))


@pytest.mark.parametrize(("name", "hint"), [("x.bcf", "bcftools view"), ("x.pgen", "plink2 --pfile")])
def test_a_format_popmix_does_not_read_is_named_with_its_conversion(tmp_path, name, hint):
    (tmp_path / name).write_bytes(b"\0" * 16)
    for given in (tmp_path / name, tmp_path / "x"):
        with pytest.raises(FileNotFoundError, match="No genotype files found") as err:
            pm.dataset_info(str(given))
        assert hint in str(err.value), given


def test_a_prefix_with_a_vcf_and_plink_files_is_the_plink_set(tmp_path):
    # found on 1000 Genomes chr10, its .vcf.gz beside plink2's .bed of it: a
    # bare prefix took the VCF, leaving the PLINK set unreachable
    vcf = tmp_path / "x.vcf.gz"
    vcf.write_bytes(gzip.compress(vcf_text().encode()))
    pm.convertf(str(vcf), str(tmp_path / "x"), output_format="plink")
    assert pm.dataset_info(str(tmp_path / "x"))["format"] == "plink"
    assert pm.dataset_info(str(vcf))["format"] == "vcf"
