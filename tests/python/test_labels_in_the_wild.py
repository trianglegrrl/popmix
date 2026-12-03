"""Sample and population labels as they come from the wild (TASKS.md Q1).

A VCF's tab-separated header can name a sample `John Doe`; .fam, .ind,
.pedind and .ped split their columns on any whitespace, so convertf wrote a
file that read back as other samples and populations. Labels in UTF-8 are
read and written as they are; a sample file in another encoding is refused
with its line and how to convert it.
"""

from __future__ import annotations

import pytest

import popmix as pm

HEAD = (
    "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
)


def write_vcf(path, names: list[str]) -> str:
    rows = "".join(
        f"1\t{1000 * (i + 1)}\trs{i}\tA\tG\t.\tPASS\t.\tGT" + "\t0/1" * len(names) + "\n" for i in range(5)
    )
    path.write_text(HEAD + "".join(f"\t{n}" for n in names) + "\n" + rows, encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("fmt", ["plink", "eigenstrat", "packedancestrymap", "tgeno", "ancestrymap", "ped"])
def test_a_sample_name_with_a_space_is_refused_where_columns_split_on_spaces(tmp_path, fmt):
    vcf = write_vcf(tmp_path / "x.vcf", ["John Doe", "s1"])
    assert pm.read_vcf(vcf).samples[0].id == "John Doe"
    with pytest.raises(ValueError, match="'John Doe'") as err:
        pm.convertf(vcf, str(tmp_path / "out"), output_format=fmt)
    assert "whitespace" in str(err.value)
    assert "bcftools reheader" in str(err.value)
    assert list(tmp_path.glob("out*")) == []


def test_a_population_with_a_space_is_refused_too(tmp_path):
    vcf = write_vcf(tmp_path / "x.vcf", ["s0", "s1"])
    with pytest.raises(ValueError, match="population 'Lake Baikal'"):
        pm.convertf(vcf, str(tmp_path / "out"), output_format="plink", relabel={"s0": "Lake Baikal"})


def test_a_vcf_keeps_a_sample_name_with_a_space(tmp_path):
    vcf = write_vcf(tmp_path / "x.vcf", ["John Doe", "s1"])
    pm.convertf(vcf, str(tmp_path / "out"), output_format="vcf")
    assert pm.read_vcf(str(tmp_path / "out.vcf")).samples[0].id == "John Doe"


@pytest.mark.parametrize("fmt", ["plink", "eigenstrat", "tgeno"])
def test_utf8_labels_go_round_every_format(tmp_path, fmt):
    names = ["Perú_1", "Ñandú_2", "Zürich_3", "日本_4"]
    vcf = write_vcf(tmp_path / "x.vcf", names)
    pm.convertf(vcf, str(tmp_path / "out"), output_format=fmt)
    assert [s.id for s in pm.read_genotypes(str(tmp_path / "out")).samples] == names


@pytest.mark.parametrize(("ext", "line"), [(".fam", "Ñandú s1 0 0 0 -9\n"), (".ind", "s1 U Ñandú\n")])
def test_a_sample_file_not_in_utf8_names_its_line_and_the_fix(tmp_path, ext, line):
    vcf = write_vcf(tmp_path / "x.vcf", ["s0", "s1"])
    fmt = "plink" if ext == ".fam" else "eigenstrat"
    pm.convertf(vcf, str(tmp_path / "out"), output_format=fmt)
    sample_file = tmp_path / f"out{ext}"
    first = sample_file.read_text(encoding="utf-8").splitlines()[0]
    sample_file.write_bytes((first + "\n" + line).encode("latin-1"))
    with pytest.raises(ValueError, match="line 2") as err:
        pm.dataset_info(str(tmp_path / "out"))
    assert "not UTF-8" in str(err.value)
    assert "iconv" in str(err.value)
