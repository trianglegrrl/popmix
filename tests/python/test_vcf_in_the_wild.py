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


GVCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    + COLUMNS + "\tFORMAT\ts0\n"
    "chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:GQ\t0/0:1\n"
    "chr1\t1000\t.\tA\tG,<*>\t30\tPASS\t.\tGT:GQ\t0/1:30\n"
    "chr1\t1001\t.\tC\t<*>\t0\t.\tEND=1999\tGT:GQ\t0/0:50\n"
    "chr1\t2000\t.\tT\tC,<NON_REF>\t40\tPASS\t.\tGT:GQ\t1/1:40\n"
    "chr1\t3000\t.\tG\tA,<*>\t50\tPASS\t.\tGT:GQ\t0/2:50\n"
    "chr1\t4000\t.\tG\tA,T,<*>\t50\tPASS\t.\tGT:GQ\t1/2:50\n"
)


def test_a_gvcf_s_variant_sites_are_read_past_its_placeholder_allele(tmp_path):
    # found writing Q1's gVCF shapes: DeepVariant and GATK list every
    # variant as `G,<*>` (or `G,<NON_REF>`), "this allele or any other", so
    # each was skipped as multiallelic and a gVCF read as almost no SNPs
    path = tmp_path / "x.g.vcf"
    path.write_text(GVCF, encoding="utf-8")
    with pytest.warns(pm.PopmixWarning) as seen:
        data = pm.read_vcf(str(path))
    assert data.n_snps == 3
    assert [s.position_bp for s in data.snps] == [1000, 2000, 3000]
    # 0/1, 1/1, and 0/2: a call of the placeholder is no call (3, missing)
    assert data.to_numpy()[:, 0].tolist() == [1, 2, 3]
    message = str(seen[0].message)
    assert "skipped 3 records" in message
    assert "1 multiallelic" in message
    assert "2 gVCF reference blocks" in message


def test_an_imputation_server_vcf_is_read_by_its_hard_calls(tmp_path):
    # Minimac4 (Michigan, TOPMed): phased GT beside dosages, chr:pos:ref:alt
    # IDs, a haploid chrX call
    path = tmp_path / "chr22.dose.vcf.gz"
    text = (
        '##fileformat=VCFv4.1\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        + COLUMNS + "\tFORMAT\ts0\ts1\n"
        "chr22\t16050075\tchr22:16050075:A:G\tA\tG\t.\tPASS\tR2=0.1;IMPUTED\tGT:DS:HDS:GP\t"
        "0|0:0:0,0:1,0,0\t0|1:1.002:0.001,1.001:0,0.998,0.002\n"
        "chrX\t2781514\tchrX:2781514:C:T\tC\tT\t.\tPASS\tR2=0.9;TYPED\tGT:DS:HDS:GP\t"
        "1:1:1:0,1\t0|1:1:0,1:0,1,0\n"
    )
    path.write_bytes(gzip.compress(text.encode()))
    data = pm.read_vcf(str(path))
    assert [s.id for s in data.snps] == ["chr22:16050075:A:G", "chrX:2781514:C:T"]
    assert data.to_numpy().tolist() == [[0, 1], [2, 1]]
