"""Damaged genotype files are refused, not read as something else (TASKS.md Q1).

Found by hardening/torture.py: popmix read an EIGENSTRAT .geno character
other than 0, 1, 2 or 9 as missing, and ignored .geno lines past the .snp
file's SNPs (AdmixTools 8 convertf refuses both). Each case is checked on the
reader that holds the data in memory and on the f2 pipeline, which maps
well-formed text in place and falls back to the reader for CRLF lines.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import popmix as pm

N_SNPS, POPS = 40, ("A", "A", "B", "B")


def write(prefix: Path, geno_lines: list[str], n_snps: int = N_SNPS, crlf: bool = False) -> str:
    end = "\r\n" if crlf else "\n"
    Path(f"{prefix}.ind").write_text("".join(f"s{i} U {p}\n" for i, p in enumerate(POPS)), encoding="utf-8")
    Path(f"{prefix}.snp").write_text(
        "".join(f"rs{i} 1 {i * 0.01:.2f} {1000 * (i + 1)} A G\n" for i in range(n_snps)), encoding="utf-8")
    Path(f"{prefix}.geno").write_bytes("".join(x + end for x in geno_lines).encode())
    return str(prefix)


def good_lines() -> list[str]:
    rng = np.random.default_rng(1)
    return ["".join(str(g) for g in rng.integers(0, 3, len(POPS))) for _ in range(N_SNPS)]


def readers(prefix: str) -> dict[str, object]:
    return {
        "in memory": lambda: pm.read_eigenstrat(prefix),
        "f2 pipeline": lambda: pm.extract_f2(prefix, populations=["A", "B"]),
    }


@pytest.mark.parametrize("crlf", [False, True], ids=["mapped", "crlf"])
@pytest.mark.parametrize("bad", ["3", "X", "-"])
def test_a_geno_character_other_than_0129_is_refused(tmp_path, bad, crlf):
    lines = good_lines()
    lines[5] = bad + lines[5][1:]
    prefix = write(tmp_path / "g", lines, crlf=crlf)
    for name, read in readers(prefix).items():
        with pytest.raises(ValueError, match="line 6") as err:
            read()
        assert repr(bad) in str(err.value), name


@pytest.mark.parametrize("crlf", [False, True], ids=["mapped", "crlf"])
def test_a_geno_with_more_lines_than_snps_is_refused(tmp_path, crlf):
    lines = good_lines()
    prefix = write(tmp_path / "g", lines + [lines[-1]], crlf=crlf)
    for name, read in readers(prefix).items():
        with pytest.raises(ValueError, match="more lines than the 40 SNPs") as err:
            read()
        assert ".geno" in str(err.value), name


def test_a_snp_file_one_line_short_is_refused(tmp_path):
    prefix = write(tmp_path / "g", good_lines(), n_snps=N_SNPS - 1)
    for read in readers(prefix).values():
        with pytest.raises(ValueError, match="more lines than the 39 SNPs"):
            read()


@pytest.mark.parametrize("crlf", [False, True], ids=["mapped", "crlf"])
def test_a_well_formed_geno_still_reads(tmp_path, crlf):
    prefix = write(tmp_path / "g", good_lines(), crlf=crlf)
    assert pm.read_eigenstrat(prefix).n_snps == N_SNPS
    assert pm.extract_f2(prefix, populations=["A", "B"]).populations == ["A", "B"]


VCF_HEAD = (
    "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n"
)


def write_vcf(path: Path, bad: str | None) -> str:
    rng = np.random.default_rng(2)
    rows = []
    for i in range(N_SNPS):
        gts = [f"{a}/{b}" for a, b in rng.integers(0, 2, (4, 2))]
        if bad is not None and i == 5:
            gts[2] = bad
        rows.append(f"1\t{1000 * (i + 1)}\trs{i}\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(gts) + "\n")
    path.write_text(VCF_HEAD + "".join(rows), encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("bad", ["0/1/1", "0/5", "2|0", "A/B", "", "0/"])
def test_a_vcf_genotype_that_is_not_0_1_or_missing_is_refused(tmp_path, bad):
    path = write_vcf(tmp_path / "x.vcf", bad)
    with pytest.raises(ValueError, match="line 10") as err:
        pm.read_vcf(path)
    assert "s2" in str(err.value)


@pytest.mark.parametrize("ok", ["./.", ".|.", ".", "./1", "1", "0|1", "1/0"])
def test_missing_haploid_and_half_calls_still_read(tmp_path, ok):
    assert pm.read_vcf(write_vcf(tmp_path / "x.vcf", ok)).n_snps == N_SNPS


BOM = "﻿"


def test_a_byte_order_mark_is_not_part_of_the_first_sample(tmp_path):
    prefix = write(tmp_path / "g", good_lines())
    for ext in (".ind", ".snp"):
        path = Path(f"{prefix}{ext}")
        path.write_text(BOM + path.read_text(encoding="utf-8"), encoding="utf-8")
    data = pm.read_eigenstrat(prefix)
    assert data.samples[0].id == "s0"
    assert data.n_snps == N_SNPS


def test_a_byte_order_mark_in_plink_and_vcf_files_is_skipped(tmp_path):
    vcf = Path(write_vcf(tmp_path / "x.vcf", None))
    vcf.write_text(BOM + vcf.read_text(encoding="utf-8"), encoding="utf-8")
    assert pm.read_vcf(str(vcf)).samples[0].id == "s0"
    plink = tmp_path / "p"
    pm.convertf(str(vcf), str(plink), output_format="plink")
    for ext in (".fam", ".bim"):
        path = Path(f"{plink}{ext}")
        path.write_text(BOM + path.read_text(encoding="utf-8"), encoding="utf-8")
    data = pm.read_plink(str(plink))
    assert data.samples[0].id == "s0"
    assert data.n_snps == N_SNPS


@pytest.mark.parametrize("packed", ["packedancestrymap", "tgeno"])
def test_a_packed_geno_read_as_eigenstrat_text_says_it_is_packed(tmp_path, packed):
    prefix = write(tmp_path / "g", good_lines())
    out = tmp_path / packed
    pm.convertf(prefix, str(out), output_format=packed)
    with pytest.raises(ValueError, match="packed .geno") as err:
        pm.read_eigenstrat(str(out))
    assert "read_genotypes" in str(err.value)
