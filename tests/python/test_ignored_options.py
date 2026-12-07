"""Options a command would ignore are refused, not dropped in silence.

f2 blocks saved by `extract-f2` were filtered when they were made, so the
options that act on genotypes (block size, maxmiss, chromosomes, ploidy, SNP
filters, sample selection) did nothing with --f2-dir; and `convertf --par`
ignored the subset options given beside the parameter file, which has its
own (poplistname, badsnpname, chrom, ...). Both now stop and say why.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

SMALL = "tests/golden/dates/family_chr20_22"


def run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["popmix", *args], capture_output=True, text=True)


@pytest.fixture(scope="module")
def f2_dir(tmp_path_factory) -> str:
    out = tmp_path_factory.mktemp("f2") / "blocks"
    r = run("extract-f2", "-i", SMALL, "-o", str(out), "--populations", "French,Yoruba,Simulation,Simulation.1")
    assert r.returncode == 0, r.stderr
    return str(out)


@pytest.fixture(scope="module")
def id_file(tmp_path_factory) -> str:
    path = tmp_path_factory.mktemp("ids") / "snps.txt"
    snp = Path(f"{SMALL}.snp").read_text(encoding="utf-8").split()[0]
    path.write_text(snp + "\n", encoding="utf-8")
    return str(path)


GENOTYPE_ONLY = [
    ("--block-size", "0.1"), ("--maxmiss", "0.5"), ("--all-chromosomes",), ("--pseudohaploid", "diploid"),
    ("--transversions-only",), ("--minmaf", "0.05"), ("--keep-snps", "FILE"), ("--keep-inds", "FILE"),
]


def _args(option: tuple, id_file: str) -> list[str]:
    return [a.replace("FILE", id_file) for a in option]


@pytest.mark.parametrize("option", GENOTYPE_ONLY, ids=lambda o: o[0])
def test_f2_refuses_a_genotype_option_with_f2_dir(f2_dir, id_file, option):
    r = run("f2", "--f2-dir", f2_dir, "--pop1", "French", "--pop2", "Yoruba", *_args(option, id_file))
    assert r.returncode != 0
    assert (f"{option[0]} acts on genotypes (--input); f2 blocks saved by 'popmix extract-f2' (--f2-dir) were "
            "filtered when they were made") in " ".join(r.stderr.split())


@pytest.mark.parametrize("option", [("--block-size", "0.1"), ("--all-chromosomes",), ("--pseudohaploid", "diploid")],
                         ids=lambda o: o[0])
def test_qpdstat_refuses_a_genotype_option_with_f2_dir(f2_dir, id_file, option):
    r = run("qpdstat", "--f2-dir", f2_dir, "--pop1", "French", "--pop2", "Yoruba", "--pop3", "Simulation",
            "--pop4", "Simulation.1", *_args(option, id_file))
    assert r.returncode != 0
    assert f"{option[0]} acts on genotypes (--input)" in " ".join(r.stderr.split())


def test_qpadm_refuses_a_genotype_option_with_f2_dir(f2_dir):
    r = run("qpadm", "--f2-dir", f2_dir, "--target", "Simulation.1", "--left", "Yoruba", "--right",
            "French,Simulation", "--maxmiss", "0.5")
    assert r.returncode != 0
    assert "--maxmiss acts on genotypes (--input)" in " ".join(r.stderr.split())


def test_every_refused_option_is_named(f2_dir):
    r = run("f2", "--f2-dir", f2_dir, "--pop1", "French", "--pop2", "Yoruba", "--maxmiss", "0.5", "--block-size",
            "0.1")
    assert "--block-size, --maxmiss act on genotypes (--input)" in " ".join(r.stderr.split())


def test_f2_dir_alone_still_works(f2_dir):
    r = run("f2", "--f2-dir", f2_dir, "--pop1", "French", "--pop2", "Yoruba")
    assert r.returncode == 0, r.stderr


def test_the_options_still_work_with_input(id_file):
    r = run("f2", "-i", SMALL, "--pop1", "French", "--pop2", "Yoruba", "--maxmiss", "0.5", "--block-size", "0.1")
    assert r.returncode == 0, r.stderr


@pytest.fixture
def par(tmp_path) -> str:
    path = tmp_path / "convert.par"
    path.write_text(f"genotypename: {SMALL}.geno\nsnpname: {SMALL}.snp\nindivname: {SMALL}.ind\n"
                    f"outputformat: EIGENSTRAT\ngenotypeoutname: {tmp_path}/o.geno\nsnpoutname: {tmp_path}/o.snp\n"
                    f"indivoutname: {tmp_path}/o.ind\n", encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("option", [("--populations", "French"), ("--chromosomes", "20"), ("--region", "20:1-5000000"),
                                    ("--input-format", "eigenstrat"), ("--keep-inds", "FILE")],
                         ids=lambda o: o[0])
def test_convertf_par_refuses_the_subset_options(par, id_file, option):
    r = run("convertf", "--par", par, *_args(option, id_file))
    assert r.returncode != 0
    assert f"{option[0]}: give either --par or the options, not both" in " ".join(r.stderr.split())


def test_convertf_par_alone_still_works(par):
    r = run("convertf", "--par", par)
    assert r.returncode == 0, r.stderr


@pytest.mark.parametrize("option", [("--norm", "max"), ("--norm-value", "0.25"), ("--window-size", "1000000"),
                                    ("--compat", "readv2-2.01")], ids=lambda o: o[0])
def test_king_refuses_the_read_options(option):
    """KING-robust has no normalization or windows; these options set READ's."""
    r = run("kinship", "-i", SMALL, "--populations", "French", *option)
    assert r.returncode != 0
    assert f"{option[0]} applies to --method read, not king" in " ".join(r.stderr.split())


def test_king_alone_still_works():
    r = run("kinship", "-i", SMALL, "--populations", "French")
    assert r.returncode == 0, r.stderr
