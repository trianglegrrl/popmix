"""f2 extraction that keeps few of the SNPs warns (TASKS.md Q6).

f2 blocks of AADR's 497 groups of 10 or more samples kept 240 of its
1,150,639 autosomal SNPs: with maxmiss 0 a SNP missing in any population
is dropped, and many of the groups are ancient and sparse. qpAdm on those
blocks reported a fit on 240 SNPs with no warning. popmix warns when the
blocks keep less than 10% of the SNPs read.
"""

from __future__ import annotations

import subprocess
import warnings
from pathlib import Path

import popmix as pm


def caught(f) -> list[str]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f()
    return [str(x.message) for x in w if issubclass(x.category, pm.PopmixWarning)]


def few(m: list[str]) -> list[str]:
    return [x for x in m if "SNPs read" in x]


def _sparse(tmp_path: Path) -> str:
    """400 SNPs over 2 chromosomes; A and B called everywhere, C at the first
    10 of each chromosome's 200."""
    samples = [(f"A{i}", "A") for i in range(4)] + [(f"B{i}", "B") for i in range(4)] + [("C0", "C"), ("C1", "C")]
    snps, geno = [], []
    for chrom in (1, 2):
        for k in range(200):
            snps.append(f"rs{chrom}_{k}\t{chrom}\t{0.001 * k:.6f}\t{1000 + 100 * k}\tA\tG")
            c = "02" if k < 10 else "99"
            geno.append(("2011" if k % 2 else "0112") + ("0210" if k % 3 else "2100") + c)
    prefix = tmp_path / "sparse"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


MESSAGE = ("f2 blocks keep 20 of the 400 SNPs read (5.00%): with maxmiss 0 a SNP missing in any population is "
           "dropped, so a few populations with little data leave few SNPs, and every statistic rests on these "
           "alone. Raise maxmiss, or extract the populations of each model on their own")


def test_keeping_few_snps_warns(tmp_path):
    assert few(caught(lambda: pm.extract_f2(_sparse(tmp_path), ["A", "B", "C"]))) == [MESSAGE]


def test_keeping_few_snps_warns_when_written_to_a_directory(tmp_path):
    prefix = _sparse(tmp_path)
    assert few(caught(lambda: pm.extract_f2_to_dir(prefix, str(tmp_path / "f2"), ["A", "B", "C"]))) == [MESSAGE]


def test_keeping_most_snps_does_not_warn(tmp_path):
    assert few(caught(lambda: pm.extract_f2(_sparse(tmp_path), ["A", "B"]))) == []


def test_a_higher_maxmiss_names_itself(tmp_path):
    """With maxmiss 0.2, C's 1 of 3 populations missing is still too many."""
    messages = few(caught(lambda: pm.extract_f2(_sparse(tmp_path), ["A", "B", "C"], maxmiss=0.2)))
    assert messages == [MESSAGE.replace("with maxmiss 0 a SNP missing in any population is dropped",
                                        "with maxmiss 0.2 a SNP missing in more than that share of the "
                                        "populations is dropped")]


def test_the_cli_warns(tmp_path):
    r = subprocess.run(["popmix", "extract-f2", "-i", _sparse(tmp_path), "-o", str(tmp_path / "f2"),
                        "--populations", "A,B,C"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert MESSAGE in " ".join(r.stderr.split())
