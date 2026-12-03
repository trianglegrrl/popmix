"""Q1, real files: popmix on genotype files from the wild, as they come.

Usage: python hardening/real_files.py OUT_DIR [--popmix popmix] [--timeout 1800]

Runs each case's commands on public files kept under /references and
/8tb/1000genomes, or on the VM under ~/data/real (hardening/fetch_real_files.sh):
1000 Genomes phase 3 VCF, BCF and PLINK, and 30x GRCh38; GIAB HG002; a
DeepVariant gVCF; gnomAD and ClinVar sites-only VCFs; dbSNP; with 4 threads, under /usr/bin/time, and
sorts each run as torture.py does (ok, refused, PANIC, HANG), with its time
and peak memory. A case whose file is not here is skipped. Writes
OUT_DIR/report.md and OUT_DIR/results.json.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path

# where the files are: here, or on the VM after hardening/fetch_real_files.sh
SEARCH = [Path("/references/1000genomes"), Path("/8tb/1000genomes"), Path("/references"),
          Path("/references/gnomad"), Path.home() / "data" / "real"]


def find(name: str) -> Path:
    """`name` in the first SEARCH directory holding it (else in the first)."""
    return next((d / name for d in SEARCH if (d / name).exists()), SEARCH[0] / name)


P3 = "ALL.{}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes"
CHR22 = find(P3.format("chr22") + ".vcf.gz")
CHR22_DBSNP = find("ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.dbsnp138.genotypes.vcf.gz")
CHR22_BGZ = find("chr22_renamed.vcf.bgz")
CHRMT = find("ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz")
# the BCF is v5 on the 1000 Genomes server, v5b here
CHR10_BCF = next((p for p in (find(P3.format("chr10") + ".bcf"), find(P3.format("chr10").replace("v5b", "v5") + ".bcf"))
                  if p.exists()), find(P3.format("chr10") + ".bcf"))
CHR10_BED = find(P3.format("chr10") + ".bed")
CHR10 = CHR10_BED.with_name(P3.format("chr10"))
PANEL = find("integrated_call_samples_v3.20130502.ALL.panel")
HIGHCOV22 = find("1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
HG002 = find("HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz")
DV_GVCF = find("HG002.output.g.vcf.gz")
DV_VCF = find("HG002.output.vcf.gz")
CLINVAR = find("clinvar.vcf.gz")
DBSNP = find("dbsnp_138.b37.vcf.gz")
GNOMAD_MT = find("gnomad.genomes.v3.1.sites.chrM.vcf.bgz")
GNOMAD_Y = find("gnomad.genomes.v3.1.2.sites.chrY.vcf.bgz")

PANIC_SIGNS = ("panicked at", "Traceback (most recent call last)", "Segmentation fault")


@dataclass
class Run:
    case: str
    command: str
    verdict: str
    exit_code: int | None
    seconds: float
    peak_mb: float
    detail: str


def cases(out: Path) -> dict[str, tuple[list[Path], list[tuple[str, list[str]]]]]:
    """Each case: the files it needs, and its (name, popmix arguments) runs."""
    relabel = out / "g1k_relabel.txt"
    g1k22 = out / "g1k_chr22"
    g1k10 = out / "g1k_chr10"
    return {
        "1000G chr22 VCF (2504 samples)": ([CHR22, PANEL], [
            ("info", ["info", str(CHR22)]),
            ("samples", ["samples", "-i", str(CHR22)]),
            ("convertf relabelled", ["convertf", "-i", str(CHR22), "-o", str(g1k22), "-of", "packedancestrymap",
                                     "--relabel", str(relabel)]),
            ("f2 GBR YRI", ["f2", "-i", str(g1k22), "--pop1", "GBR", "--pop2", "YRI"]),
            ("kinship", ["kinship", "-i", str(g1k22), "--populations", "GBR"]),
            ("pca", ["pca", "-i", str(g1k22), "--pca-pops", "GBR,YRI,CHB", "-o", str(out / "pca22")]),
        ]),
        "1000G chr22 VCF with dbSNP IDs": ([CHR22_DBSNP], [
            ("info", ["info", str(CHR22_DBSNP)]),
        ]),
        "1000G chrMT VCF (haploid calls)": ([CHRMT], [
            ("info", ["info", str(CHRMT)]),
            ("samples", ["samples", "-i", str(CHRMT)]),
        ]),
        "1000G chr22 as .vcf.bgz": ([CHR22_BGZ], [
            ("info", ["info", str(CHR22_BGZ)]),
            ("populations", ["populations", str(CHR22_BGZ)]),
        ]),
        "1000G chr10 BCF (not read)": ([CHR10_BCF], [
            ("info", ["info", str(CHR10_BCF)]),
        ]),
        "1000G chr10 PLINK (3.5M SNPs)": ([CHR10_BED, PANEL], [
            ("info (VCF beside it)", ["info", str(CHR10)]),
            ("convertf relabelled", ["convertf", "-i", str(CHR10), "-o", str(g1k10), "-of", "packedancestrymap",
                                     "--relabel", str(relabel)]),
            ("f2 GBR YRI", ["f2", "-i", str(g1k10), "--pop1", "GBR", "--pop2", "YRI"]),
        ]),
        "1000G 30x chr22 (GRCh38, chr prefix, SVs)": ([HIGHCOV22], [
            ("info", ["info", str(HIGHCOV22)]),
            ("convertf", ["convertf", "-i", str(HIGHCOV22), "-o", str(out / "highcov22"), "-of", "packedancestrymap"]),
            ("samples", ["samples", "-i", str(out / "highcov22"), "--all-chromosomes"]),
        ]),
        "GIAB HG002 v4.2.1 (GRCh38, one sample)": ([HG002], [
            ("info", ["info", str(HG002)]),
            ("samples", ["samples", "-i", str(HG002), "--all-chromosomes"]),
            ("convertf plink", ["convertf", "-i", str(HG002), "-o", str(out / "hg002"), "-of", "plink"]),
        ]),
        # the gVCF's SNPs must be its VCF's: cmp dv_vcf.* dv_gvcf.* (identical)
        "DeepVariant 1.9 HG002 WGS, gVCF and VCF": ([DV_GVCF, DV_VCF], [
            ("info gVCF", ["info", str(DV_GVCF)]),
            ("convertf VCF", ["convertf", "-i", str(DV_VCF), "-o", str(out / "dv_vcf"), "-of", "plink"]),
            ("convertf gVCF", ["convertf", "-i", str(DV_GVCF), "-o", str(out / "dv_gvcf"), "-of", "plink"]),
        ]),
        "ClinVar (sites only)": ([CLINVAR], [
            ("info", ["info", str(CLINVAR)]),
            ("convertf", ["convertf", "-i", str(CLINVAR), "-o", str(out / "clinvar"), "-of", "eigenstrat"]),
        ]),
        "gnomAD chrM (sites only)": ([GNOMAD_MT], [
            ("info", ["info", str(GNOMAD_MT)]),
        ]),
        "dbSNP 138 (sites only, 1.5 GB)": ([DBSNP], [
            ("info", ["info", str(DBSNP)]),
        ]),
        "gnomAD v3.1.2 chrY (sites only, 9 GB)": ([GNOMAD_Y], [
            ("info", ["info", str(GNOMAD_Y)]),
        ]),
    }


def run(popmix: str, args: list[str], timeout: int) -> tuple[int | None, str, float, float]:
    cmd = ["/usr/bin/time", "-v", popmix, "--threads", "4", *args]
    start = time.monotonic()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, "timeout", time.monotonic() - start, 0.0
    seconds = time.monotonic() - start
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", p.stderr)
    return p.returncode, p.stdout + p.stderr, seconds, int(rss.group(1)) / 1024 if rss else 0.0


def classify(code: int | None, text: str) -> tuple[str, str]:
    if code is None:
        return "HANG", "timeout"
    body = text.split("\tCommand being timed")[0]
    if any(s in body for s in PANIC_SIGNS) or code < 0 or code > 2:
        return "PANIC", body.strip().splitlines()[-1][:200] if body.strip() else f"exit {code}"
    if code != 0:
        return "refused", next((x for x in body.splitlines() if "Error" in x), body.strip()[:200])[:200]
    lines = [x for x in body.splitlines() if x.strip()]
    return "ok", " | ".join(lines[:3])[:200]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--popmix", default="popmix")
    ap.add_argument("--timeout", type=int, default=1800)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if PANEL.exists():
        rows = [x.split("\t") for x in PANEL.read_text(encoding="utf-8").splitlines()[1:]]
        (args.out / "g1k_relabel.txt").write_text("".join(f"{r[0]} {r[1]}\n" for r in rows), encoding="utf-8")
    runs: list[Run] = []
    for case, (needs, commands) in cases(args.out).items():
        if not all(p.exists() for p in needs):
            print(f"skip     {case}: not here", flush=True)
            continue
        for name, cmd in commands:
            code, text, seconds, peak = run(args.popmix, cmd, args.timeout)
            verdict, detail = classify(code, text)
            runs.append(Run(case, name, verdict, code, round(seconds, 1), round(peak), detail))
            print(f"{verdict:8} {case:34} {name:20} {seconds:7.1f}s {peak:7.0f} MB  {detail[:100]}", flush=True)
    (args.out / "results.json").write_text(json.dumps([asdict(r) for r in runs], indent=1), encoding="utf-8")
    table = ["| verdict | case | command | seconds | peak MB | detail |", "|---|---|---|---|---|---|"]
    table += [f"| {r.verdict} | {r.case} | {r.command} | {r.seconds} | {r.peak_mb} | {r.detail} |" for r in runs]
    (args.out / "report.md").write_text("# Q1 on real files\n\n" + "\n".join(table) + "\n", encoding="utf-8")
    sys.exit(1 if any(r.verdict in ("PANIC", "HANG") for r in runs) else 0)


if __name__ == "__main__":
    main()
