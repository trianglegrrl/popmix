#!/usr/bin/env python3
"""Full-scale runs (TASKS.md Q6): every popmix command on all of AADR v66.p1
1240K (23,089 samples, 3,898 groups, 1,233,013 SNPs) and on the genome-wide
1000 Genomes 30x calls (GRCh38, 3,202 samples), one at a time, each timed
with its peak memory.

Each step runs `popmix --threads N <command>` under GNU time and `timeout`,
alone, and appends a line to OUT/steps.jsonl: exit status, wall and CPU
time, peak resident memory, and the last lines of its log. A step already
in steps.jsonl is skipped, so an interrupted run resumes. Outputs are left
in OUT/<step>/ to check by hand.

The 1000 Genomes step needs the per-chromosome VCFs
(1kGP_high_coverage_Illumina.chr{1..22}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz)
and 20130606_g1k_3202_samples_ped_population.txt in --g1k; they are
concatenated once with bcftools, untimed.

With --budget (hardening/fullscale_budget.json, what Q6 measured on a GCP
c3-standard-44), the run ends by naming each step that took more than
TIME_SLACK times the time or MEMORY_SLACK times the memory it took then,
or that ended otherwise, and exits 1 if any did: the regression budget
(TASKS.md section E). Compare runs on the same machine type only.

Usage: python hardening/fullscale.py --aadr PREFIX --g1k DIR --out DIR
                                     [--threads 44] [--only a_pca,g_king]
                                     [--budget hardening/fullscale_budget.json]
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

GNU_TIME = os.environ.get("POPMIX_GNU_TIME", "/usr/bin/time")
HOUR = 3600
TIME_SLACK = 1.5
MEMORY_SLACK = 1.25


def over_budget(results: list[dict], budget: dict[str, dict]) -> list[str]:
    """The steps of `results` past their `budget` entry, each said why."""
    out = []
    for r in results:
        b = budget.get(r["step"])
        if b is None:
            continue
        if r["exit"] != b["exit"]:
            out.append(f"{r['step']}: exit {r['exit']}, where the budget's run exited {b['exit']}")
            continue
        if r["wall_s"] > TIME_SLACK * b["wall_s"]:
            out.append(f"{r['step']}: {r['wall_s']} s, over the budget of {TIME_SLACK * b['wall_s']:.1f} s "
                       f"({TIME_SLACK} x {b['wall_s']} s)")
        if r["peak_rss_gb"] > MEMORY_SLACK * b["peak_rss_gb"]:
            out.append(f"{r['step']}: {r['peak_rss_gb']} GB, over the budget of "
                       f"{MEMORY_SLACK * b['peak_rss_gb']:.1f} GB ({MEMORY_SLACK} x {b['peak_rss_gb']} GB)")
    return out


@dataclass
class Step:
    name: str
    args: list[str]
    timeout_s: int = 3 * HOUR


def run_step(step: Step, popmix: str, threads: int, out: Path) -> dict:
    """Run one step under GNU time and timeout; never raise."""
    work = out / step.name
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    log = work / "log.txt"
    cmd = [popmix, "--threads", str(threads), *step.args]
    with tempfile.NamedTemporaryFile("r", suffix=".time", encoding="utf-8") as tf, open(log, "wb") as lf:
        start = time.perf_counter()
        proc = subprocess.run([GNU_TIME, "-f", "%e %U %S %M", "-o", tf.name, "timeout", "--kill-after=60",
                               str(step.timeout_s), *cmd], cwd=work, stdout=lf, stderr=subprocess.STDOUT)
        wall = time.perf_counter() - start
        fields = tf.read().split()
    numbers = fields[-4:] if len(fields) >= 4 else ["nan"] * 4
    tail = log.read_text(encoding="utf-8", errors="replace").splitlines()[-15:]
    return {"step": step.name, "cmd": " ".join(cmd), "exit": proc.returncode, "timed_out": proc.returncode in (124, 137),
            "wall_s": round(wall, 1), "cpu_s": round(float(numbers[1]) + float(numbers[2]), 1)
            if numbers[1] != "nan" else None, "peak_rss_gb": round(int(numbers[3]) / 1024 ** 2, 2)
            if numbers[3] != "nan" else None, "log_tail": tail}


def _ind(prefix: str) -> list[list[str]]:
    return [line.split() for line in Path(f"{prefix}.ind").read_text(encoding="utf-8").splitlines()]


def _first_present(candidates: list[str], groups: set[str], n: int) -> list[str]:
    found = [g for g in candidates if g in groups][:n]
    if len(found) < n:
        raise SystemExit(f"need {n} of {candidates} among the groups, found {found}")
    return found


def aadr_steps(aadr: str, prep: Path) -> list[Step]:
    """Every command on all of AADR. `prep` holds the relabel file and lists."""
    rows = _ind(aadr)
    counts = Counter(r[2] for r in rows)
    groups10 = sorted(g for g, c in counts.items() if c >= 10 and "Ignore" not in g)
    have = set(groups10)
    right = _first_present(["Mbuti", "Han", "Papuan", "Karitiana", "Onge", "Ami", "Mixe", "Dinka", "French"], have, 5)
    outgroup = right[0]
    anno = Path(f"{aadr}".replace(".patch.PUB", ".PUB") + ".anno")
    present = {r[0] for r in (line.split("\t") for line in anno.read_text(encoding="utf-8").splitlines()[1:])
               if len(r) > 10 and r[10].strip() == "0"}
    relabel = prep / "present_day.relabel"
    relabel.write_text("".join(f"{r[0]} {'PresentDay' if r[0] in present else 'Ancient'}\n" for r in rows),
                       encoding="utf-8")
    pops = ",".join(groups10)
    f2 = str(prep.parent / "a_extract_f2_497" / "f2")
    relab = str(prep.parent / "a_convertf_relabel" / "aadr_pd")
    return [
        Step("a_info", ["info", aadr]),
        Step("a_populations", ["populations", aadr]),
        Step("a_samples", ["samples", "-i", aadr, "-o", "samples.tsv"]),
        Step("a_convertf_packed", ["convertf", "-i", aadr, "-o", "aadr", "-of", "packedancestrymap"]),
        Step("a_convertf_plink", ["convertf", "-i", aadr, "-o", "aadr", "-of", "plink"]),
        Step("a_convertf_vcf", ["convertf", "-i", aadr, "-o", "aadr.vcf.gz", "-of", "vcf"], 4 * HOUR),
        Step("a_convertf_relabel", ["convertf", "-i", aadr, "-o", "aadr_pd", "-of", "packedancestrymap",
                                    "--relabel", str(relabel)]),
        Step("a_extract_f2_497", ["extract-f2", "-i", aadr, "-o", "f2", "--populations", pops]),
        Step("a_qpadm", ["qpadm", "--f2-dir", f2, "--target", "ASW", "--left", "YRI,CEU", "--right", ",".join(right)]),
        Step("a_qpdstat", ["qpdstat", "--f2-dir", f2, "--pop1", outgroup, "--pop2", "YRI", "--pop3", "CEU",
                           "--pop4", pops, "-o", "qpdstat.tsv"]),
        Step("a_outgroup_f3", ["outgroup-f3", "--f2-dir", f2, "--outgroup", outgroup, "--populations", pops,
                               "-o", "outgroup_f3.tsv"]),
        Step("a_dstat_matrix", ["dstat-matrix", "--f2-dir", f2, "--f4-mode", "--pop1", outgroup, "--pop2", "YRI",
                                "--populations", pops, "-o", "f4_matrix.tsv"]),
        Step("a_pca", ["pca", "-i", relab, "--pca-pops", "PresentDay", "--project-pops", "Ancient", "--lsqproject",
                       "-o", "pca"], 4 * HOUR),
        Step("a_king", ["kinship", "-i", aadr, "--method", "king", "-o", "king.tsv"], 4 * HOUR),
        Step("a_read", ["kinship", "-i", relab, "--method", "read", "--populations", "Ancient", "-o", "read.tsv"],
             4 * HOUR),
        Step("a_admixture", ["admixture", "-i", relab, "--populations", "PresentDay", "-k", "8", "-o", "adm"],
             4 * HOUR),
        Step("a_dates", ["dates", "-i", aadr, "--admixed", "ASW", "--sources", "YRI,CEU"]),
        Step("a_rolloff", ["rolloff", "-i", aadr, "--admixed", "ASW", "--sources", "YRI,CEU"]),
        Step("a_sfs", ["sfs", "-i", aadr, "--populations", "YRI,CEU", "--projection", "20,20", "-o", "sfs.tsv"]),
        # every group: last, as it may need more memory than the machine has
        Step("a_extract_f2_all", ["extract-f2", "-i", aadr, "-o", "f2"], 4 * HOUR),
    ]


def g1k_steps(g1k: Path, prep: Path) -> list[Step]:
    """Every command that applies on the genome-wide 30x calls."""
    vcf = prep / "g1k30x.vcf.gz"
    if not vcf.exists():
        parts = [str(g1k / f"1kGP_high_coverage_Illumina.chr{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
                 for c in range(1, 23)]
        subprocess.run(["bcftools", "concat", "--naive", "-o", str(vcf), *parts], check=True)
    ped = [line.split() for line in (g1k / "20130606_g1k_3202_samples_ped_population.txt")
           .read_text(encoding="utf-8").splitlines()[1:]]
    relabel = prep / "g1k.relabel"
    relabel.write_text("".join(f"{r[1]} {r[5]}\n" for r in ped), encoding="utf-8")
    pops = ",".join(sorted({r[5] for r in ped}))
    packed = str(prep.parent / "g_convertf" / "g1k")
    return [
        Step("g_populations", ["populations", str(vcf)]),
        Step("g_info", ["info", str(vcf)]),
        Step("g_convertf", ["convertf", "-i", str(vcf), "-o", "g1k", "-of", "packedancestrymap", "--relabel",
                            str(relabel)], 4 * HOUR),
        Step("g_samples", ["samples", "-i", packed, "-o", "samples.tsv"]),
        Step("g_extract_f2", ["extract-f2", "-i", packed, "-o", "f2", "--populations", pops], 4 * HOUR),
        Step("g_pca", ["pca", "-i", packed, "--pca-pops", pops, "-o", "pca"], 4 * HOUR),
        Step("g_king", ["kinship", "-i", packed, "--method", "king", "-o", "king.tsv"], 4 * HOUR),
        Step("g_dates", ["dates", "-i", packed, "--admixed", "ASW", "--sources", "YRI,CEU"]),
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--aadr", required=True, help="AADR v66.p1 1240K prefix")
    parser.add_argument("--g1k", type=Path, help="directory of the 1000 Genomes 30x VCFs")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--only", help="comma-separated step names")
    parser.add_argument("--popmix", default=shutil.which("popmix") or "popmix")
    parser.add_argument("--budget", type=Path, help="fail on steps past this budget (fullscale_budget.json)")
    args = parser.parse_args()
    prep = args.out / "prep"
    prep.mkdir(parents=True, exist_ok=True)
    steps = aadr_steps(args.aadr, prep) + (g1k_steps(args.g1k, prep) if args.g1k else [])
    if args.only:
        wanted = set(args.only.split(","))
        steps = [s for s in steps if s.name in wanted]
    results = args.out / "steps.jsonl"
    done = {json.loads(line)["step"] for line in results.read_text(encoding="utf-8").splitlines()} \
        if results.exists() else set()
    for step in steps:
        if step.name in done:
            continue
        print(f"{time.strftime('%H:%M:%S')} {step.name}", flush=True)
        result = run_step(step, args.popmix, args.threads, args.out)
        print(f"  exit {result['exit']} wall {result['wall_s']} s peak {result['peak_rss_gb']} GB", flush=True)
        with open(results, "a", encoding="utf-8") as f:
            f.write(json.dumps(result) + "\n")
    print("FULLSCALEDONE", flush=True)
    if args.budget:
        budget = json.loads(args.budget.read_text(encoding="utf-8"))["steps"]
        ran = [json.loads(line) for line in results.read_text(encoding="utf-8").splitlines()]
        over = over_budget(ran, budget)
        for line in over:
            print(f"OVER BUDGET {line}", flush=True)
        return 1 if over else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
