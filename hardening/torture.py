"""Q1: run popmix on damaged and odd genotype files and sort what happens.

Usage: python hardening/torture.py OUT_DIR [--popmix popmix] [--timeout 120]

Starts from real data (the family set in tests/golden/dates, 50 samples on
chromosomes 20-22), converts it to EIGENSTRAT, PLINK and VCF with popmix,
then writes one damaged copy per mutation and runs a few commands on each.
Every run is sorted into one of:

  ok         exit 0, and the output matches the undamaged file's where the
             mutation should not change it
  refused    a clean error: exit 1 and an "Error:" line, no traceback
  WRONG      exit 0 where the mutation must be refused, or output that
             differs where it must not
  PANIC      a Rust panic, a Python traceback, or a signal
  HANG       no exit within the timeout

Writes OUT_DIR/report.md and OUT_DIR/results.json.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable

ROOT = Path(__file__).resolve().parents[1]
FAMILY = ROOT / "tests/golden/dates/family_chr20_22"

# what a mutation must do: be refused, leave the results as they were, or either
MUST_REFUSE, SAME, EITHER = "refuse", "same", "either"


@dataclass
class Mutation:
    name: str
    fmt: str            # the format it damages: eigenstrat, plink, vcf
    expect: str         # MUST_REFUSE, SAME or EITHER
    apply: Callable[[Path], None]  # edits the copy in place, given its prefix or path


@dataclass
class Result:
    mutation: str
    fmt: str
    command: str
    expect: str
    verdict: str
    exit_code: int | None
    detail: str


def lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines(keepends=True)


def edit(path: Path, fn: Callable[[list[str]], list[str]]) -> None:
    path.write_text("".join(fn(lines(path))), encoding="utf-8")


def edit_line(index: int, fn: Callable[[str], str]) -> Callable[[list[str]], list[str]]:
    def go(ls: list[str]) -> list[str]:
        ls = list(ls)
        ls[index] = fn(ls[index])
        return ls
    return go


def vcf_body(fn: Callable[[list[str]], list[str]]) -> Callable[[Path], None]:
    """Edit the data lines of a VCF, keeping its header."""
    def go(path: Path) -> None:
        ls = lines(path)
        head = [x for x in ls if x.startswith("#")]
        body = [x for x in ls if not x.startswith("#")]
        path.write_text("".join(head + fn(body)), encoding="utf-8")
    return go


def vcf_gt(fn: Callable[[str], str], row: int = 0, sample: int = 0) -> Callable[[Path], None]:
    """Replace one genotype field of one record."""
    def change(body: list[str]) -> list[str]:
        body = list(body)
        cols = body[row].rstrip("\n").split("\t")
        cols[9 + sample] = fn(cols[9 + sample])
        body[row] = "\t".join(cols) + "\n"
        return body
    return vcf_body(change)


def vcf_col(col: int, fn: Callable[[str], str], every: bool = False) -> Callable[[Path], None]:
    def change(body: list[str]) -> list[str]:
        out = []
        for i, line in enumerate(body):
            if every or i == 0:
                cols = line.rstrip("\n").split("\t")
                cols[col] = fn(cols[col])
                line = "\t".join(cols) + "\n"
            out.append(line)
        return out
    return vcf_body(change)


def eig(ext: str, fn: Callable[[list[str]], list[str]]) -> Callable[[Path], None]:
    return lambda prefix: edit(prefix.with_suffix(f".{ext}"), fn)


def mutations() -> list[Mutation]:
    m: list[Mutation] = []
    add = m.append
    # EIGENSTRAT: geno is one line per SNP, one character per sample
    add(Mutation("geno_truncated_last_line", "eigenstrat", MUST_REFUSE,
                 eig("geno", lambda ls: ls[:-1] + [ls[-1][:10] + "\n"])))
    add(Mutation("geno_missing_last_line", "eigenstrat", MUST_REFUSE, eig("geno", lambda ls: ls[:-1])))
    add(Mutation("geno_extra_line", "eigenstrat", MUST_REFUSE, eig("geno", lambda ls: ls + [ls[-1]])))
    add(Mutation("geno_bad_char", "eigenstrat", MUST_REFUSE,
                 eig("geno", edit_line(5, lambda s: "3" + s[1:]))))
    add(Mutation("geno_letter", "eigenstrat", MUST_REFUSE,
                 eig("geno", edit_line(5, lambda s: "X" + s[1:]))))
    add(Mutation("geno_crlf", "eigenstrat", SAME,
                 eig("geno", lambda ls: [x.rstrip("\n") + "\r\n" for x in ls])))
    add(Mutation("geno_no_final_newline", "eigenstrat", SAME,
                 eig("geno", lambda ls: ls[:-1] + [ls[-1].rstrip("\n")])))
    add(Mutation("geno_empty", "eigenstrat", MUST_REFUSE, eig("geno", lambda ls: [])))
    add(Mutation("ind_missing_sample", "eigenstrat", MUST_REFUSE, eig("ind", lambda ls: ls[:-1])))
    add(Mutation("ind_extra_sample", "eigenstrat", MUST_REFUSE,
                 eig("ind", lambda ls: ls + ["  EXTRA U French.DG\n"])))
    add(Mutation("ind_duplicate_id", "eigenstrat", EITHER,
                 eig("ind", edit_line(1, lambda s: lines(FAMILY.with_suffix(".ind"))[0]))))
    add(Mutation("ind_label_with_space", "eigenstrat", EITHER,
                 eig("ind", edit_line(0, lambda s: s.rstrip("\n") + " extra\n"))))
    add(Mutation("ind_label_non_ascii", "eigenstrat", EITHER,
                 eig("ind", lambda ls: [x.replace("NA0000", "NAé000") for x in ls])))
    add(Mutation("ind_bom", "eigenstrat", SAME, eig("ind", lambda ls: ["﻿" + ls[0]] + ls[1:])))
    add(Mutation("ind_sex_lowercase", "eigenstrat", SAME,
                 eig("ind", lambda ls: [x.replace(" U ", " u ") for x in ls])))
    add(Mutation("ind_blank_line_at_end", "eigenstrat", SAME, eig("ind", lambda ls: ls + ["\n"])))
    add(Mutation("ind_tabs", "eigenstrat", SAME,
                 eig("ind", lambda ls: ["\t".join(x.split()) + "\n" for x in ls])))
    add(Mutation("snp_missing_line", "eigenstrat", MUST_REFUSE, eig("snp", lambda ls: ls[:-1])))
    add(Mutation("snp_position_zero", "eigenstrat", EITHER,
                 eig("snp", edit_line(3, lambda s: " ".join(s.split()[:3] + ["0"] + s.split()[4:]) + "\n"))))
    add(Mutation("snp_position_negative", "eigenstrat", MUST_REFUSE,
                 eig("snp", edit_line(3, lambda s: " ".join(s.split()[:3] + ["-5"] + s.split()[4:]) + "\n"))))
    add(Mutation("snp_position_text", "eigenstrat", MUST_REFUSE,
                 eig("snp", edit_line(3, lambda s: " ".join(s.split()[:3] + ["abc"] + s.split()[4:]) + "\n"))))
    add(Mutation("snp_duplicate_id", "eigenstrat", EITHER,
                 eig("snp", edit_line(4, lambda s: lines(FAMILY.with_suffix(".snp"))[3].split()[0] + " "
                                      + " ".join(s.split()[1:]) + "\n"))))
    add(Mutation("snp_chr_prefix", "eigenstrat", SAME,
                 eig("snp", lambda ls: [" ".join([x.split()[0], "chr" + x.split()[1]] + x.split()[2:]) + "\n"
                                        for x in ls])))
    add(Mutation("snp_unsorted", "eigenstrat", EITHER, eig("snp", lambda ls: [ls[1], ls[0]] + ls[2:])))
    add(Mutation("snp_bad_allele", "eigenstrat", EITHER,
                 eig("snp", edit_line(3, lambda s: " ".join(s.split()[:4] + ["Z", "Q"]) + "\n"))))
    add(Mutation("snp_same_alleles", "eigenstrat", EITHER,
                 eig("snp", edit_line(3, lambda s: " ".join(s.split()[:4] + ["A", "A"]) + "\n"))))
    add(Mutation("snp_no_alleles", "eigenstrat", SAME,
                 eig("snp", lambda ls: [" ".join(x.split()[:4]) + "\n" for x in ls])))
    add(Mutation("snp_chr_90", "eigenstrat", EITHER,
                 eig("snp", edit_line(3, lambda s: " ".join([s.split()[0], "90"] + s.split()[2:]) + "\n"))))
    # VCF: real dialects and damage
    add(Mutation("vcf_half_call", "vcf", EITHER, vcf_gt(lambda g: "./1")))
    add(Mutation("vcf_missing_call", "vcf", EITHER, vcf_gt(lambda g: "./.")))
    add(Mutation("vcf_triploid", "vcf", MUST_REFUSE, vcf_gt(lambda g: "0/1/1")))
    add(Mutation("vcf_gt_out_of_range", "vcf", MUST_REFUSE, vcf_gt(lambda g: "0/5")))
    add(Mutation("vcf_gt_garbage", "vcf", MUST_REFUSE, vcf_gt(lambda g: "A/B")))
    add(Mutation("vcf_spanning_deletion", "vcf", EITHER, vcf_col(4, lambda a: a + ",*")))
    add(Mutation("vcf_symbolic_alt", "vcf", EITHER, vcf_col(4, lambda a: "<DEL>")))
    add(Mutation("vcf_alt_dot", "vcf", EITHER, vcf_col(4, lambda a: ".")))
    add(Mutation("vcf_indel", "vcf", EITHER, vcf_col(4, lambda a: a + "TT")))
    add(Mutation("vcf_chr_prefix", "vcf", SAME, vcf_col(0, lambda c: "chr" + c, every=True)))
    add(Mutation("vcf_alt_contig", "vcf", EITHER, vcf_col(0, lambda c: "chrUn_gl000220")))
    add(Mutation("vcf_mt_contig", "vcf", EITHER, vcf_col(0, lambda c: "MT")))
    add(Mutation("vcf_format_gt_not_first", "vcf", SAME, vcf_format_gt_second))
    add(Mutation("vcf_no_gt_in_format", "vcf", MUST_REFUSE, vcf_no_gt))
    add(Mutation("vcf_short_row", "vcf", MUST_REFUSE,
                 vcf_body(lambda b: [b[0].rstrip("\n").rsplit("\t", 1)[0] + "\n"] + b[1:])))
    add(Mutation("vcf_no_chrom_header", "vcf", MUST_REFUSE,
                 lambda p: edit(p, lambda ls: [x for x in ls if not x.startswith("#CHROM")])))
    add(Mutation("vcf_header_only", "vcf", EITHER, vcf_body(lambda b: [])))  # samples: 0 SNPs each, honestly
    add(Mutation("vcf_crlf", "vcf", SAME, lambda p: edit(p, lambda ls: [x.rstrip("\n") + "\r\n" for x in ls])))
    add(Mutation("vcf_duplicate_record", "vcf", EITHER, vcf_body(lambda b: [b[0]] + b)))
    add(Mutation("vcf_unsorted", "vcf", EITHER, vcf_body(lambda b: [b[1], b[0]] + b[2:])))
    add(Mutation("vcf_pos_zero", "vcf", EITHER, vcf_col(1, lambda p: "0")))
    add(Mutation("vcf_truncated", "vcf", MUST_REFUSE,
                 lambda p: p.write_bytes(p.read_bytes()[: len(p.read_bytes()) // 2])))
    add(Mutation("vcf_lowercase_alleles", "vcf", SAME,
                 vcf_body(lambda b: [lower_alleles(x) for x in b])))
    # PLINK: bed is binary; bim and fam are text
    add(Mutation("bed_truncated", "plink", MUST_REFUSE,
                 lambda p: p.with_suffix(".bed").write_bytes(p.with_suffix(".bed").read_bytes()[:-7])))
    add(Mutation("bed_bad_magic", "plink", MUST_REFUSE,
                 lambda p: p.with_suffix(".bed").write_bytes(b"\x00\x00\x00"
                                                             + p.with_suffix(".bed").read_bytes()[3:])))
    add(Mutation("fam_missing_sample", "plink", EITHER,  # 49 and 50 samples both take 13 bytes a SNP
                 eig("fam", lambda ls: ls[:-1])))
    add(Mutation("bim_missing_snp", "plink", MUST_REFUSE, eig("bim", lambda ls: ls[:-1])))
    add(Mutation("bim_position_zero", "plink", EITHER,
                 eig("bim", edit_line(3, lambda s: "\t".join(s.split()[:3] + ["0"] + s.split()[4:]) + "\n"))))
    add(Mutation("bim_chr_x_names", "plink", EITHER,
                 eig("bim", edit_line(3, lambda s: "\t".join(["X"] + s.split()[1:]) + "\n"))))
    add(Mutation("fam_spaces", "plink", SAME, eig("fam", lambda ls: [" ".join(x.split()) + "\n" for x in ls])))
    return m


def lower_alleles(line: str) -> str:
    cols = line.split("\t")
    cols[3], cols[4] = cols[3].lower(), cols[4].lower()
    return "\t".join(cols)


def vcf_format_gt_second(path: Path) -> None:
    def change(body: list[str]) -> list[str]:
        out = []
        for line in body:
            cols = line.rstrip("\n").split("\t")
            cols[8] = "DP:" + cols[8]
            cols[9:] = ["7:" + g for g in cols[9:]]
            out.append("\t".join(cols) + "\n")
        return out
    vcf_body(change)(path)


def vcf_no_gt(path: Path) -> None:
    def change(body: list[str]) -> list[str]:
        out = []
        for line in body:
            cols = line.rstrip("\n").split("\t")
            cols[8] = "DP"
            cols[9:] = ["7"] * len(cols[9:])
            out.append("\t".join(cols) + "\n")
        return out
    vcf_body(change)(path)


def run(cmd: list[str], timeout: int) -> tuple[int | None, str, str]:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return None, "", "timeout"


def baselines(work: Path, popmix: str, timeout: int) -> dict[str, Path]:
    """The family data as EIGENSTRAT, PLINK and VCF, written by popmix."""
    base = {}
    for fmt, ext in (("eigenstrat", None), ("plink", None), ("vcf", ".vcf")):
        out = work / f"base_{fmt}" / "family"
        out.parent.mkdir(parents=True, exist_ok=True)
        target = out.with_suffix(ext) if ext else out
        code, _, err = run([popmix, "convertf", "-i", str(FAMILY), "-o", str(target), "-of", fmt], timeout)
        if code != 0:
            sys.exit(f"baseline {fmt} failed: {err[-2000:]}")
        base[fmt] = target
    return base


def copy_case(src: Path, fmt: str, dest_dir: Path) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    if fmt == "vcf":
        dest = dest_dir / src.name
        shutil.copy(src, dest)
        return dest
    exts = (".geno", ".snp", ".ind") if fmt == "eigenstrat" else (".bed", ".bim", ".fam")
    for e in exts:
        shutil.copy(src.with_suffix(e), dest_dir / (src.name + e))
    return dest_dir / src.name


# f2 between two populations each format has: a VCF's samples are each their own
POPS = {"eigenstrat": ("Simulation", "Simulation.1"), "plink": ("Simulation", "Simulation.1"),
        "vcf": ("HGDP00511.DG", "HGDP00512.DG")}


def commands(inp: Path, fmt: str, out: Path) -> dict[str, list[str]]:
    """Commands each damaged file goes through; outputs land under ``out``."""
    flag = ["-if", fmt] if fmt != "vcf" else []
    pop1, pop2 = POPS[fmt]
    return {
        "info": ["info", str(inp), "-p"],
        "samples": ["samples", "-i", str(inp)],
        "convertf": ["convertf", "-i", str(inp), *flag, "-o", str(out / "conv"), "-of", "eigenstrat"],
        "f2": ["f2", "-i", str(inp), "--pop1", pop1, "--pop2", pop2],
    }


PANIC_SIGNS = ("panicked at", "Traceback (most recent call last)", "RUST_BACKTRACE", "Segmentation fault")


def classify(code: int | None, out: str, err: str, expect: str, same_as_base: bool | None) -> tuple[str, str]:
    text = out + err
    if code is None:
        return "HANG", "timeout"
    if any(s in text for s in PANIC_SIGNS) or code < 0 or code > 2:
        return "PANIC", err.strip().splitlines()[-1][:200] if err.strip() else f"exit {code}"
    if code != 0:
        first = next((x for x in err.splitlines() if "Error" in x), err.strip()[:200])
        return "refused", first[:200]
    if expect == MUST_REFUSE:
        return "WRONG", "accepted a file it must refuse"
    if expect == SAME and same_as_base is False:
        return "WRONG", "output differs from the undamaged file's"
    return "ok", ""


def comparable(name: str, out: str, work: Path) -> str:
    """The part of a command's output that must not change with harmless damage."""
    if name == "convertf":
        geno = work / "conv.geno"
        return geno.read_text(encoding="utf-8") if geno.exists() else ""
    # drop lines naming the input path
    return "\n".join(x for x in out.splitlines() if "/" not in x)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--popmix", default="popmix")
    ap.add_argument("--timeout", type=int, default=120)
    args = ap.parse_args()
    work = args.out
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    base = baselines(work, args.popmix, args.timeout)
    expected: dict[tuple[str, str], str] = {}
    for fmt, src in base.items():
        d = work / f"clean_{fmt}"
        inp = copy_case(src, fmt, d)
        for name, cmd in commands(inp, fmt, d).items():
            code, out, err = run([args.popmix, *cmd], args.timeout)
            if code != 0:
                sys.exit(f"clean {fmt} {name} failed: {err[-1500:]}")
            expected[(fmt, name)] = comparable(name, out, d)
    results: list[Result] = []
    for mut in mutations():
        d = work / "cases" / mut.name
        inp = copy_case(base[mut.fmt], mut.fmt, d)
        mut.apply(inp)
        for name, cmd in commands(inp, mut.fmt, d).items():
            code, out, err = run([args.popmix, *cmd], args.timeout)
            same = None
            if code == 0:
                same = comparable(name, out, d) == expected[(mut.fmt, name)]
            # info reads only the sample and SNP lists, not the genotypes, so it
            # is not expected to notice damage elsewhere
            expect = EITHER if name == "info" and mut.expect == MUST_REFUSE else mut.expect
            verdict, detail = classify(code, out, err, expect, same)
            results.append(Result(mut.name, mut.fmt, name, expect, verdict, code, detail))
            print(f"{verdict:8} {mut.fmt:10} {mut.name:28} {name:9} {detail[:90]}", flush=True)
    (work / "results.json").write_text(json.dumps([asdict(r) for r in results], indent=1), encoding="utf-8")
    bad = [r for r in results if r.verdict in ("WRONG", "PANIC", "HANG")]
    rows = ["| verdict | format | mutation | command | expected | detail |", "|---|---|---|---|---|---|"]
    rows += [f"| {r.verdict} | {r.fmt} | {r.mutation} | {r.command} | {r.expect} | {r.detail} |"
             for r in sorted(results, key=lambda r: (r.verdict not in ("PANIC", "HANG", "WRONG"), r.mutation))]
    counts = {v: sum(r.verdict == v for r in results) for v in ("ok", "refused", "WRONG", "PANIC", "HANG")}
    (work / "report.md").write_text("# Q1 torture run\n\n" + json.dumps(counts) + "\n\n" + "\n".join(rows) + "\n",
                                    encoding="utf-8")
    print(counts)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
