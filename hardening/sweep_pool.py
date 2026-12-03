"""Q3: the population pool the differential sweeps draw from.

Usage: python hardening/sweep_pool.py AADR_PREFIX OUT_PREFIX [--modern 30] [--ancient 30] [--seed 1]

Relabels AADR v66.p1 as the goldens do (`<label>.<data type>`, French ->
French.DG; tests/golden/aadr/build_aadr_v66p1.py), draws populations of at
least 3 samples at random, modern (.DG, .SG) and ancient (.AG,
pseudo-haploid), and has AdmixTools 8 convertf (not popmix, so that both
tools read a file popmix did not write) write them as PACKEDANCESTRYMAP to
OUT_PREFIX, with OUT_PREFIX.pool listing the populations.
"""

from __future__ import annotations

import argparse
import collections
import random
import subprocess
from pathlib import Path

CONVERTF = Path.home() / "tools" / "bin" / "convertf"


def relabel(line: str) -> str:
    sample, sex, label = line.split()
    suffix = sample.rsplit(".", 1)[1] if "." in sample else ""
    return f"{sample} {sex} {label}.{suffix}" if suffix else f"{sample} {sex} {label}"


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("aadr")
    p.add_argument("out")
    p.add_argument("--modern", type=int, default=30)
    p.add_argument("--ancient", type=int, default=30)
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    ind = [relabel(line) for line in Path(f"{args.aadr}.ind").read_text(encoding="utf-8").splitlines()]
    relabelled = out.with_suffix(".relabelled.ind")
    relabelled.write_text("\n".join(ind) + "\n", encoding="utf-8")
    sizes = collections.Counter(line.split()[2] for line in ind)
    eligible = sorted(pop for pop, n in sizes.items() if n >= 3 and not pop.startswith("Ignore"))
    rng = random.Random(args.seed)
    modern = [pop for pop in eligible if pop.endswith((".DG", ".SG"))]
    ancient = [pop for pop in eligible if pop.endswith(".AG")]
    pool = sorted(rng.sample(modern, args.modern) + rng.sample(ancient, args.ancient))
    Path(f"{out}.pool").write_text("\n".join(pool) + "\n", encoding="utf-8")

    par = out.with_suffix(".par")
    par.write_text(f"genotypename: {args.aadr}.geno\nsnpname: {args.aadr}.snp\nindivname: {relabelled}\n"
                   f"outputformat: PACKEDANCESTRYMAP\ngenooutfilename: {out}.geno\nsnpoutfilename: {out}.snp\n"
                   f"indoutfilename: {out}.ind\npoplistname: {out}.pool\n", encoding="utf-8")
    subprocess.run([str(CONVERTF), "-p", str(par)], check=True, stdout=subprocess.DEVNULL)
    n = len(Path(f"{out}.ind").read_text(encoding="utf-8").splitlines())
    print(f"{out}: {len(pool)} populations ({len(modern)} modern and {len(ancient)} ancient eligible), {n} samples")


if __name__ == "__main__":
    main()
