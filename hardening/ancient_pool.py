"""Q4: a pool of real low-coverage ancient samples for the differential sweeps.

Usage: python hardening/ancient_pool.py AADR_PREFIX ANNO OUT_PREFIX [--merge PREFIX] [--seed 1]

From AADR v66.p1's annotation, takes pseudo-haploid samples (.AG, .SG) with
5,000 to 50,000 SNPs hit on the 1240K autosomal targets, outside the
"Ignore" groups, and draws:

- 12 of them, each a population of its own (`<sample>.alone`): a single
  pseudo-haploid sample has no heterozygosity of its own
- 8 groups with 2 to 4 such samples (`<group>.low`), those samples only
- 10 well-covered populations: 6 modern (.DG) and 4 ancient groups whose
  samples all have over 500,000 SNPs

AdmixTools convertf writes them as PACKEDANCESTRYMAP to OUT_PREFIX (not
popmix, so both tools read a file popmix did not write), with
OUT_PREFIX.pool listing the populations, as hardening/sweep_pool.py does,
so every Q3 sweep runs on it unchanged.

With --merge, popmix merges another dataset (the sample called from reads
by hardening/chachapoya.sh, far sparser still) into the pool, writes
OUT_PREFIX.merged and checks the merge: the pool's samples keep every
genotype, and the merged samples every call. Its populations join the pool
list (OUT_PREFIX.merged.pool).
"""

from __future__ import annotations

import argparse
import collections
import csv
import random
import subprocess
from pathlib import Path

import popmix as pm

CONVERTF = Path.home() / "tools" / "bin" / "convertf"
MODERN = ["Mbuti.DG", "Yoruba.DG", "French.DG", "Han.DG", "Karitiana.DG", "Papuan.DG"]
ID, GROUP, HITS = 0, 14, 26  # annotation columns: Genetic ID, Group ID, SNPs hit on the 1240K autosomal targets


def suffix(sample: str) -> str:
    return sample.rsplit(".", 1)[1] if "." in sample else ""


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("aadr")
    p.add_argument("anno")
    p.add_argument("out")
    p.add_argument("--merge")
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)

    ind = [line.split() for line in Path(f"{args.aadr}.ind").read_text(encoding="utf-8").splitlines()]
    present = {sample for sample, _, _ in ind}
    with open(args.anno, encoding="utf-8", errors="replace", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))[1:]
    hits = {r[ID]: int(r[HITS]) for r in rows if r[HITS].isdigit() and r[ID] in present}
    group = {r[ID]: r[GROUP] for r in rows}
    low = sorted(s for s, n in hits.items() if 5000 <= n <= 50000 and suffix(s) in ("AG", "SG")
                 and not group[s].startswith("Ignore"))

    label: dict[str, str] = {}
    by_group = collections.defaultdict(list)
    for s in low:
        by_group[group[s]].append(s)
    groups = rng.sample(sorted(g for g, members in by_group.items() if len(members) >= 2), 8)
    for g in groups:
        for s in rng.sample(by_group[g], min(len(by_group[g]), rng.randint(2, 4))):
            label[s] = f"{g}.low"
    for s in rng.sample([s for s in low if group[s] not in groups], 12):
        label[s] = f"{s}.alone"
    covered = collections.defaultdict(list)
    for sample, _, lab in ind:
        covered[lab].append(hits.get(sample, 0))
    deep = sorted(g for g, ns in covered.items() if len(ns) >= 5 and min(ns) > 500_000 and not g.startswith("Ignore"))
    ancient = rng.sample([g for g in deep if all(suffix(s) == "AG" for s, _, lab in ind if lab == g)], 4)
    for sample, _, lab in ind:
        if lab in ancient or f"{lab}.{suffix(sample)}" in MODERN:
            label[sample] = f"{lab}.{suffix(sample)}"

    relabelled = out.with_suffix(".relabelled.ind")
    relabelled.write_text("".join(f"{s} {sex} {label.get(s, 'Unused')}\n" for s, sex, _ in ind), encoding="utf-8")
    pool = sorted(set(label.values()))
    Path(f"{out}.pool").write_text("\n".join(pool) + "\n", encoding="utf-8")
    par = out.with_suffix(".par")
    par.write_text(f"genotypename: {args.aadr}.geno\nsnpname: {args.aadr}.snp\nindivname: {relabelled}\n"
                   f"outputformat: PACKEDANCESTRYMAP\ngenooutfilename: {out}.geno\nsnpoutfilename: {out}.snp\n"
                   f"indoutfilename: {out}.ind\npoplistname: {out}.pool\n", encoding="utf-8")
    subprocess.run([str(CONVERTF), "-p", str(par)], check=True, stdout=subprocess.DEVNULL)
    n = len(Path(f"{out}.ind").read_text(encoding="utf-8").splitlines())
    print(f"{out}: {len(pool)} populations, {n} samples, from {len(low)} low-coverage samples")
    for name in pool:
        ns = sorted(hits.get(s, 0) for s, lab in label.items() if lab == name)
        print(f"  {name}: {len(ns)} samples, {ns[0]} to {ns[-1]} SNPs")

    if args.merge:
        merged = f"{out}.merged"
        stats = pm.merge(str(out), args.merge, merged, "packedancestrymap")
        print(f"{merged}: {stats}")
        before, added, after = pm.read_genotypes(str(out)), pm.read_genotypes(args.merge), pm.read_genotypes(merged)
        col = {s.id: k for k, s in enumerate(after.samples)}
        row = {(snp.chromosome, snp.position_bp): k for k, snp in enumerate(after.snps)}
        for name, source in (("pool", before), ("merged-in", added)):
            where = [(snp.chromosome, snp.position_bp) for snp in source.snps]  # .snps builds the list: once
            keep = [k for k, at in enumerate(where) if at in row]
            rows_after = [row[where[k]] for k in keep]
            theirs = source.to_numpy()[keep]
            ours = after.to_numpy()[rows_after][:, [col[s.id] for s in source.samples]]
            changed = int((ours != theirs).sum())
            print(f"  {name}: {len(source.samples)} samples, {len(keep)} of {len(where)} SNPs kept, "
                  f"{int((theirs <= 2).sum())} calls, {changed} genotypes changed")
            if changed:  # both datasets name the same alleles, so nothing is recoded
                raise SystemExit(f"merge changed the genotypes of the {name} samples")
        extra = sorted({s.population for s in added.samples})
        Path(f"{merged}.pool").write_text("\n".join(sorted(pool + extra)) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
