"""Q2, invariance: what must not change a result, on real data.

Usage: python hardening/invariance.py PREFIX OUT_DIR [--pops A,B,...] [--seed 1]

From PREFIX (AADR v66.p1 1240K, say) takes the populations given into an
EIGENSTRAT text set, then checks that the f2 blocks of those populations
(every block's f2 and FST of every pair, and the jackknife estimates and
standard errors) are the same:

- at 1, 4 and 16 threads;
- with the samples shuffled, and with the chromosomes in another order;
- after a round trip through every convertf format (a VCF holds no genetic
  positions, so through VCF the genotypes are compared, not the blocks);

and that f4(A,B;C,D) = -f4(B,A;C,D) = -f4(A,B;D,C) = f4(C,D;A,B), f3 is
symmetric in its last two, and a sample listed twice is refused or warned
about, never counted twice in silence. Writes OUT_DIR/invariance.json and
prints one line per check: same (bit for bit), close (within 1e-10
relative, the same values summed in another order), DIFFERS or ERROR.

Each f2 extraction runs in its own process (the thread count is set once
per process) and saves its arrays to an .npz.
"""

from __future__ import annotations

import argparse
import itertools
import json
import random
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np

import popmix as pm

POPS = ["Han", "Papuan", "Sardinian", "French", "Yoruba", "Karitiana", "Mbuti", "Dai"]
# results that hold the same blocks summed in another order agree to about
# 1e-12 relative, not bit for bit: the CLAUDE.md tolerance for f-statistics
RTOL = 1e-10


# ---------------------------------------------------------------- workers


def worker(prefix: str, out: str, threads: int, pops: list[str]) -> None:
    """Extract f2 blocks at `threads` threads and save every array."""
    pm.init_threads(threads)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        f2 = pm.extract_f2(prefix, pops)
    arrays: dict[str, np.ndarray] = {"block_lengths": np.array(f2.block_lengths)}
    for a, b in itertools.combinations(sorted(pops), 2):
        arrays[f"f2_blocks {a} {b}"] = f2.f2_per_block(a, b)
        arrays[f"fst_blocks {a} {b}"] = f2.fst_per_block(a, b)
        stat = f2.f2(a, b)
        arrays[f"f2 {a} {b}"] = np.array([stat["est"], stat["se"]])
    np.savez(out, **arrays)
    Path(out + ".warnings").write_text("\n".join(str(w.message) for w in seen), encoding="utf-8")


def extract(prefix: Path, out: Path, pops: list[str], threads: int = 4) -> dict[str, np.ndarray] | str:
    npz = str(out) + ".npz"
    run = subprocess.run([sys.executable, __file__, "--worker", str(prefix), str(out), "--threads", str(threads),
                          "--pops", ",".join(pops)], capture_output=True, text=True)
    if run.returncode != 0:
        return (run.stderr.strip().splitlines() or ["no output"])[-1]
    return dict(np.load(npz))


# ---------------------------------------------------------------- comparing


def compare(base: dict[str, np.ndarray], other: dict[str, np.ndarray] | str,
            blocks_in_any_order: bool = False) -> tuple[str, str]:
    """same, close or DIFFERS, with the worst difference. With
    `blocks_in_any_order`, each per-block array is compared as a set."""
    if isinstance(other, str):
        return "ERROR", other
    worst, where = 0.0, ""
    for k in base:
        a, b = base[k], other.get(k)
        if blocks_in_any_order and not k.startswith("f2 ") and b is not None:
            a, b = np.sort(a), np.sort(b)
        if b is None or a.shape != b.shape:
            return "DIFFERS", f"{k}: shape {a.shape} vs {None if b is None else b.shape}"
        if np.array_equal(a, b, equal_nan=True):
            continue
        rel = float(np.nanmax(np.abs(a - b) / np.maximum(np.abs(a), 1e-300)))
        if rel > worst:
            worst, where = rel, k
    if worst == 0.0:
        return "same", ""
    return ("close" if worst <= RTOL else "DIFFERS"), f"max relative difference {worst:.3g} at {where}"


# ---------------------------------------------------------------- transforms of an EIGENSTRAT text set


def read_set(prefix: Path) -> tuple[list[str], list[str], list[str]]:
    lines = [Path(f"{prefix}.{e}").read_text(encoding="utf-8").splitlines() for e in ("geno", "snp", "ind")]
    return lines[0], lines[1], lines[2]


def write_set(prefix: Path, geno: list[str], snp: list[str], ind: list[str]) -> Path:
    for ext, lines in (("geno", geno), ("snp", snp), ("ind", ind)):
        Path(f"{prefix}.{ext}").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return prefix


def shuffle_samples(base: Path, out: Path, rng: random.Random) -> Path:
    geno, snp, ind = read_set(base)
    order = list(range(len(ind)))
    rng.shuffle(order)
    return write_set(out, ["".join(row[i] for i in order) for row in geno], snp, [ind[i] for i in order])


def reverse_chromosomes(base: Path, out: Path) -> Path:
    geno, snp, ind = read_set(base)
    groups: dict[str, list[int]] = {}
    for i, line in enumerate(snp):
        groups.setdefault(line.split()[1], []).append(i)
    order = [i for chrom in reversed(list(groups)) for i in groups[chrom]]
    return write_set(out, [geno[i] for i in order], [snp[i] for i in order], ind)


def duplicate_a_sample(base: Path, out: Path, pop: str) -> Path:
    geno, snp, ind = read_set(base)
    k = next(i for i, line in enumerate(ind) if line.split()[2] == pop)
    return write_set(out, [row + row[k] for row in geno], snp, [*ind, ind[k]])


# ---------------------------------------------------------------- main


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("prefix")
    p.add_argument("out")
    p.add_argument("--pops", default=",".join(POPS))
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--worker", action="store_true")
    p.add_argument("--threads", type=int, default=4)
    args = p.parse_args()
    pops = args.pops.split(",")
    if args.worker:
        worker(args.prefix, args.out, args.threads, pops)
        return

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    results: list[dict[str, str]] = []

    def record(check: str, status: str, detail: str = "") -> None:
        results.append({"check": check, "status": status, "detail": detail})
        print(f"{status:8} {check}{': ' + detail if detail else ''}", flush=True)

    base = out / "base"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pm.convertf(args.prefix, str(base), output_format="eigenstrat", populations=pops)
    reference = extract(base, out / "f2_base", pops)
    if isinstance(reference, str):
        record("baseline", "ERROR", reference)
        sys.exit(1)
    record("baseline", "same", f"{len(reference['block_lengths'])} blocks, "
           f"{int(reference['block_lengths'].sum())} SNPs")

    # threads
    for threads in (1, 16):
        record(f"{threads} threads", *compare(reference, extract(base, out / f"f2_t{threads}", pops, threads)))

    # order of samples and of chromosomes
    shuffled = shuffle_samples(base, out / "shuffled", rng)
    record("samples shuffled", *compare(reference, extract(shuffled, out / "f2_shuffled", pops)))
    reordered = reverse_chromosomes(base, out / "reordered")
    # the same blocks in another order: each block's values the same, the
    # estimates and errors summed in another order
    record("chromosomes in reverse order", *compare(reference, extract(reordered, out / "f2_reordered", pops),
                                                    blocks_in_any_order=True))

    # round trips through every format, each read back as the next one's input
    genotypes = pm.read_genotypes(str(base)).to_numpy()
    previous = base
    for fmt in ("packedancestrymap", "tgeno", "plink", "ped", "ancestrymap", "eigenstrat"):
        step = out / f"trip_{fmt}"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            pm.convertf(str(previous), str(step), output_format=fmt)
        record(f"round trip to {fmt}", *compare(reference, extract(step, out / f"f2_trip_{fmt}", pops)))
        previous = step
    vcf = out / "trip_vcf"
    pm.convertf(str(base), str(vcf), output_format="vcf")
    back = pm.read_vcf(str(vcf) + ".vcf").to_numpy()
    record("round trip through VCF (genotypes)",
           "same" if np.array_equal(back, genotypes) else "DIFFERS",
           "" if np.array_equal(back, genotypes) else f"{int((back != genotypes).sum())} genotypes differ")

    # identities of the f-statistics
    f2 = pm.extract_f2(str(base), pops)
    worst = 0.0
    for a, b, c, d in itertools.permutations(pops, 4):
        x = f2.f4(a, b, c, d)
        for sign, y in ((-1, f2.f4(b, a, c, d)), (-1, f2.f4(a, b, d, c)), (1, f2.f4(c, d, a, b))):
            worst = max(worst, abs(x["est"] - sign * y["est"]) / abs(x["est"]), abs(x["se"] - y["se"]) / x["se"])
    record("f4 symmetries (1680 quartets)", "same" if worst == 0 else ("close" if worst <= RTOL else "DIFFERS"),
           "" if worst == 0 else f"max relative difference {worst:.3g}")
    worst = 0.0
    for a, b, c in itertools.permutations(pops, 3):
        x, y = f2.f3(a, b, c), f2.f3(a, c, b)
        worst = max(worst, abs(x["est"] - y["est"]) / abs(x["est"]), abs(x["se"] - y["se"]) / x["se"])
    record("f3 symmetric in its last two", "same" if worst == 0 else ("close" if worst <= RTOL else "DIFFERS"),
           "" if worst == 0 else f"max relative difference {worst:.3g}")

    # a sample listed twice
    twice = duplicate_a_sample(base, out / "twice", pops[0])
    run = extract(twice, out / "f2_twice", pops)
    said = Path(str(out / "f2_twice") + ".warnings")
    warned = said.exists() and "duplicate" in said.read_text(encoding="utf-8").lower()
    if isinstance(run, str):
        record("a sample listed twice", "same" if "listed twice" in run else "ERROR", f"refused: {run}")
    elif warned:
        record("a sample listed twice", "same", "warned: " + said.read_text(encoding="utf-8").splitlines()[0])
    else:
        record("a sample listed twice", "DIFFERS", "accepted in silence; " + compare(reference, run)[1])

    (out / "invariance.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
    bad = [r for r in results if r["status"] in ("DIFFERS", "ERROR")]
    print(f"\n{len(results)} checks, {len(bad)} failed")


if __name__ == "__main__":
    main()
