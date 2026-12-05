"""Q3: f-statistics, popmix against admixtools2, on random configurations.

Usage: python hardening/sweep_fstats.py POOL_PREFIX OUT_DIR [--cases 200] [--seed 1] [--workers 6]

Draws cases from the pool hardening/sweep_pool.py built (AADR v66.p1,
modern and ancient): 4 to 7 populations and a random choice of every
extraction filter (block size, maxmiss, minmaf, maxmaf, transitions,
transversions, auto_only, poly_only). admixtools2 runs each
(hardening/sweep_fstats.R, WORKERS R processes at once); popmix runs the same
with pseudohaploid="admixtools2" (DEVIATIONS.md ADMIXTOOLS2-0007). Then
compares, at the CLAUDE.md tolerances (estimates rtol 1e-10 atol 1e-15,
standard errors rtol 1e-6): the block lengths exactly, every f2 block,
f2, f3 and f4 of every combination, and FST of every pair (popmix with
compat="admixtools2-2.0.10": admixtools2's fst() of several populations
leaves out, for every pair, blocks undefined for any pair; DEVIATIONS.md
ADMIXTOOLS2-0010). An error in one tool must be an error in the other.

Writes OUT_DIR/cases.json, each tool's results, OUT_DIR/disagreements.jsonl
(one line per statistic that disagrees) and OUT_DIR/summary.json, and
prints a line per case.
"""

from __future__ import annotations

import argparse
import json
import random
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np

import popmix as pm

EST_RTOL, EST_ATOL, SE_RTOL = 1e-10, 1e-15, 1e-6
HERE = Path(__file__).parent


def draw_cases(pool: list[str], prefix: str, n: int, rng: random.Random) -> list[dict]:
    cases = []
    for i in range(n):
        kind = rng.choice(["both", "both", "both", "transversions", "transitions"])
        cases.append({
            "name": f"case{i:04d}",
            "prefix": prefix,
            "pops": rng.sample(pool, rng.randint(4, 7)),
            "blgsize": rng.choice([0.05, 0.05, 0.02, 0.1]),
            "maxmiss": rng.choice([0.0, 0.0, 0.1, 0.5, 1.0]),
            "minmaf": rng.choice([0.0, 0.0, 0.01, 0.05]),
            "maxmaf": rng.choice([0.5, 0.5, 0.45]),
            "transitions": kind != "transversions",
            "transversions": kind != "transitions",
            "auto_only": rng.random() < 0.8,
            "poly_only": rng.random() < 0.7,
        })
    return cases


def popmix_case(case: dict) -> dict:
    started = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f2 = pm.extract_f2(case["prefix"], case["pops"], block_size=case["blgsize"], maxmiss=case["maxmiss"],
                               minmaf=case["minmaf"], maxmaf=case["maxmaf"], transitions=case["transitions"],
                               transversions=case["transversions"], auto_only=case["auto_only"],
                               poly_only=case["poly_only"], pseudohaploid="admixtools2")
    except Exception as e:  # compared with admixtools2's error, never swallowed
        return {"error": f"{type(e).__name__}: {e}", "seconds": time.time() - started}
    return {"f2": f2, "seconds": time.time() - started}


NO_INFORMATIVE = "There are no informative SNPs!"


def uninformative(f2, pops: list[str]) -> bool:
    """Whether popmix's f2 blocks hold at most one SNP, or no SNP
    polymorphic in the populations (every pair's f2 0 or undefined in every
    block): admixtools2 stops with NO_INFORMATIVE below 2 polymorphic SNPs."""
    if sum(f2.block_lengths) <= 1:
        return True
    return all(np.all(np.nan_to_num(f2.f2_per_block(a, b)) == 0) for i, a in enumerate(pops) for b in pops[i + 1:])


def close(ours: float, theirs: float | None, rtol: float, atol: float = 0.0) -> bool:
    if theirs is None:  # admixtools2 writes NA (JSON null) for NaN
        return bool(np.isnan(ours))
    return bool(np.isclose(ours, theirs, rtol=rtol, atol=atol, equal_nan=True))


def compare(case: dict, ours: dict, theirs: dict) -> tuple[int, list[dict]]:
    """How many statistics were compared, and those that disagree."""
    bad: list[dict] = []
    if "error" in theirs or "error" in ours:
        if "error" in theirs and "error" in ours:
            return 1, []
        d = {"what": "error", "popmix": ours.get("error", "ok"), "admixtools2": theirs.get("error", "ok")}
        if theirs.get("error") == NO_INFORMATIVE and uninformative(ours["f2"], case["pops"]):
            d["explained"] = "admixtools2 refuses fewer than 2 polymorphic SNPs (DEVIATIONS.md, admixtools2)"
        return 1, [d]
    f2 = ours["f2"]
    n = 1
    # a single block: jsonlite writes its length, and each pair's one f2, without the list
    theirs["block_lengths"] = np.atleast_1d(theirs["block_lengths"]).tolist()
    theirs["f2_blocks"] = {pair: np.atleast_1d(blocks).tolist() for pair, blocks in theirs["f2_blocks"].items()}
    if list(f2.block_lengths) != list(theirs["block_lengths"]):
        return 1, [{"what": "block_lengths", "popmix": sum(f2.block_lengths), "admixtools2":
                    sum(theirs["block_lengths"]), "blocks": [len(f2.block_lengths), len(theirs["block_lengths"])]}]
    for pair, blocks in theirs["f2_blocks"].items():
        a, b = pair.split("|")
        mine = f2.f2_per_block(a, b)
        theirs_b = np.array([np.nan if x is None else x for x in blocks], dtype=float)
        n += 1
        if not np.allclose(mine, theirs_b, rtol=EST_RTOL, atol=EST_ATOL, equal_nan=True):
            worst = int(np.nanargmax(np.abs(mine - theirs_b)))
            bad.append({"what": "f2 block", "pops": [a, b], "block": worst, "popmix": float(mine[worst]),
                        "admixtools2": float(theirs_b[worst])})
    # admixtools2 fst() given every population drops, for every pair, the
    # blocks undefined for any pair (DEVIATIONS.md ADMIXTOOLS2-0010)
    def joint_fst(a: str, b: str) -> dict:
        return f2.fst(a, b, compat="admixtools2-2.0.10")

    tables = [("f2", 2, f2.f2), ("f3", 3, f2.f3), ("f4", 4, f2.f4), ("fst", 2, joint_fst)]
    if isinstance(theirs["fst"], dict):  # fst() stopped: no block has every pair's FST. popmix's is NaN there
        tables.pop()
        for row in theirs["f2"]:
            got = joint_fst(row["pop1"], row["pop2"])
            n += 1
            if got is not None and not np.isnan(got["est"]):  # None: no FST for the pair
                bad.append({"what": "fst where admixtools2 stops", "pops": [row["pop1"], row["pop2"]],
                            "popmix": got["est"], "admixtools2": theirs["fst"]["error"]})
    for name, k, stat in tables:
        for row in theirs[name]:
            pops = [row[f"pop{j + 1}"] for j in range(k)]
            got = stat(*pops)
            n += 1
            for field, rtol, atol in (("est", EST_RTOL, EST_ATOL), ("se", SE_RTOL, 0.0)):
                if not close(got[field], row.get(field), rtol, atol):
                    d = {"what": f"{name} {field}", "pops": pops, "popmix": got[field], "admixtools2": row.get(field)}
                    if field == "se" and max(abs(got["est"]), abs(got["se"]), abs(row.get("est") or 0.0),
                                             abs(row.get("se") or 0.0)) < EST_ATOL:
                        d["explained"] = "an f-statistic of 0 whose SE is rounding noise under 1e-15 in both"
                    bad.append(d)
    return n, bad


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("pool")
    p.add_argument("out")
    p.add_argument("--cases", type=int, default=200)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--workers", type=int, default=6)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    cases = draw_cases(pool, args.pool, args.cases, random.Random(args.seed))
    (out / "cases.json").write_text(json.dumps(cases, indent=1), encoding="utf-8")

    workers = [subprocess.Popen(["Rscript", str(HERE / "sweep_fstats.R"), str(out / "cases.json"), str(out),
                                 str(w), str(args.workers)], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                text=True) for w in range(args.workers)]
    summary = {"cases": 0, "statistics": 0, "disagreements": 0, "explained": 0, "cases_disagreeing": 0,
               "both_errors": 0}
    with (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for case in cases:
            ours = popmix_case(case)
            theirs_path = out / f"{case['name']}.R.json"
            while not theirs_path.exists():
                if all(w.poll() is not None for w in workers) and not theirs_path.exists():
                    sys.exit(f"admixtools2 wrote no {theirs_path}: " + "".join(w.stderr.read() for w in workers)[-2000:])
                time.sleep(2)
            time.sleep(0.5)  # let the writer finish
            theirs = json.loads(theirs_path.read_text(encoding="utf-8"))
            n, found = compare(case, ours, theirs)
            bad = [b for b in found if "explained" not in b]
            summary["cases"] += 1
            summary["statistics"] += n
            summary["disagreements"] += len(bad)
            summary["explained"] += len(found) - len(bad)
            summary["cases_disagreeing"] += bool(bad)
            summary["both_errors"] += "error" in ours and "error" in theirs
            for b in found:
                log.write(json.dumps({"case": case["name"], **b}) + "\n")
            log.flush()
            state = "error in both" if "error" in ours and "error" in theirs else (f"{len(bad)} DISAGREE" if bad else
                                                                                 "agree")
            print(f"{case['name']} {len(case['pops'])} pops, {n} statistics: {state} "
                  f"(popmix {ours['seconds']:.1f}s, admixtools2 {theirs.get('seconds', 0):.0f}s)", flush=True)
    for w in workers:
        w.wait()
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
