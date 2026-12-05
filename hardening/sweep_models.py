"""Q3: qpAdm and qpGraph, popmix against admixtools2, on random models.

Usage: python hardening/sweep_models.py POOL_PREFIX OUT_DIR [--configs 30] [--models 20] [--graphs 4]
                                        [--seed 1] [--workers 6]

Each configuration draws 9 populations from the pool hardening/sweep_pool.py
built (AADR v66.p1, modern and ancient) and extracts their f2 blocks in each
tool (admixtools2's defaults; popmix with pseudohaploid="admixtools2"); then:

- qpAdm: MODELS random models (a target, 1 to 3 sources, 1 more right
  population than sources up to 6), compared with compat="admixtools2-2.0.10"
  (DEVIATIONS.md ADMIXTOOLS2-0001): weights and SEs (rtol 1e-6), and every
  popdrop and rankdrop row: chi-squared (1e-6), p (1e-4), rank, degrees of
  freedom and feasibility exactly. An error in one tool must be one in both.
- qpGraph: GRAPHS random admixture graphs (random_admixturegraph, 4 to 6
  leaves, 0 to 2 admixture events), fitted by admixtools2: popmix's score at
  admixtools2's admixture weights (no optimizer, rtol 1e-10), and popmix's
  own fit, which must score no worse than admixtools2's (rtol 1e-6).

Differences that are not disagreements are counted apart, by reason
(`explain`). Writes OUT_DIR/configs.json, admixtools2's results, OUT_DIR/disagreements.jsonl
and OUT_DIR/summary.json, and prints a line per configuration.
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

HERE = Path(__file__).parent
WEIGHT_RTOL, CHISQ_RTOL, P_RTOL = 1e-6, 1e-6, 1e-4
FIXED_RTOL, FIXED_ATOL, OPT_RTOL = 1e-10, 1e-12, 1e-6
COMPAT = "admixtools2-2.0.10"


def draw(pool: list[str], prefix: str, n: int, n_models: int, n_graphs: int, rng: random.Random) -> list[dict]:
    configs = []
    for i in range(n):
        pops = rng.sample(pool, 9)
        models = []
        for _ in range(n_models):
            k = rng.randint(1, 3)
            chosen = rng.sample(pops, k + 1 + min(rng.randint(k + 1, 6), len(pops) - k - 1))
            models.append({"target": chosen[0], "left": chosen[1:k + 1], "right": chosen[k + 1:]})
        graphs = [{"leaves": rng.sample(pops, rng.randint(4, 6)), "nadmix": rng.randint(0, 2),
                   "seed": rng.randrange(1 << 30)} for _ in range(n_graphs)]
        configs.append({"name": f"config{i:03d}", "prefix": prefix, "pops": pops, "models": models,
                        "graphs": graphs})
    return configs


def num(x) -> float:
    return np.nan if x in (None, "NA") else float(x)


def close(ours: float, theirs, rtol: float, atol: float = 0.0) -> bool:
    t = num(theirs)
    if np.isnan(t) or np.isnan(ours):
        return bool(np.isnan(t) and np.isnan(ours))
    return abs(ours - t) <= rtol * abs(t) + atol


def compare_model(f2, m: dict, theirs: dict) -> list[dict]:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = pm.qpadm(f2, m["left"], m["right"], m["target"], compat=COMPAT)
    except Exception as e:  # compared with admixtools2's error, never swallowed
        return [] if "error" in theirs else [{"what": "qpadm error", "popmix": f"{type(e).__name__}: {e}",
                                              "admixtools2": "ok"}]
    if "error" in theirs:
        return [{"what": "qpadm error", "popmix": "ok", "admixtools2": theirs["error"]}]
    bad = []
    for j, w in enumerate(theirs["weights"]):
        if not close(r.weights[j], w["weight"], WEIGHT_RTOL):
            bad.append({"what": "weight", "source": w["left"], "popmix": r.weights[j], "admixtools2": w["weight"]})
        if not close(r.weight_se[j], w["se"], WEIGHT_RTOL):
            bad.append({"what": "weight se", "source": w["left"], "popmix": r.weight_se[j], "admixtools2": w["se"]})
    ours_pd = {row.pattern: row for row in r.popdrop}
    for row in theirs["popdrop"]:
        o = ours_pd.get(row["pat"])
        if o is None:
            bad.append({"what": "popdrop row missing", "pattern": row["pat"]})
            continue
        for field, rtol in (("chisq", CHISQ_RTOL), ("p", P_RTOL)):
            if not close(getattr(o, field), row[field], rtol):
                bad.append({"what": f"popdrop {field}", "pattern": row["pat"], "popmix": getattr(o, field),
                            "admixtools2": row[field]})
        for field in ("f4rank", "dof", "feasible"):
            if getattr(o, field) != row[field]:
                bad.append({"what": f"popdrop {field}", "pattern": row["pat"], "popmix": getattr(o, field),
                            "admixtools2": row[field]})
    ours_rd = {t.rank: t for t in r.rankdrop}
    for row in theirs["rankdrop"]:
        o = ours_rd.get(row["f4rank"])
        if o is None or o.dof != row["dof"] or not close(o.chisq, row["chisq"], CHISQ_RTOL) \
                or not close(o.p, row["p"], P_RTOL):
            bad.append({"what": "rankdrop", "rank": row["f4rank"],
                        "popmix": None if o is None else [o.dof, o.chisq, o.p],
                        "admixtools2": [row["dof"], row["chisq"], row["p"]]})
    return [{"model": m, **b} for b in bad]


def explain(b: dict, theirs: dict) -> str:
    """Why a disagreement is not one, or "" if it is: a single source's SE,
    0 by construction where admixtools2 has rounding noise (DEVIATIONS.md
    ADMIXTOOLS2-0008); a p-value below 1e-300, 0 in popmix where R's pchisq
    reaches subnormals; or a degenerate model (a weight or SE above 10),
    whose near-singular fit amplifies rounding in both tools."""
    if b["what"] == "weight se" and b["popmix"] == 0.0 and abs(b["admixtools2"]) < 1e-10 \
            and len(b["model"]["left"]) == 1:
        return "one source: SE 0 by construction"
    if b["what"] == "popdrop p" and num(b["admixtools2"]) < 1e-300 and b["popmix"] == 0.0:
        return "p below 1e-300"
    if b["what"] == "rankdrop" and b["popmix"] is not None and num(b["admixtools2"][2]) < 1e-300 \
            and b["popmix"][2] == 0.0 and close(b["popmix"][1], b["admixtools2"][1], CHISQ_RTOL):
        return "p below 1e-300"
    if "error" not in theirs and b["what"] in ("weight", "weight se") and max(
            max(abs(num(w["weight"])), abs(num(w["se"]))) for w in theirs["weights"]) > 10:
        return "degenerate model: a weight or SE above 10"
    return ""


SINGULAR_RTOL = 1e-6


def singular_f3(f2, leaves: list[str]) -> tuple[int, int]:
    """The blocks with every f3 of the graph's leaves (relative to the first)
    defined, and the number of those statistics: with no more blocks than
    statistics their jackknife covariance is singular."""
    o, rest = leaves[0], leaves[1:]
    defined = np.ones(len(f2.block_lengths), bool)
    for i, a in enumerate(rest):
        defined &= np.isfinite(f2.f2_per_block(o, a))
        for b in rest[i + 1:]:
            defined &= np.isfinite(f2.f2_per_block(a, b))
    return int(defined.sum()), len(rest) * (len(rest) + 1) // 2


def compare_graph(f2, g: dict, theirs: dict) -> list[dict]:
    if "error" in theirs:  # no edge list to fit: popmix must refuse the same statistics
        leaves = g["leaves"]
        tree = [("R", leaves[0])] + [(f"n{i}" if i else "R", f"n{i + 1}") for i in range(len(leaves) - 2)] + \
            [(f"n{i}" if i else "R", leaf) for i, leaf in enumerate(leaves[1:-1], 1)] + \
            [(f"n{len(leaves) - 2}", leaves[-1])]
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                pm.qpgraph(f2, tree)
        except Exception:  # an error in both
            return []
        return [{"what": "graph error in admixtools2", "graph": g, "admixtools2": theirs["error"]}]
    edges = [tuple(e) for e in theirs["edges"]]
    weights = [float(w) for w in theirs["weights"]] or None
    bad = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fixed = pm.qpgraph(f2, edges, admix_weights=weights).score
        fitted = pm.qpgraph(f2, edges).score
    if not close(fixed, theirs["score"], FIXED_RTOL, FIXED_ATOL):
        d = {"what": "graph score at admixtools2's weights", "popmix": fixed, "admixtools2": theirs["score"]}
        blocks, stats = singular_f3(f2, g["leaves"])
        if blocks <= stats and close(fixed, theirs["score"], SINGULAR_RTOL):
            d["explained"] = (f"{stats} f3 statistics from {blocks} blocks: their covariance is singular and its "
                              "regularized inverse amplifies rounding")
        bad.append(d)
    if fitted > theirs["score"] * (1 + OPT_RTOL) + FIXED_ATOL:
        bad.append({"what": "graph fit worse than admixtools2's", "popmix": fitted, "admixtools2": theirs["score"]})
    return [{"graph": {"leaves": g["leaves"], "nadmix": g["nadmix"], "edges": edges}, **b} for b in bad]


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("pool")
    p.add_argument("out")
    p.add_argument("--configs", type=int, default=30)
    p.add_argument("--models", type=int, default=20)
    p.add_argument("--graphs", type=int, default=4)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--maxmiss", type=float, default=0.0)  # 1 for low-coverage pools (Q4), as qpAdm's allsnps
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    configs = draw(pool, args.pool, args.configs, args.models, args.graphs, random.Random(args.seed))
    for cfg in configs:
        cfg["maxmiss"] = args.maxmiss
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    workers = [subprocess.Popen(["Rscript", str(HERE / "sweep_models.R"), str(out / "configs.json"), str(out),
                                 str(w), str(args.workers)], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                text=True) for w in range(args.workers)]
    summary: dict = {"configs": 0, "models": 0, "graphs": 0, "disagreements": 0, "explained": {},
                     "model_errors_in_both": 0, "f2_errors_in_both": 0}
    with (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg in configs:
            f2, f2_error = None, None
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    f2 = pm.extract_f2(cfg["prefix"], cfg["pops"], maxmiss=cfg["maxmiss"],
                                       pseudohaploid="admixtools2")
            except Exception as e:  # compared with admixtools2's error, never swallowed
                f2_error = f"{type(e).__name__}: {e}"
            path = out / f"{cfg['name']}.R.json"
            while not path.exists():
                if all(w.poll() is not None for w in workers) and not path.exists():
                    sys.exit(f"admixtools2 wrote no {path}: " + "".join(w.stderr.read() for w in workers)[-2000:])
                time.sleep(2)
            time.sleep(0.5)
            theirs = json.loads(path.read_text(encoding="utf-8"))
            if f2_error or "error" in theirs:  # f2_from_geno stopped: no SNP passes maxmiss
                summary["configs"] += 1
                both = bool(f2_error) and "error" in theirs
                summary["f2_errors_in_both"] += both
                summary["disagreements"] += not both
                if not both:
                    log.write(json.dumps({"config": cfg["name"], "what": "f2 error", "popmix": f2_error or "ok",
                                          "admixtools2": theirs.get("error", "ok")}) + "\n")
                print(f"{cfg['name']}: f2 {'error in both' if both else 'error in one: DISAGREE'}", flush=True)
                continue
            bad = []
            for m, t in zip(cfg["models"], theirs["models"], strict=True):
                found = compare_model(f2, m, t)
                for b in found:
                    b["explained"] = explain(b, t)
                bad += found
                summary["model_errors_in_both"] += "error" in t and not found
            for g, t in zip(cfg["graphs"], theirs["graphs"], strict=True):
                bad += compare_graph(f2, g, t)
            summary["configs"] += 1
            summary["models"] += len(cfg["models"])
            summary["graphs"] += len(cfg["graphs"])
            for b in bad:
                why = b.get("explained", "")
                if why:
                    summary["explained"][why] = summary["explained"].get(why, 0) + 1
                else:
                    summary["disagreements"] += 1
            for b in bad:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            print(f"{cfg['name']}: {len(cfg['models'])} models, {len(cfg['graphs'])} graphs, "
                  f"{sum(f2.block_lengths)} SNPs: {sum(not b.get('explained') for b in bad)} disagreements, "
                  f"{sum(bool(b.get('explained')) for b in bad)} explained", flush=True)
    for w in workers:
        w.wait()
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
