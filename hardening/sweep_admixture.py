"""Q3: ADMIXTURE's model, popmix against ADMIXTURE 1.3.0, on random sample sets.

Usage: python hardening/sweep_admixture.py POOL_PREFIX OUT_DIR [--configs 40] [--seed 1] [--jobs 4]

Each configuration draws populations from the pool (hardening/sweep_pool.py),
modern and ancient, a run of chromosomes, K (2 or 3) and a mode:
unsupervised, supervised (K reference populations and one or two more) or
projection (P from an unsupervised run, Q for another population).
ADMIXTURE runs through the golden generator's own steps
(tests/golden/admixture/generate_admixture.py: convertf, PLINK 2,
--seed=1 -C=1e-10). As tests/golden/test_admixture.py compares:

- the likelihood: popmix's log-likelihood at ADMIXTURE's printed Q and P is
  ADMIXTURE's, within 4 SDs of what printing them to 6 decimals changes
- the maximum: popmix's log-likelihood is at least ADMIXTURE's. Where it is
  lower, the two have stopped at different local maxima (explained) if the
  likelihood check above passed and popmix's Q is the maximum at its own P
  (solving Q again at that P, a convex problem, moves no free sample's Q
  by more than 1e-6); the
  log-likelihoods of 4 more random starts are logged with it
- supervised: ADMIXTURE's Q of the admixed samples is the maximum at its
  own P (popmix's projection on that P, to the printed precision)
- projection: Q at the P given (one maximum), to the printed precision

A Q that differs at a fixed P is explained when popmix's has at least
ADMIXTURE's likelihood there; a likelihood beyond the printing error but
within 1e-6 of it, relative, by values printed as a bound that are not at it.
- unsupervised, where the two log-likelihoods are within 1e-3: Q up to the
  order of the clusters, within 5e-3

Writes OUT_DIR/configs.json, OUT_DIR/disagreements.jsonl and
OUT_DIR/summary.json, and prints a line per configuration.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import popmix as pm

for tool in ("convertf", "plink2", "admixture"):
    os.environ.setdefault(tool.upper(), str(Path.home() / "tools" / "bin" / tool))
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tests" / "golden" / "admixture"))
import generate_admixture as gen  # noqa: E402  (the golden generator's steps)

from tests.golden import test_admixture as golden  # noqa: E402  (the golden comparison)

TOL = 1e-10
PRINTED_Q = 2e-6  # the golden tests' tolerance for a Q printed to 6 decimals
SAME_MAXIMUM = 1e-3  # log-likelihoods this close are one maximum
Q_AT_SAME_MAXIMUM = 5e-3
MORE_STARTS = (2, 3, 4, 5)
NEAR_BOUND_RTOL = 1e-6


def _ids(bed: Path) -> list[str]:
    return [line.split()[1] for line in Path(f"{bed}.fam").read_text(encoding="utf-8").splitlines()]


def run_admixture(cfg: dict) -> dict:
    """ADMIXTURE's result as generate_admixture.py records it, or its error."""
    k, chroms = cfg["k"], cfg["chromosomes"]
    fitted: list[str] | None = None  # the SNPs of the fit ADMIXTURE refused, where they are not the default
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        try:
            bed = gen.to_bed(cfg["prefix"], cfg["pops"], work, "data", chroms)
            out = {"ids": _ids(bed), "chromosomes": chroms, "pops": cfg["pops"], "k": k}
            if cfg["mode"] == "unsupervised":
                out.update(gen.run_admixture(bed, k, []))
            elif cfg["mode"] == "supervised":
                pop_of = {line.split()[0]: line.split()[2]
                          for line in Path(cfg["prefix"] + ".ind").read_text(encoding="utf-8").splitlines()}
                (work / "data.pop").write_text(
                    "".join(f"{pop_of[i] if pop_of[i] in cfg['references'] else '-'}\n" for i in out["ids"]),
                    encoding="utf-8")
                out.update(gen.run_admixture(bed, k, ["--supervised"]))
            else:
                new = gen.to_bed(cfg["prefix"], cfg["project"], work, "new", chroms)
                snps = gen.common_snps(work, [bed, new])
                bed = gen.to_bed(cfg["prefix"], cfg["pops"], work, "data2", None, extract=snps)
                new = gen.to_bed(cfg["prefix"], cfg["project"], work, "new2", None, extract=snps)
                fitted = [line.split()[1] for line in Path(f"{bed}.bim").read_text(encoding="utf-8").splitlines()]
                fit = gen.run_admixture(bed, k, [])
                shutil.copy(f"{bed}.{k}.P", f"{new}.{k}.P.in")
                proj = gen.run_admixture(new, k, ["-P"])
                out.update(ids=_ids(new), P_in=fit["P"], loglik=proj["loglik"], Q=proj["Q"],
                           snps=[line.split()[1] for line in Path(f"{new}.bim").read_text(encoding="utf-8").splitlines()])
        except subprocess.CalledProcessError as e:
            return {"error": ((e.stdout or "") + (e.stderr or "")).strip().splitlines()[-1:], "snps": fitted}
    return out


def _popmix(cfg: dict, ref: dict, seed: int = 1) -> pm.AdmixtureResult:
    chroms = golden._chroms(ref)
    if cfg["mode"] == "projection":
        return pm.admixture(cfg["prefix"], cfg["k"], cfg["project"], fixed_p=np.array(ref["P_in"]),
                            chromosomes=chroms, snps=ref["snps"], tolerance=TOL, seed=seed)
    return pm.admixture(cfg["prefix"], cfg["k"], cfg["pops"], supervised=cfg.get("references"), chromosomes=chroms,
                        tolerance=TOL, seed=seed)


def compare(cfg: dict, ref: dict) -> list[dict]:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ours = None if "error" in ref else _popmix(cfg, ref)
            if ours is None:  # ADMIXTURE refused: does popmix, on the same SNPs (for projection, the fit of P)?
                if ref.get("snps"):
                    pm.admixture(cfg["prefix"], cfg["k"], cfg["pops"], snps=ref["snps"], tolerance=TOL)
                else:
                    _popmix({**cfg, "mode": "unsupervised"} if cfg["mode"] == "projection" else cfg,
                            {"chromosomes": cfg["chromosomes"]})
    except Exception as e:
        return [] if "error" in ref else [{"what": "error", "popmix": f"{type(e).__name__}: {e}", "admixture": "ok"}]
    if "error" in ref:
        return [{"what": "error", "popmix": "ok", "admixture": ref["error"]}]
    if ours.Q["id"].tolist() != ref["ids"]:
        return [{"what": "samples", "popmix": len(ours.Q), "admixture": len(ref["ids"])}]
    found = []
    theirs = np.array(ref["Q"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if cfg["mode"] != "projection":
            q, p = theirs / theirs.sum(axis=1, keepdims=True), np.array(ref["P"])
            ll = pm.admixture_loglik(cfg["prefix"], q, p, cfg["pops"], chromosomes=golden._chroms(ref))
            allowed = 4 * golden.printing_sd(cfg["prefix"], ref, q, p) + golden.PRINTED
            if not abs(ll - ref["loglik"]) <= allowed:
                d = {"what": "log-likelihood at ADMIXTURE's Q and P", "popmix": ll, "admixture": ref["loglik"],
                     "allowed": allowed}
                if abs(ll - ref["loglik"]) <= NEAR_BOUND_RTOL * abs(ll):
                    d["explained"] = "within 1e-6 of it: a value printed as a bound need not be at the bound"
                found.append(d)
        if not ours.loglik >= ref["loglik"] - 1e-6:
            d = {"what": "maximum below ADMIXTURE's", "popmix": ours.loglik, "admixture": ref["loglik"]}
            d["other_starts"] = [_popmix(cfg, ref, s).loglik for s in MORE_STARTS]
            # a local maximum: Q solved again at popmix's own P (convex) gains nothing
            again = pm.admixture(cfg["prefix"], cfg["k"], cfg["pops"], fixed_p=np.asarray(ours.P, float),
                                 chromosomes=golden._chroms(ref), tolerance=TOL)
            free = (~ours.Q["pop"].isin(cfg.get("references", []))).to_numpy()  # not the fixed reference samples
            d["q_moved_solving_again"] = float(np.abs(again.q_matrix() - ours.q_matrix())[free].max())
            if cfg["mode"] != "projection" and d["q_moved_solving_again"] <= 1e-6 and not found:
                d["explained"] = "another local maximum of the same likelihood (DEVIATIONS.md, ADMIXTURE: optimizer)"
            found.append(d)
        if cfg["mode"] == "projection":
            diff = float(np.abs(ours.q_matrix() - theirs).max())
            if not diff <= PRINTED_Q:
                found.append(no_worse({"what": "projected Q", "max_difference": diff}, ours.loglik, ref["loglik"]))
        elif cfg["mode"] == "supervised":
            at_p = pm.admixture(cfg["prefix"], cfg["k"], cfg["pops"], fixed_p=np.array(ref["P"]),
                                chromosomes=golden._chroms(ref), tolerance=TOL)
            admixed = (~ours.Q["pop"].isin(cfg["references"])).to_numpy()
            diff = float(np.abs(at_p.q_matrix()[admixed] - theirs[admixed]).max())
            if not diff <= PRINTED_Q:
                found.append(no_worse({"what": "ADMIXTURE's Q at its own P", "max_difference": diff}, at_p.loglik, ll))
        elif abs(ours.loglik - ref["loglik"]) <= SAME_MAXIMUM:
            diff = float(np.abs(golden._match(ours.q_matrix(), theirs) - theirs).max())
            if not diff <= Q_AT_SAME_MAXIMUM:
                found.append({"what": "Q at the same maximum", "max_difference": diff, "popmix": ours.loglik,
                              "admixture": ref["loglik"]})
    return found


def no_worse(d: dict, ours: float, theirs: float) -> dict:
    """A Q that differs from ADMIXTURE's at the same P, a concave problem,
    is explained when popmix's has at least ADMIXTURE's likelihood:
    ADMIXTURE stopped short, or the likelihood is flat there (a sample with
    a handful of genotypes)."""
    d.update(popmix=ours, admixture=theirs)
    if ours >= theirs - 1e-6:
        d["explained"] = "popmix's Q has at least ADMIXTURE's likelihood at this P (flat, or ADMIXTURE stops short)"
    return d


def draw(rng: random.Random, pool: list[str], prefix: str, i: int) -> dict:
    k, mode = rng.choice([2, 3]), rng.choice(["unsupervised", "supervised", "projection"])
    first = rng.randint(15, 21)  # PLINK 2's --chr range, as the generator writes it, needs two chromosomes
    cfg = {"name": f"admixture{i:03d}", "prefix": prefix, "k": k, "mode": mode,
           "chromosomes": f"{first}-{min(22, first + rng.randint(1, 2))}"}
    if mode == "supervised":
        pops = rng.sample(pool, k + rng.randint(1, 2))
        cfg.update(pops=pops, references=pops[:k])
    elif mode == "projection":
        *pops, new = rng.sample(pool, rng.randint(2, 4) + 1)
        cfg.update(pops=pops, project=[new])
    else:
        cfg["pops"] = rng.sample(pool, rng.randint(2, 4))
    return cfg


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("pool")
    p.add_argument("out")
    p.add_argument("--configs", type=int, default=40)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    prefix = str(Path(args.pool).resolve())
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    rng = random.Random(args.seed)
    configs = [draw(rng, pool, prefix, i) for i in range(args.configs)]
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    summary = {"configs": 0, "disagreements": 0, "configs_disagreeing": 0, "explained": 0, "errors_in_both": 0}

    def both(cfg: dict) -> tuple[dict, list[dict]]:
        ref = run_admixture(cfg)
        return ref, compare(cfg, ref)

    with ThreadPoolExecutor(args.jobs) as ex, (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg, (ref, found) in zip(configs, ex.map(both, configs), strict=True):
            bad = [b for b in found if "explained" not in b]
            summary["configs"] += 1
            summary["disagreements"] += len(bad)
            summary["configs_disagreeing"] += bool(bad)
            summary["explained"] += len(found) - len(bad)
            summary["errors_in_both"] += "error" in ref and not bad
            for b in found:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            state = f"error in both ({ref['error']})" if "error" in ref and not bad else \
                f"{len(bad)} disagreements, {len(found) - len(bad)} explained"
            print(f"{cfg['name']}: {cfg['mode']} K={cfg['k']}, {cfg['pops']}"
                  f"{' projecting ' + cfg['project'][0] if cfg['mode'] == 'projection' else ''}, chromosomes "
                  f"{cfg['chromosomes']}: {state}", flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
