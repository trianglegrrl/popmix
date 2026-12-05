"""Q3: DATES, popmix against DATES v753, on random admixture configurations.

Usage: python hardening/sweep_dates.py POOL_PREFIX OUT_DIR [--configs 24] [--seed 1] [--jobs 4]

Each configuration draws a target and two sources from the pool
(hardening/sweep_pool.py) and DATES's maxdis (0.5 or 1 Morgan) and qbin (0,
exact, or 10, the FFT mesh). DATES v753 (tests/golden/dates/build_dates.sh;
its binaries on PATH from DATES_BIN, default
~/.cache/popmix-references/dates-v753/bin) runs it with the parameters of
tests/golden/dates/generate_dates_reference.sh, its outputs kept under
OUT_DIR/<config>/ as the goldens keep them; popmix runs it with
compat="dates-v753". The comparison is the golden test's
(tests/golden/test_dates_v753.py), at DATES's own precision: the LD table,
the full-data fit, each chromosome's jackknife estimate and the jackknife
result. A configuration DATES cannot fit must fail in popmix too, or popmix
must warn that its fit is not a date. A fit that differs is explained when
popmix's error is no larger than DATES's on the same curve, or within 0.1%
of it (a flat curve; DATES fits the 6 decimals it printed).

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

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from tests.golden import test_dates_v753 as golden  # noqa: E402  (the golden comparison)

DATES_BIN = Path(os.environ.get("DATES_BIN", Path.home() / ".cache/popmix-references/dates-v753/bin"))
PAR = """genotypename: {prefix}.geno
snpname: {prefix}.snp
indivname: {prefix}.ind
admixlist: admixlist
binsize: 0.001
maxdis: {maxdis}
seed: 77
runmode: 1
chithresh: 0.0
mincount: 4
qbin: {qbin}
runfit: YES
afffit: YES
lovalfit: 0.45
"""


def run_dates(cfg: dict, out: Path) -> str | None:
    """Run DATES; keep its outputs as the goldens do. None, or its error."""
    dest = out / cfg["name"]
    if (dest / "dates.jout").exists():
        return None
    src1, src2, test = cfg["sources"][0], cfg["sources"][1], cfg["target"]
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "admixlist").write_text(f"{src1} {src2} {test} {test}\n", encoding="utf-8")
        (work / "par").write_text(PAR.format(prefix=cfg["prefix"], maxdis=cfg["maxdis"], qbin=cfg["qbin"]),
                                  encoding="utf-8")
        env = {**os.environ, "PATH": f"{DATES_BIN}:{os.environ['PATH']}"}
        run = subprocess.run(["dates", "-p", "par"], cwd=work, env=env, capture_output=True, text=True)
        res = work / test
        files = {"out": res / f"{test}.out", "jin": res / f"{test}.jin", "jout": res / f"{test}.jout",
                 "flog": res / f"expfit_{test}.flog"}
        if not all(f.exists() and f.stat().st_size for f in files.values()):
            return ((run.stdout + run.stderr).strip().splitlines() or ["no output"])[-1]
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copy(work / "par", dest / "par")
        shutil.copy(work / "admixlist", dest / "admixlist")
        for ext, f in files.items():
            shutil.copy(f, dest / f"dates.{ext}")
    return None


def fit_mse(bins, lovalfit_cm: float, gens: float) -> float:
    """The squared error of DATES's fit, A exp(-gens d) + K by least squares
    in A and K, over the bins from lovalfit, at a given decay."""
    d = np.array([b.distance_cm for b in bins if b.distance_cm >= lovalfit_cm - 1e-9]) / 100
    y = np.array([b.correlation for b in bins if b.distance_cm >= lovalfit_cm - 1e-9])
    keep = np.isfinite(y)
    x = np.column_stack([np.exp(-gens * d[keep]), np.ones(keep.sum())])
    coef, *_ = np.linalg.lstsq(x, y[keep], rcond=None)
    return float(np.mean((y[keep] - x @ coef) ** 2))


STOPS_SHORT = "DATES's fit stops above popmix's minimum (DEVIATIONS.md, DATES: optimizer)"
FLAT_RTOL = 1e-3
FLAT = "the curve does not tell the two decays apart: their fit errors are within 0.1%"
NO_DATE = "DATES stops; popmix fits and warns that its fit is not a date, or its curve too sparse to date"


def fit_difference(bins, ref, ours: float, theirs: float) -> dict:
    mine, dates = fit_mse(bins, ref.lovalfit, ours), fit_mse(bins, ref.lovalfit, theirs)
    d = {"popmix": ours, "dates": theirs, "mse": [mine, dates], "popmix_better": mine <= dates * (1 + 1e-9)}
    if d["popmix_better"]:
        d["explained"] = STOPS_SHORT
    elif mine <= dates * (1 + FLAT_RTOL):
        # DATES fits the curve it printed (6 decimals) and this error is of the unrounded one
        d["explained"] = FLAT
    return d


def leave_out_curve(cfg: dict, ref, chrom: int):
    """popmix's LD curve without one chromosome (as DATES's jackknife fits)."""
    pops = [cfg["target"], *cfg["sources"]]
    g = pm.read_genotypes(cfg["prefix"], populations=pops)
    drop = [s.id for s in g.snps if s.chromosome == str(chrom)]
    with tempfile.TemporaryDirectory() as tmp, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sub = f"{tmp}/without_{chrom}"
        pm.convertf(cfg["prefix"], sub, output_format="packedancestrymap", populations=pops, exclude_snps=drop)
        return pm.dates(sub, cfg["target"], cfg["sources"], bin_width_cm=ref.binsize * 100,
                        max_distance_cm=ref.maxdis * 100, min_distance_cm=ref.lovalfit, qbin=ref.qbin,
                        compat=golden.COMPAT, jackknife=False).ld_bins


def compare(cfg: dict, out: Path, error: str | None) -> list[dict]:
    golden.REF_ROOT = out
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            if error is None:
                ref = golden.load_reference(cfg["name"])
                result = golden._run_popmix(ref, golden.COMPAT)
            else:
                result = pm.dates(cfg["prefix"], cfg["target"], cfg["sources"], bin_width_cm=0.1,
                                  max_distance_cm=cfg["maxdis"] * 100,
                                  min_distance_cm=0.45, qbin=cfg["qbin"], compat=golden.COMPAT)
    except Exception as e:  # compared with DATES's outcome, never swallowed
        return [] if error else [{"what": "error", "popmix": f"{type(e).__name__}: {e}", "dates": "ok"}]
    if error:
        d = {"what": "error", "popmix": "ok", "dates": error}
        if any("is not a date" in str(w.message) or "too sparse to date" in str(w.message) for w in caught):
            d["explained"] = NO_DATE
        return [d]
    bad = [{"what": "ld table", "detail": m} for m in golden._ld_mismatches(ref, result.ld_bins)[:5]]
    if bad:
        return bad  # the fits are only comparable on the same curve
    explained = []  # fits where DATES's simplex stopped above popmix's minimum, or on a flat curve
    if abs(result.fit.decay_rate - ref.full_estimate) > golden.fit_tol(ref.binsize, ref.full_estimate):
        d = fit_difference(result.ld_bins, ref, result.fit.decay_rate, ref.full_estimate)
        (explained if "explained" in d else bad).append({"what": "full fit", **d})
    ours = {c: (w, e) for c, w, e in result.jackknife_by_chromosome}
    if set(ours) != set(ref.jackknife_by_chrom):
        bad.append({"what": "jackknife chromosomes", "popmix": sorted(ours), "dates": sorted(ref.jackknife_by_chrom)})
        return bad
    for c, (w, e) in ref.jackknife_by_chrom.items():
        if ours[c][0] != w:
            bad.append({"what": f"chr{c} jackknife weight", "popmix": ours[c][0], "dates": w})
        elif abs(ours[c][1] - e) > golden.fit_tol(ref.binsize, e):
            d = fit_difference(leave_out_curve(cfg, ref, c), ref, ours[c][1], e)
            (explained if "explained" in d else bad).append({"what": f"chr{c} jackknife", **d})
    tol = golden.jackknife_tol(ref)
    if abs(result.generations - ref.jackknife_estimate) > tol or abs(result.generations_se - ref.jackknife_se) > tol:
        d = {"what": "jackknife result", "popmix": [result.generations, result.generations_se],
             "dates": [ref.jackknife_estimate, ref.jackknife_se], "tol": tol}
        # built from the fits: explained when they are
        if explained and not bad:
            d["explained"] = "the jackknife of fits that differ: " + explained[0]["explained"]
        (explained if "explained" in d else bad).append(d)
    return bad + explained


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("pool")
    p.add_argument("out")
    p.add_argument("--configs", type=int, default=24)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    rng = random.Random(args.seed)
    configs = []
    for i in range(args.configs):
        target, *sources = rng.sample(pool, 3)
        configs.append({"name": f"dates{i:03d}", "prefix": str(Path(args.pool).resolve()), "target": target,
                        "sources": sources, "maxdis": rng.choice([0.5, 1.0]), "qbin": rng.choice([0, 10])})
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    summary = {"configs": 0, "disagreements": 0, "configs_disagreeing": 0, "explained": 0, "errors_in_both": 0}
    with ThreadPoolExecutor(args.jobs) as ex, (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg, error in zip(configs, ex.map(lambda c: run_dates(c, out), configs), strict=True):
            found = compare(cfg, out, error)
            bad = [b for b in found if "explained" not in b]
            summary["explained"] += len(found) - len(bad)
            summary["configs"] += 1
            summary["disagreements"] += len(bad)
            summary["configs_disagreeing"] += bool(bad)
            summary["errors_in_both"] += error is not None and not found
            for b in found:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            state = "error in both" if error and not found else \
                f"{len(bad)} disagreements, {len(found) - len(bad)} explained"
            print(f"{cfg['name']}: {cfg['target']} from {cfg['sources']}, maxdis {cfg['maxdis']}, "
                  f"qbin {cfg['qbin']}: {state}", flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
