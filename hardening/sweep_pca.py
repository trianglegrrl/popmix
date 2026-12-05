"""Q3: PCA, popmix against smartpca, on random configurations.

Usage: python hardening/sweep_pca.py POOL_PREFIX OUT_DIR [--configs 40] [--seed 1] [--jobs 4]

Each configuration draws 3 to 6 populations from the pool
(hardening/sweep_pool.py) for the PCA and 0 to 3 ancient ones to project,
and smartpca settings (numoutevec 4-10, numoutlieriter 0 or 5, lsqproject
YES or NO). smartpca 7.2.1 printing full precision
(tests/golden/eigensoft/build_smartpca.sh) runs it, through the golden
generator's own helpers (tests/golden/eigensoft/generate_pca.py: every other
sample labelled Ignore); popmix runs it with compat="eigensoft-7.2.1". As
tests/golden/test_pca_eigensoft.py compares: SNPs used and dropped and
samples used exactly; outliers removed (sample, round, eigenvector, score
rtol 1e-6); every eigenvalue (rtol 1e-9); every coordinate, each
eigenvector up to sign (atol 1e-9, or within twice smartpca's own
error when its eigenvectors are further from orthonormal and centred than
that and popmix's are not: on 10 low-coverage samples smartpca's were off by
1.8e-8); Tracy-Widom statistic, p and effective
markers (rtol 1e-6, p 1e-4).

Writes OUT_DIR/configs.json, OUT_DIR/disagreements.jsonl and
OUT_DIR/summary.json, and prints a line per configuration.
"""

from __future__ import annotations

import argparse
import json
import random
import re
import sys
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import popmix as pm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "golden" / "eigensoft"))
import generate_pca  # noqa: E402  (the golden generator's smartpca helpers)

EIG_RTOL, COORD_ATOL, TW_RTOL, P_RTOL, SCORE_RTOL = 1e-9, 1e-9, 1e-6, 1e-4, 1e-6


def draw(pool: list[str], prefix: str, n: int, rng: random.Random) -> list[dict]:
    ancient = [p for p in pool if p.endswith(".AG")]
    configs = []
    for i in range(n):
        pca = rng.sample(pool, rng.randint(3, 6))
        others = [p for p in ancient if p not in pca]
        project = rng.sample(others, min(rng.randint(0, 3), len(others)))
        params: dict = {"numoutevec": rng.randint(4, 10), "numoutlieriter": rng.choice([0, 5])}
        if project and rng.random() < 0.5:
            params["lsqproject"] = "YES"
        configs.append({"name": f"pca{i:03d}", "prefix": prefix, "pca_pops": pca, "project_pops": project,
                        "params": params})
    return configs


def smartpca(cfg: dict) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        prefix = generate_pca.relabel(cfg["prefix"], cfg["pca_pops"] + cfg["project_pops"], work)
        try:
            return generate_pca.run_smartpca(generate_pca.HIPREC, prefix, cfg, work, "ref")
        except Exception as e:  # compared with popmix's outcome, never swallowed
            return {"error": f"{type(e).__name__}: {e}"}


def defect(x: np.ndarray) -> float:
    """How far the PCA samples' coordinates (unit eigenvectors, one per
    column) are from orthonormal and centred: the eigensolver's own error."""
    gram = x.T @ x
    return float(max(np.max(np.abs(gram - np.eye(gram.shape[0]))), np.max(np.abs(x.sum(axis=0)))))


def compare(cfg: dict, ref: dict) -> list[dict]:
    p = cfg["params"]
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            ours = pm.smartpca(cfg["prefix"], cfg["pca_pops"], cfg["project_pops"], n_components=p["numoutevec"],
                               outlier_iterations=p["numoutlieriter"], lsqproject=p.get("lsqproject") == "YES",
                               compat="eigensoft-7.2.1")
    except Exception as e:
        return [] if "error" in ref else [{"what": "error", "popmix": f"{type(e).__name__}: {e}", "smartpca": "ok"}]
    if "error" in ref:
        return [{"what": "error", "popmix": "ok", "smartpca": ref["error"]}]
    bad = []
    for name, mine, theirs in (("snps used", ours.n_snps_used, ref["n_snps_used"]),
                               ("snps killed", ours.n_snps_killed, ref["n_snps_killed"]),
                               ("pca samples", ours.n_pca_samples, ref["n_samples_used"])):
        if mine != theirs:
            bad.append({"what": name, "popmix": mine, "smartpca": theirs})
    o = ours.outliers
    if o["id"].tolist() != [x["id"] for x in ref["outliers"]] or \
            o["iteration"].tolist() != [x["iter"] for x in ref["outliers"]] or \
            (o["pc"] - 1).tolist() != [x["evec"] for x in ref["outliers"]]:
        bad.append({"what": "outliers", "popmix": o["id"].tolist(), "smartpca": [x["id"] for x in ref["outliers"]]})
    elif len(o) and not np.allclose(o["score"].abs().to_numpy(float), [abs(x["sigmage"]) for x in ref["outliers"]],
                                    rtol=SCORE_RTOL, atol=0):
        bad.append({"what": "outlier scores"})
    theirs = np.asarray(ref["eigenvalues"])
    if len(ours.eigenvalues) != len(theirs) or not np.allclose(ours.eigenvalues, theirs, rtol=EIG_RTOL, atol=1e-12):
        worst = float(np.max(np.abs(np.asarray(ours.eigenvalues)[:len(theirs)] - theirs[:len(ours.eigenvalues)])))
        bad.append({"what": "eigenvalues", "worst": worst, "count": [len(ours.eigenvalues), len(theirs)]})
    if ours.coords["id"].tolist() != [s["id"] for s in ref["samples"]]:
        bad.append({"what": "coordinate samples", "popmix": len(ours.coords), "smartpca": len(ref["samples"])})
    else:
        t = np.array([s["coords"] for s in ref["samples"]])
        m = ours.coords[[f"PC{j + 1}" for j in range(t.shape[1])]].to_numpy()
        # popmix's warning of a component with eigenvalue 0: its coordinates and later ones are arbitrary,
        # and with lsqproject every coordinate of a projected sample
        null = [int(x.group(1)) for w in caught if (x := re.match(r"PCA: PC(\d+) \(of", str(w.message)))]
        axes = ours.coords["role"].to_numpy() == "pca"  # the sign from the samples that define the axes
        real = null[0] - 1 if null else t.shape[1]  # the components with an eigenvalue above 0
        slack, ours_exact = defect(t[axes, :real]), defect(m[axes, :real]) <= COORD_ATOL
        for j in range(t.shape[1]):
            sign = np.sign(np.dot(m[axes, j], t[axes, j])) or 1.0
            diff = np.abs(sign * m[:, j] - t[:, j])
            worst = float(np.max(diff))
            if worst > COORD_ATOL:
                d = {"what": f"PC{j + 1} coordinates", "worst": worst}
                arbitrary = f"PC{null[0]} has eigenvalue 0: popmix warns these coordinates are arbitrary" if null else ""
                if null and j + 1 >= null[0]:
                    d["explained"] = arbitrary
                else:  # the samples that define the axes, and the projected ones, each on its own
                    on_axes, projected = float(np.max(diff[axes], initial=0)), float(np.max(diff[~axes], initial=0))
                    why = []
                    if on_axes > COORD_ATOL:
                        why.append(f"smartpca's eigenvectors are orthonormal only to {slack:.1e} (popmix's to "
                                   f"{COORD_ATOL:g}): its solver's own error" if ours_exact and on_axes <= 2 * slack
                                   else "")
                    if projected > COORD_ATOL:
                        why.append(f"{arbitrary}, and so, with lsqproject, every projected coordinate"
                                   if null and p.get("lsqproject") == "YES" else "")
                    if all(why):
                        d["explained"] = "; ".join(why)
                bad.append(d)
    tw = ours.tracy_widom
    for col, rtol in (("eigenvalue", EIG_RTOL), ("twstat", TW_RTOL), ("p", P_RTOL), ("neff", TW_RTOL)):
        want = np.array([np.nan if r[col] is None else r[col] for r in ref["tracy_widom"]], dtype=float)
        got = tw[col].to_numpy(float)
        if len(got) != len(want) or not np.allclose(got, want, rtol=rtol, atol=0, equal_nan=True):
            bad.append({"what": f"tracy-widom {col}"})
    return bad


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
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    configs = draw(pool, args.pool, args.configs, random.Random(args.seed))
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    summary = {"configs": 0, "disagreements": 0, "configs_disagreeing": 0, "explained": 0, "errors_in_both": 0}
    with ThreadPoolExecutor(args.jobs) as pool_, (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg, ref in zip(configs, pool_.map(smartpca, configs), strict=True):
            found = compare(cfg, ref)
            bad = [b for b in found if "explained" not in b]
            summary["explained"] += len(found) - len(bad)
            summary["configs"] += 1
            summary["disagreements"] += len(bad)
            summary["configs_disagreeing"] += bool(bad)
            summary["errors_in_both"] += "error" in ref and not bad
            for b in found:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            print(f"{cfg['name']}: {len(cfg['pca_pops'])} PCA + {len(cfg['project_pops'])} projected, "
                  f"{cfg['params']}: {'error in both' if 'error' in ref and not bad else f'{len(bad)} disagreements'}, "
                  f"{len(found) - len(bad)} explained",
                  flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
