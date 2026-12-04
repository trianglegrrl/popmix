"""Q3: ROLLOFF, popmix against ROLLOFF (ADMIXTOOLS 7.0.2), on random configurations.

Usage: python hardening/sweep_rolloff.py POOL_PREFIX OUT_DIR [--configs 24] [--seed 1] [--jobs 4]

Each configuration draws an admixed population and two references from the
pool (hardening/sweep_pool.py), maxdis (0.1 or 0.2 Morgan), chithresh (0 or
6), ZDIPCORR (YES or NO) and either every autosome or 3 to 6 of them.
ROLLOFF runs it through the golden generator's own steps
(tests/golden/rolloff/generate_rolloff.py: the full-precision build checked
against the stock one, rexpfit.r's fit, dowtjack's jackknife); popmix runs
it as tests/golden/test_rolloff.py does and is compared as it compares: the
bins and each chromosome's jackknife bins (rtol 1e-9, counts exactly), and
the fits and jackknife to nls's convergence (rtol 1e-4). A fit that differs
is explained when popmix's squared error is no larger than nls's (nls
stopped short of the minimum).

Writes OUT_DIR/configs.json, OUT_DIR/disagreements.jsonl and
OUT_DIR/summary.json, and prints a line per configuration.
"""

from __future__ import annotations

import argparse
import json
import random
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tests" / "golden" / "rolloff"))
import generate_rolloff  # noqa: E402  (the golden generator's ROLLOFF, rexpfit and dowtjack steps)

import popmix._core as core  # noqa: E402
from tests.golden import test_rolloff as golden  # noqa: E402  (the golden comparison)

FIT_RTOL = 1e-4


def draw(pool: list[str], prefix: str, n: int, rng: random.Random) -> list[dict]:
    configs = []
    for i in range(n):
        admixpop, *refs = rng.sample(pool, 3)
        chroms = None if rng.random() < 0.5 else sorted(rng.sample([str(c) for c in range(1, 23)], rng.randint(3, 6)),
                                                         key=int)
        params = {**generate_rolloff.PARAMS, "maxdis": rng.choice([0.1, 0.2]), "chithresh": rng.choice([0.0, 6.0]),
                  "zdipcorrmode": rng.choice(["YES", "NO"])}
        configs.append({"name": f"rolloff{i:03d}", "prefix": prefix, "admixpop": admixpop, "refs": refs,
                        "chromosomes": chroms, "params": params})
    return configs


def rolloff(cfg: dict) -> dict:
    try:
        return generate_rolloff.reference(cfg, cfg["params"])
    except Exception as e:  # compared with popmix's outcome, never swallowed
        return {"error": f"{type(e).__name__}: {str(e)[-300:]}"}


def same(ours: list | None, theirs: list | None) -> bool:
    if ours is None or theirs is None or None in theirs:
        return ours is None and theirs is None
    return bool(np.allclose(ours, theirs, rtol=FIT_RTOL, atol=0))


def fit_differs(bins: dict, ours: list, theirs: list) -> dict | None:
    """None when the fits agree, or popmix's is at least as good as nls's."""
    if same(ours, theirs):
        return None
    if ours is None or theirs is None or None in theirs:
        return {"popmix": ours, "rolloff": theirs}
    mine, nls = golden._sse(bins, ours), golden._sse(bins, theirs)
    if mine <= nls * (1 + 1e-12):
        return None
    return {"popmix": ours, "rolloff": theirs, "sse": [mine, nls]}


def compare(cfg: dict, ref: dict) -> list[dict]:
    p = cfg["params"]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ours = core.rolloff(cfg["prefix"], cfg["admixpop"], cfg["refs"], binsize=p["binsize"], maxdis=p["maxdis"],
                                runmode=p["runmode"], zdipcorr=p["zdipcorrmode"] == "YES", chithresh=p["chithresh"],
                                chromosomes=cfg["chromosomes"])
    except Exception as e:
        if "error" in ref:
            ref["popmix_error"] = f"{type(e).__name__}: {e}"  # logged beside ROLLOFF's, to read them together
            return []
        return [{"what": "error", "popmix": f"{type(e).__name__}: {e}", "rolloff": "ok"}]
    if "error" in ref:
        return [{"what": "error", "popmix": "ok", "rolloff": ref["error"]}]
    bad = []
    try:
        golden._check(ours["bins"], ref["bins"], "full", "zscore")
    except AssertionError as e:
        bad.append({"what": "bins", "detail": str(e)[:500]})
    if ours["chromosomes"] != list(ref["jackknife_bins"]):
        bad.append({"what": "jackknife chromosomes", "popmix": ours["chromosomes"],
                    "rolloff": list(ref["jackknife_bins"])})
        return bad
    for c, b in zip(ours["chromosomes"], ours["jackknife_bins"], strict=True):
        try:
            golden._check(b, ref["jackknife_bins"][c], f"without {c}", "zscore")
        except AssertionError as e:
            bad.append({"what": f"chr{c} jackknife bins", "detail": str(e)[:500]})
    if (d := fit_differs(ours["bins"], ours["fit"], ref["fit"])) is not None:
        bad.append({"what": "full fit", **d})
    for c, f, b in zip(ours["chromosomes"], ours["jackknife_fits"], ours["jackknife_bins"], strict=True):
        if (d := fit_differs(b, f, ref["jackknife_fits"][c])) is not None:
            bad.append({"what": f"chr{c} fit", **d})
    if ours["snp_weights"] != [ref["snp_weights"][c] for c in ours["chromosomes"]]:
        bad.append({"what": "snp weights", "popmix": ours["snp_weights"], "rolloff": ref["snp_weights"]})
    # a jackknife built from fits that differ (popmix's no worse) differs with them
    fits_agree = same(ours["fit"], ref["fit"]) and all(
        same(f, ref["jackknife_fits"][c]) for c, f in zip(ours["chromosomes"], ours["jackknife_fits"], strict=True))
    if fits_agree and not same(ours["jackknife"], ref["jackknife"]):
        bad.append({"what": "jackknife", "popmix": ours["jackknife"], "rolloff": ref["jackknife"]})
    return bad


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("pool")
    p.add_argument("out")
    p.add_argument("--configs", type=int, default=24)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    configs = draw(pool, str(Path(args.pool).resolve()), args.configs, random.Random(args.seed))
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    summary = {"configs": 0, "disagreements": 0, "configs_disagreeing": 0, "errors_in_both": 0}
    with ThreadPoolExecutor(args.jobs) as ex, (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg, ref in zip(configs, ex.map(rolloff, configs), strict=True):
            bad = compare(cfg, ref)
            summary["configs"] += 1
            summary["disagreements"] += len(bad)
            summary["configs_disagreeing"] += bool(bad)
            summary["errors_in_both"] += "error" in ref and not bad
            if "error" in ref and not bad:
                bad_both = {"what": "error in both", "popmix": ref.get("popmix_error"), "rolloff": ref["error"]}
                log.write(json.dumps({"config": cfg["name"], **bad_both}) + "\n")
            for b in bad:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            state = "error in both" if "error" in ref and not bad else f"{len(bad)} disagreements"
            print(f"{cfg['name']}: {cfg['admixpop']} from {cfg['refs']}, chromosomes {cfg['chromosomes'] or 'all'}, "
                  f"maxdis {cfg['params']['maxdis']}, chithresh {cfg['params']['chithresh']}, "
                  f"zdipcorr {cfg['params']['zdipcorrmode']}: {state}", flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
