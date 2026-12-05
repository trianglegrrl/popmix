"""Q3: ROLLOFF, popmix against ROLLOFF (ADMIXTOOLS 7.0.2), on random configurations.

Usage: python hardening/sweep_rolloff.py POOL_PREFIX OUT_DIR [--configs 24] [--seed 1] [--jobs 4] [--sparse]

Each configuration draws an admixed population from the pool's
present-day genomes (.DG: diploid, fully called; ROLLOFF counts few SNP
pairs in pseudo-haploid ancient samples, and none in most), maxdis (0.1
or 0.2 Morgan), chithresh (0 or 6), ZDIPCORR (YES or NO), either every
autosome or 3 to 6 of them, and two references from the pool
(hardening/sweep_pool.py): with chithresh 6, from the populations of at
least minparentcount (10) samples, since ROLLOFF tests a pair for LD in a
reference only with that many samples called at both SNPs and otherwise
drops it (in most of the pool's ancient populations every pair).
ROLLOFF runs it through the golden generator's own steps
(tests/golden/rolloff/generate_rolloff.py: the full-precision build checked
against the stock one, rexpfit.r's fit, dowtjack's jackknife); popmix runs
it as tests/golden/test_rolloff.py does and is compared as it compares: the
bins and each chromosome's jackknife bins (rtol 1e-9, or 1e-6 with
ZDIPCORR NO, whose statistic moves that much with an ulp; counts exactly), and
the fits and jackknife to nls's convergence (rtol 1e-4). A fit that differs
is explained when popmix's squared error is no larger than nls's (nls
stopped short of the minimum) or nls failed where popmix fits (logged with
its reason, and whether popmix warns its fit is no date), and a jackknife that differs when dowtjack
gives popmix's from popmix's own fits. Where rexpfit.r gives no date (nls
fails, or stops at a singular gradient) popmix must warn that its fit is
not a date.

With --sparse (Q4, on hardening/ancient_pool.py's pool) one reference
is a low-coverage population, each in turn (not .DG, under 10 samples, so chithresh is
0: with 6 ROLLOFF and popmix both refuse it, as tests/python/
test_rolloff_no_pairs.py checks) and each configuration takes 3 to 6
autosomes; the dense configurations are the Q3 sweep's.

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

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tests" / "golden" / "rolloff"))
import generate_rolloff  # noqa: E402  (the golden generator's ROLLOFF, rexpfit and dowtjack steps)

import popmix._core as core  # noqa: E402
from tests.golden import test_rolloff as golden  # noqa: E402  (the golden comparison)

FIT_RTOL = 1e-4
# ZDIPCORR NO's LD statistic, a likelihood-ratio chi-square, is the
# difference of two nearly equal log-likelihoods: computing log as
# log2(x) ln 2 instead, a change of an ulp, moves popmix's own bins by up to
# 3.7e-7 relative (rolloff003, 005 of seed 1; YES's bins do not move), and
# ROLLOFF's by as much. Its bins are compared to 1e-6 of each value, and of
# the curve's largest.
ZDIP_NO_RTOL = 1e-6


def check_bins(ours: dict, theirs: list, label: str, zdipcorr: bool) -> None:
    if zdipcorr:
        golden._check(ours, theirs, label, "zscore")
        return
    t = np.array(theirs)
    np.testing.assert_allclose(100 * np.array(ours["d"]), t[:, 0], rtol=1e-12, err_msg=label)
    for col, key in ((1, "zscore"), (2, "regression"), (3, "corr")):
        np.testing.assert_allclose(ours[key], t[:, col], rtol=ZDIP_NO_RTOL,
                                   atol=ZDIP_NO_RTOL * np.abs(t[:, col]).max(), err_msg=f"{label} {key}")
    assert list(ours["count"]) == list(t[:, 4]), label


MINPARENTCOUNT = 10


def draw(sizes: dict[str, int], prefix: str, n: int, rng: random.Random, sparse: bool = False) -> list[dict]:
    """`sizes`: the pool's populations and their sample counts."""
    configs = []
    lows = rng.sample(sorted(p for p, k in sizes.items() if not p.endswith(".DG") and k < MINPARENTCOUNT),
                      k=sum(1 for p, k in sizes.items() if not p.endswith(".DG") and k < MINPARENTCOUNT))
    for i in range(n):
        admixpop = rng.choice([p for p in sizes if p.endswith(".DG")])
        if sparse:
            low = lows[i % len(lows)]  # each in turn, so every low-coverage population is a reference
            other = rng.choice([p for p in sizes if p not in (admixpop, low)])
            chroms = sorted(rng.sample([str(c) for c in range(1, 23)], rng.randint(3, 6)), key=int)
            params = {**generate_rolloff.PARAMS, "maxdis": rng.choice([0.1, 0.2]), "chithresh": 0.0,
                      "zdipcorrmode": rng.choice(["YES", "NO"])}
            configs.append({"name": f"rolloff{i:03d}", "prefix": prefix, "admixpop": admixpop,
                            "refs": rng.sample([low, other], 2), "chromosomes": chroms, "params": params})
            continue
        chroms = None if rng.random() < 0.5 else sorted(rng.sample([str(c) for c in range(1, 23)], rng.randint(3, 6)),
                                                         key=int)
        params = {**generate_rolloff.PARAMS, "maxdis": rng.choice([0.1, 0.2]), "chithresh": rng.choice([0.0, 6.0]),
                  "zdipcorrmode": rng.choice(["YES", "NO"])}
        least = MINPARENTCOUNT if params["chithresh"] > 0 else 1
        refs = rng.sample([p for p, k in sizes.items() if p != admixpop and k >= least], 2)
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


def fit_differs(bins: dict, ours: list, theirs: list, undated: bool) -> dict | None:
    """None when the fits agree, or popmix's is at least as good as nls's;
    explained where nls failed (`undated`: popmix warned its fit is no date)."""
    if same(ours, theirs):
        return None
    if ours is not None and (theirs is None or None in theirs):
        why = "determines no date, and popmix says so" if undated else "dates the curve"
        return {"popmix": ours, "rolloff": theirs, "explained": f"nls failed; popmix's least squares {why}"}
    if ours is None or theirs is None or None in theirs:
        return {"popmix": ours, "rolloff": theirs}
    mine, nls = golden._sse(bins, ours), golden._sse(bins, theirs)
    if mine <= nls * (1 + 1e-12):
        return None
    return {"popmix": ours, "rolloff": theirs, "sse": [mine, nls]}


def compare(cfg: dict, ref: dict) -> list[dict]:
    p = cfg["params"]
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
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
        check_bins(ours["bins"], ref["bins"], "full", p["zdipcorrmode"] == "YES")
    except AssertionError as e:
        bad.append({"what": "bins", "detail": str(e)[:1500]})
    if ours["chromosomes"] != list(ref["jackknife_bins"]):
        bad.append({"what": "jackknife chromosomes", "popmix": ours["chromosomes"],
                    "rolloff": list(ref["jackknife_bins"])})
        return bad
    for c, b in zip(ours["chromosomes"], ours["jackknife_bins"], strict=True):
        try:
            check_bins(b, ref["jackknife_bins"][c], f"without {c}", p["zdipcorrmode"] == "YES")
        except AssertionError as e:
            bad.append({"what": f"chr{c} jackknife bins", "detail": str(e)[:1500]})
    no_date = any("is not a date" in str(w.message) for w in caught)
    if not ref["dated"]:
        # rexpfit.r gives no date: popmix must say its fit is none either
        if not no_date:
            bad.append({"what": "undated", "popmix": ours["fit"], "rolloff": ref["fit"]})
        return bad
    if (d := fit_differs(ours["bins"], ours["fit"], ref["fit"], no_date)) is not None:
        bad.append({"what": "full fit", **d})
    undated = set()
    for w in caught:
        if m := re.search(r"with chromosome (.+?) left out the curve determines no date", str(w.message)):
            undated |= set(m.group(1).split(", "))
    for c, f, b in zip(ours["chromosomes"], ours["jackknife_fits"], ours["jackknife_bins"], strict=True):
        if (d := fit_differs(b, f, ref["jackknife_fits"][c], c in undated)) is not None:
            bad.append({"what": f"chr{c} fit", **d})
    if ours["snp_weights"] != [ref["snp_weights"][c] for c in ours["chromosomes"]]:
        bad.append({"what": "snp weights", "popmix": ours["snp_weights"], "rolloff": ref["snp_weights"]})
    # the jackknife amplifies the fits' differences (each pseudo-value
    # scales a chromosome's by about the number of chromosomes), so one that
    # differs is explained when dowtjack, given popmix's own fits, gives it
    if not same(ours["jackknife"], ref["jackknife"]):
        with tempfile.TemporaryDirectory() as tmp:
            fits = dict(zip(ours["chromosomes"], ours["jackknife_fits"], strict=True))
            oracle = generate_rolloff.dowtjack(Path(tmp), fits, fits, ref["snp_weights"], ours["fit"][2])
        if oracle is None or not np.allclose(ours["jackknife"], oracle, rtol=1e-9, atol=0):
            bad.append({"what": "jackknife", "popmix": ours["jackknife"], "rolloff": ref["jackknife"],
                        "dowtjack_of_popmix_fits": oracle})
    return bad


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("pool")
    p.add_argument("out")
    p.add_argument("--configs", type=int, default=24)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--sparse", action="store_true")
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pool = Path(f"{args.pool}.pool").read_text(encoding="utf-8").split()
    labels = [line.split()[2] for line in Path(f"{args.pool}.ind").read_text(encoding="utf-8").splitlines()]
    sizes = {p: labels.count(p) for p in pool}
    configs = draw(sizes, str(Path(args.pool).resolve()), args.configs, random.Random(args.seed),
                   args.sparse)
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    summary = {"configs": 0, "disagreements": 0, "configs_disagreeing": 0, "explained": 0, "errors_in_both": 0}
    with ThreadPoolExecutor(args.jobs) as ex, (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg, ref in zip(configs, ex.map(rolloff, configs), strict=True):
            found = compare(cfg, ref)
            bad = [b for b in found if "explained" not in b]
            summary["explained"] += len(found) - len(bad)
            summary["configs"] += 1
            summary["disagreements"] += len(bad)
            summary["configs_disagreeing"] += bool(bad)
            summary["errors_in_both"] += "error" in ref and not bad
            if "error" in ref and not bad:
                bad_both = {"what": "error in both", "popmix": ref.get("popmix_error"), "rolloff": ref["error"]}
                log.write(json.dumps({"config": cfg["name"], **bad_both}) + "\n")
            for b in found:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            state = "error in both" if "error" in ref and not bad else \
                f"{len(bad)} disagreements, {len(found) - len(bad)} explained"
            print(f"{cfg['name']}: {cfg['admixpop']} from {cfg['refs']}, chromosomes {cfg['chromosomes'] or 'all'}, "
                  f"maxdis {cfg['params']['maxdis']}, chithresh {cfg['params']['chithresh']}, "
                  f"zdipcorr {cfg['params']['zdipcorrmode']}: {state}", flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
