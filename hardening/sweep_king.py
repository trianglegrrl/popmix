"""Q3: KING-robust kinship, popmix against PLINK 2, on random sample sets.

Usage: python hardening/sweep_king.py POOL_PREFIX OUT_DIR [--configs 40] [--seed 1] [--jobs 4]

Each configuration draws 2 to 5 populations from the pool
(hardening/sweep_pool.py), modern and ancient. AdmixTools convertf writes
them as PLINK files and PLINK 2 runs --make-king-table counts and
--make-king triangle bin, through the golden generator's own steps
(tests/golden/plink2/generate_king.py); popmix runs pm.king on the pool.
As tests/golden/test_king_plink2.py compares: the same pairs in the same
order, the counts exactly (PLINK 2's HET1_HOM2 is het in IID2: PLINK2-0001;
an NSNP that differs is checked against PLINK 2 run on that pair alone,
which can count one SNP fewer than it does among other samples),
and the kinship against the binary matrix (rtol 1e-10; minus infinity
where a sample has no heterozygous call).

Writes OUT_DIR/configs.json, OUT_DIR/disagreements.jsonl and
OUT_DIR/summary.json, and prints a line per configuration.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import popmix as pm

os.environ.setdefault("CONVERTF", str(Path.home() / "tools" / "bin" / "convertf"))
os.environ.setdefault("PLINK2", str(Path.home() / "tools" / "bin" / "plink2"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "golden" / "plink2"))
import generate_king  # noqa: E402  (the golden generator's convertf and PLINK 2 steps)

COUNTS = {"nsnp": "NSNP", "hethet": "HETHET", "ibs0": "IBS0", "het1_hom2": "HET2_HOM1", "het2_hom1": "HET1_HOM2"}


def plink2_king(cfg: dict) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        try:
            bed = generate_king.to_bed(cfg["prefix"], cfg["pops"], work)
            subprocess.run([generate_king.PLINK2, "--bfile", str(bed), "--make-king-table", "counts",
                            "cols=id,nsnp,hethet,ibs0,ibs1,kinship", "--make-king", "triangle", "bin",
                            "--threads", "2", "--out", str(work / "king")], capture_output=True, text=True, check=True)
        except subprocess.CalledProcessError as e:
            return {"error": (e.stderr or e.stdout or "").strip().splitlines()[-1:]}
        table = (work / "king.kin0").read_text(encoding="utf-8").splitlines()
        header = table[0].lstrip("#").split("\t")
        rows = [dict(zip(header, line.split("\t"), strict=True)) for line in table[1:]]
        tri = np.fromfile(work / "king.king.bin", dtype=np.float64)
    return {"rows": rows, "kinship": tri}


def nsnp_alone(cfg: dict, id1: str, id2: str) -> int:
    """PLINK 2's NSNP for a pair run on that pair alone: with other samples
    in the run it can count one SNP more (DEVIATIONS.md, PLINK 2)."""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        bed = generate_king.to_bed(cfg["prefix"], cfg["pops"], work)
        fam = {line.split()[1]: line.split()[0] for line in Path(f"{bed}.fam").read_text(encoding="utf-8").splitlines()}
        (work / "keep.txt").write_text(f"{fam[id1]} {id1}\n{fam[id2]} {id2}\n", encoding="utf-8")
        subprocess.run([generate_king.PLINK2, "--bfile", str(bed), "--keep", str(work / "keep.txt"),
                        "--make-king-table", "counts", "cols=id,nsnp", "--out", str(work / "pair")],
                       capture_output=True, check=True)
        return int((work / "pair.kin0").read_text(encoding="utf-8").splitlines()[1].split("\t")[-1])


def compare(cfg: dict, ref: dict) -> list[dict]:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ours = pm.king(cfg["prefix"], cfg["pops"])
    except Exception as e:
        return [] if "error" in ref else [{"what": "error", "popmix": f"{type(e).__name__}: {e}", "plink2": "ok"}]
    if "error" in ref:
        return [{"what": "error", "popmix": "ok", "plink2": ref["error"]}]
    rows = ref["rows"]
    if ours["id1"].tolist() != [r["IID1"] for r in rows] or ours["id2"].tolist() != [r["IID2"] for r in rows]:
        return [{"what": "pairs", "popmix": len(ours), "plink2": len(rows)}]
    bad = []
    for col, theirs in COUNTS.items():
        want = np.array([int(r[theirs]) for r in rows])
        got = ours[col].to_numpy()
        differ = np.nonzero(got != want)[0]
        if col == "nsnp":
            # explained where PLINK 2 run on the pair alone counts as popmix does
            differ = [k for k in differ if nsnp_alone(cfg, rows[k]["IID1"], rows[k]["IID2"]) != got[k]]
        if len(differ):
            k = int(differ[0])
            bad.append({"what": f"{col} counts", "pair": [rows[k]["IID1"], rows[k]["IID2"]], "popmix": int(got[k]),
                        "plink2": int(want[k]), "pairs_differing": len(differ)})
    got, want = ours["kinship"].to_numpy(float), ref["kinship"]
    same_inf = np.isneginf(got) == np.isneginf(want)
    finite = np.isfinite(got) & np.isfinite(want)
    ok = same_inf & (~finite | np.isclose(got, want, rtol=1e-10, atol=0))
    if not ok.all():
        k = int(np.nonzero(~ok)[0][0])
        bad.append({"what": "kinship", "pair": [rows[k]["IID1"], rows[k]["IID2"]], "popmix": float(got[k]),
                    "plink2": float(want[k]), "pairs_differing": int((~ok).sum())})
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
    rng = random.Random(args.seed)
    configs = [{"name": f"king{i:03d}", "prefix": args.pool, "pops": rng.sample(pool, rng.randint(2, 5))}
               for i in range(args.configs)]
    (out / "configs.json").write_text(json.dumps(configs, indent=1), encoding="utf-8")
    summary = {"configs": 0, "pairs": 0, "disagreements": 0, "errors_in_both": 0}
    with ThreadPoolExecutor(args.jobs) as ex, (out / "disagreements.jsonl").open("w", encoding="utf-8") as log:
        for cfg, ref in zip(configs, ex.map(plink2_king, configs), strict=True):
            bad = compare(cfg, ref)
            summary["configs"] += 1
            summary["pairs"] += len(ref.get("rows", []))
            summary["disagreements"] += len(bad)
            summary["errors_in_both"] += "error" in ref and not bad
            for b in bad:
                log.write(json.dumps({"config": cfg["name"], **b}, default=str) + "\n")
            log.flush()
            print(f"{cfg['name']}: {len(cfg['pops'])} populations, {len(ref.get('rows', []))} pairs: "
                  f"{len(bad)} disagreements", flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
