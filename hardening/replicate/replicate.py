#!/usr/bin/env python3
"""Published admixture models rerun on AADR v66.p1 (TASKS.md Q7).

Haak et al. 2015 (Nature 522:207), SI10: the Yamnaya share of Late Neolithic and Bronze Age Germans as
(target, Yamnaya, Esperstedt_MN), Table S10.8, and the alternatives of Table S10.5. Lazaridis et al. 2016 (Nature
536:419), SI7: the best qpAdm models of Table S7.25, and the admixture graph of Fig. S4.11 (SI4). Every published
value here was read from the papers' final supplementary information; the graph's admixture labels were read from
an image, by eye.

Populations are each paper's individuals by ID (haak2015_labels.tsv from the arXiv preprint's Extended Data Table
2; lazaridis2016_labels.tsv from Supplementary Data Table 1's "Analysis Label"), mapped to AADR through the
annotation's Individual ID, one genetic ID each (1240K capture first); present-day populations are AADR groups.
Kharia and Onge are not in the public AADR, so Haak's World Foci 15 is 13 here and Lazaridis's O9 is 8;
Bougainville is AADR's Nasioi, Eskimo its Eskimo_Naukan and Eskimo_ChaplinSireniki.

Each qpAdm model runs in popmix (`qpadm --f4-snps model`, each f4 from the genotypes on the SNPs every population
of the model has data for, as classic qpAdm) and in admixtools2 (`qpadm(prefix)`, the same rule; `admixtools2.R`)
on the same PACKEDANCESTRYMAP file; the graph in popmix and admixtools2 (`graph.R`). Writes OUT/report.md.

Usage: python hardening/replicate/replicate.py --aadr DIR --out DIR   (DIR holding the v66.p1 HO and 1240K files)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).parent
WF = ["Ami", "Biaka", "Bougainville", "Chukchi", "Eskimo", "Han", "Ju_hoan_North", "Karitiana", "Mbuti", "Papuan", "She", "Ulchi", "Yoruba"]
A8 = ["HungaryGamba_EN", "Kostenki14", "LBK_EN", "Loschbour", "MA1", "Motala_HG", "Spain_EN", "Ust_Ishim"]
O8 = ["Ust_Ishim", "Kostenki14", "MA1", "Han", "Papuan", "Chukchi", "Karitiana", "Mbuti"]
LETTER = {"A": "Anatolia_N", "C": "CHG", "E": "EHG", "I": "Iran_N", "L": "Levant_N", "N": "Natufian", "W": "WHG",
          "S": "Switzerland_HG"}
MODERN = {"Ami": ["Ami"], "Biaka": ["Biaka"], "Bougainville": ["Nasioi"], "Chukchi": ["Chukchi"],
          "Eskimo": ["Eskimo_Naukan", "Eskimo_ChaplinSireniki"], "Han": ["Han"], "Ju_hoan_North": ["Ju_hoan_North"],
          "Karitiana": ["Karitiana"], "Mbuti": ["Mbuti"], "Papuan": ["Papuan"], "She": ["She"], "Ulchi": ["Ulchi"],
          "Yoruba": ["Yoruba"]}
PRIORITY = [".AG", ".SG", ".DG", ".HO"]

# Haak 2015 Table S10.8: Yamnaya share +- SE with World Foci 15, the 8 ancient outgroups, and all 23
HAAK = {
    "Corded_Ware_LN": [(0.764, 0.066), (0.743, 0.027), (0.731, 0.022)],
    "Karsdorf_LN": [(0.823, 0.128), (0.821, 0.081), (0.745, 0.064)],
    "Unetice_EBA": [(0.543, 0.062), (0.632, 0.024), (0.625, 0.019)],
    "BenzigerodeHeimburg_LN": [(0.472, 0.097), (0.650, 0.032), (0.618, 0.026)],
    "Bell_Beaker_LN": [(0.387, 0.071), (0.534, 0.030), (0.555, 0.023)],
    "Alberstedt_LN": [(0.422, 0.098), (0.568, 0.040), (0.531, 0.034)],
    "Halberstadt_LBA": [(0.556, 0.108), (0.488, 0.041), (0.520, 0.032)],
}
# Haak 2015 Table S10.5: p of rank 1 for Corded_Ware_LN with World Foci 15 (no weights given)
HAAK_S10_5 = [(["Yamnaya", "Esperstedt_MN"], 0.421), (["Yamnaya", "Baalberge_MN"], 0.238),
              (["Karelia_HG", "Baalberge_MN"], 0.179), (["Karelia_HG", "Esperstedt_MN"], 0.707)]
# Lazaridis 2016 Table S7.25: target, {source: share}, SE, right set (O9 + letters), p
LAZ = [
    ("Levant_N", {"Natufian": 0.667, "Anatolia_N": 0.333}, 0.078, "EW", 0.205),
    ("Steppe_EMBA", {"EHG": 0.568, "Iran_ChL": 0.432}, 0.012, "ALNW", 0.057),
    ("Levant_BA", {"Levant_N": 0.557, "Iran_ChL": 0.443}, 0.028, "ACENSW", 0.806),
    ("Anatolia_ChL", {"Anatolia_N": 0.671, "Iran_ChL": 0.329}, 0.075, "NW", 0.116),
    ("Europe_EN", {"Anatolia_N": 0.929, "WHG": 0.071}, 0.023, "", 0.250),
    ("Europe_MNChL", {"Anatolia_N": 0.779, "WHG": 0.221}, 0.028, "", 0.115),
    ("Europe_LNBA", {"Europe_MNChL": 0.469, "Steppe_EMBA": 0.531}, 0.016, "", 0.237),
    ("CHG", {"Iran_N": 0.716, "WHG": 0.070, "EHG": 0.214}, 0.060, "LN", 0.452),
    ("Iran_ChL", {"Iran_N": 0.167, "CHG": 0.631, "Levant_N": 0.202}, 0.103, "ENSW", 0.267),
    ("SHG", {"EHG": 0.429, "WHG": 0.571}, 0.030, "", 0.138),
    ("Steppe_MLBA", {"Steppe_EMBA": 0.684, "Europe_MNChL": 0.315}, 0.021, "", 0.412),
    ("Armenia_EBA", {"CHG": 0.603, "Anatolia_N": 0.397}, 0.030, "EILNSW", 0.120),
    ("WHG", {"Switzerland_HG": 0.933, "EHG": 0.067}, 0.037, "", 0.435),
]
GRAPH_LEAVES = ["Mbuti", "Mota", "Ust_Ishim", "Kostenki14", "MA1", "WHG", "EHG", "Natufian", "Iran_N"]
# Fig. S4.11, read from the image; admixture nodes are those with two parents
GRAPH = """R Mbuti
R RR
RR Mota
RR non_African
non_African main_Eurasian
non_African n1n0
main_Eurasian Ust_Ishim
main_Eurasian Z
Z Z1
Z n3n0
Z1 Kostenki14
Z1 n1n1
n3n0 MA1
n3n0 W
n1n1 later_Eurasian
n1n1 n1n3
later_Eurasian YY
later_Eurasian WHG
n1n0 n1n2
n1n0 basal_Eurasian
n1n3 n1n4
n1n2 n1n4
n1n4 Natufian
W pY
YY pY
pY n2n0
n2n0 EHG
n2n0 Y
basal_Eurasian pIran_N
Y pIran_N
pIran_N Iran_N
"""
GRAPH_PUBLISHED = {("n1n3", "n1n4"): 0.47, ("n1n2", "n1n4"): 0.53, ("W", "pY"): 0.80, ("YY", "pY"): 0.20,
                   ("basal_Eurasian", "pIran_N"): 0.62, ("Y", "pIran_N"): 0.38}


def labels(path: Path) -> dict[str, str]:
    rows = list(csv.reader(path.open(encoding="utf-8"), delimiter="\t"))[1:]
    return {r[0]: r[1] for r in rows if "relative" not in r[1]}


class Release:
    """One AADR release: which genetic ID stands for each individual, and each group's samples."""

    def __init__(self, prefix: Path, anno: Path):
        self.prefix = prefix
        with open(f"{prefix}.ind", encoding="utf-8") as f:
            ind = [line.split() for line in f]
        self.groups: dict[str, list[str]] = defaultdict(list)
        for gid, _, grp in ind:
            self.groups[grp].append(gid)
        present = {r[0] for r in ind}
        self.by_individual: dict[str, list[str]] = defaultdict(list)
        with anno.open(encoding="utf-8", errors="replace") as f:
            rows = csv.reader(f, delimiter="\t")
            next(rows)
            for r in rows:
                if r[0] in present:
                    self.by_individual[r[2]].append(r[0])

    def genetic_id(self, individual: str) -> str | None:
        cands = self.by_individual.get(individual, [])
        exact = [c for c in cands if c.split(".")[0] == individual] or cands
        if not exact:
            return None
        return min(exact, key=lambda c: next((i for i, s in enumerate(PRIORITY) if c.endswith(s)), len(PRIORITY)))

    def subset(self, out: Path, by_id: dict[str, str], groups: dict[str, list[str]], keep: list[str] | None) -> dict:
        """Write `out` (PACKEDANCESTRYMAP) with these populations; their sizes and the IDs not found."""
        lines, missing, sizes = [], [], defaultdict(int)
        for ind, label in by_id.items():
            gid = self.genetic_id(ind)
            if gid is None:
                missing.append(f"{ind} ({label})")
                continue
            lines.append(f"{gid} {label}")
            sizes[label] += 1
        for label, grps in groups.items():
            for g in grps:
                for gid in self.groups.get(g, []):
                    lines.append(f"{gid} {label}")
                    sizes[label] += 1
        relabel = out.with_suffix(".relabel")
        relabel.write_text("\n".join(lines) + "\n")
        pops = keep or sorted(sizes)
        subprocess.run(["popmix", "convertf", "-i", str(self.prefix), "-o", str(out), "-of", "packedancestrymap",
                        "--relabel", str(relabel), "--populations", ",".join(pops)], check=True, capture_output=True)
        return {"sizes": {p: sizes[p] for p in pops}, "missing": missing}


def models() -> list[dict]:
    out = []
    for target, values in HAAK.items():
        for (name, right), (w, se) in zip([("WorldFoci", WF), ("8Ancient", A8), ("All", WF + A8)], values):
            # Table S10.5 gives a p for Corded Ware on World Foci 15 alone
            p = HAAK_S10_5[0][1] if (target, name) == ("Corded_Ware_LN", "WorldFoci") else None
            out.append({"paper": "Haak 2015", "data": "haak", "target": target, "left": ["Yamnaya", "Esperstedt_MN"],
                        "right": right, "right_name": name, "published": {"Yamnaya": w}, "published_se": se,
                        "published_p": p})
    for left, p in HAAK_S10_5[1:]:
        out.append({"paper": "Haak 2015", "data": "haak", "target": "Corded_Ware_LN", "left": left, "right": WF,
                    "right_name": "WorldFoci", "published": {}, "published_se": None, "published_p": p})
    for target, props, se, suffix, p in LAZ:
        out.append({"paper": "Lazaridis 2016", "data": "lazaridis", "target": target, "left": list(props),
                    "right": O8 + [LETTER[c] for c in suffix], "right_name": "O9" + suffix, "published": props,
                    "published_se": se, "published_p": p})
    return out


def popmix_qpadm(prefix: Path, m: dict) -> dict:
    r = subprocess.run(["popmix", "qpadm", "-i", str(prefix), "--target", m["target"], "--left", ",".join(m["left"]),
                        "--right", ",".join(m["right"]), "--f4-snps", "model", "--pseudohaploid", "admixtools2",
                        "--format", "json"], capture_output=True, text=True)
    if r.returncode != 0:
        return {"error": r.stderr.strip()[-300:]}
    d = json.loads(r.stdout)
    return {"weights": d["weights"], "se": d["se"], "p": d["p"], "n_snps": d["n_snps"]}


def table(ms: list[dict], ref: list[dict]) -> tuple[list[str], str]:
    rows, worst, within, n_cmp, same, n_p = [], 0.0, 0, 0, 0, 0
    for m, r in zip(ms, ref):
        ours = m["popmix"]
        src = m["left"][0]
        w, se = ours["weights"][src], ours["se"][src]
        diff = max([abs(ours["weights"][k] - r["weights"][k]) for k in m["left"]] + [abs(ours["p"] - r["p"])])
        worst = max(worst, diff)
        pub = m["published"].get(src)
        z = ""
        if pub is not None:
            zv = (w - pub) / math.sqrt(se ** 2 + m["published_se"] ** 2)
            n_cmp += 1
            within += abs(zv) <= 2
            z = f"{zv:+.1f}"
        pp = m["published_p"]
        if pp is not None:
            n_p += 1
            same += (pp > 0.05) == (ours["p"] > 0.05)
        others = f" (+ {', '.join(m['left'][1:])})"
        pub_s = f"{pub:.3f} ± {m['published_se']:.3f}" if pub is not None else ""
        rows.append(f"| {m['paper']} | {m['target']} | {src}{others} | {m['right_name']} | {pub_s} | "
                    f"{w:.3f} ± {se:.3f} | {z} | {'' if pp is None else f'{pp:.3g}'} | {ours['p']:.3g} | "
                    f"{ours['n_snps']:,} |")
    summary = (f"{within} of {n_cmp} published proportions within 2 combined SE; the published verdict (p above or "
               f"below 0.05) holds in {same} of {n_p}; popmix and admixtools2 differ by at most {worst:.1e} "
               f"(weights and p)")
    return rows, summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aadr", type=Path, required=True, help="directory of the v66.p1 HO and 1240K files")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ho = Release(args.aadr / "v66.p1_HO.aadr.patch.PUB", args.aadr / "v66.p1_HO.aadr.PUB.anno")
    haak = labels(HERE / "haak2015_labels.tsv")
    haak.update(dict.fromkeys(["I0022", "I0025", "I0026", "I0046", "I0048", "I0054", "I0056", "I0057", "I0100", "I0659", "I0795", "I0821"], "LBK_EN"))
    haak.update({i: i for i in ["Loschbour", "Kostenki14", "MA1", "Ust_Ishim"]})
    haak.update({f"NE{k}": "HungaryGamba_EN" for k in range(1, 8)})
    laz = labels(HERE / "lazaridis2016_labels.tsv")
    populations = {"haak": ho.subset(args.out / "haak", haak, MODERN, None),
                   "lazaridis": ho.subset(args.out / "lazaridis", laz, MODERN, None)}
    ms = models()
    for m in ms:
        m["popmix"] = popmix_qpadm(args.out / m["data"], m)
    (args.out / "models.json").write_text(json.dumps(ms, indent=1))
    subprocess.run(["Rscript", str(HERE / "admixtools2.R"), str(args.out / "models.json"),
                    str(args.out / "admixtools2.json")], check=True, capture_output=True)
    ref = json.loads((args.out / "admixtools2.json").read_text())
    rows, summary = table(ms, ref)

    full = Release(args.aadr / "v66.p1_1240K.aadr.patch.PUB", args.aadr / "v66.p1_1240K.aadr.PUB.anno")
    graph_ids = {i: lab for i, lab in laz.items() if lab in GRAPH_LEAVES} | {"mota": "Mota"}
    populations["graph"] = full.subset(args.out / "graph", graph_ids, {"Mbuti": ["Mbuti"]}, GRAPH_LEAVES)
    (args.out / "s4_11.graph").write_text(GRAPH)
    r = subprocess.run(["popmix", "qpgraph", "-i", str(args.out / "graph"), "--graph", str(args.out / "s4_11.graph"),
                        "--numstart", "10", "--format", "json"], capture_output=True, text=True, check=True)
    g = json.loads(r.stdout)
    rg = json.loads(subprocess.run(["Rscript", str(HERE / "graph.R"), str(args.out / "graph"),
                                    str(args.out / "s4_11.graph")], capture_output=True, text=True,
                                   check=True).stdout.strip().splitlines()[-1])
    admix = {(e["from"], e["to"]): e["weight"] for e in g["edges"] if e["type"] != "edge"}
    worst = max(g["f3"], key=lambda x: abs(x["z"]))

    report = ["# Published models rerun on AADR v66.p1", "", summary, "",
              "| Paper | Target | First source (+ others) | Right | Published | popmix | z | Published p | popmix p "
              "| SNPs |", "|---|---|---|---|---:|---:|---:|---:|---:|---:|", *rows, "",
              f"## Lazaridis 2016 Fig. S4.11 graph (1240K, {g['dof']} dof)", "",
              f"popmix score {g['score']:.4f}, admixtools2 {rg['score']:.4f}; worst f3 residual |z| "
              f"{abs(worst['z']):.2f} (f3({worst['pop1']}; {worst['pop2']}, {worst['pop3']})), admixtools2 "
              f"{rg['worst_z']:.2f}.", "", "| Admixture edge | Published (read from the figure) | popmix | admixtools2 |",
              "|---|---:|---:|---:|"]
    for (a, b), pub in GRAPH_PUBLISHED.items():
        report.append(f"| {a} → {b} | {pub:.2f} | {admix[(a, b)]:.3f} | {rg['admix'][f'{a}>{b}']:.3f} |")
    report += ["", "## Populations", "", "```", json.dumps(populations, indent=1), "```", ""]
    (args.out / "report.md").write_text("\n".join(report))
    print("\n".join(report))


if __name__ == "__main__":
    main()
