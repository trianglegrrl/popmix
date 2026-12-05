"""A decay fit no better than a constant is no date (hardening/sweep_rolloff.py).

On hardening/ancient_pool.py's pool rolloff009 reported 1668 generations
on 96 bins of noise, its fit 1.4% better than a constant, where ROLLOFF's
nls finds no fit. Its LD decays and its decay is inside the search, so
neither of the other no-date warnings applies. An F test of the fit
against a constant tells noise (p 0.1 to 0.9 on populations drawn at
random) from admixture (5e-80 for ASW from YRI and CEU); popmix warns when
p is above 0.05. Admixture simulated 50 generations ago is dated near 50,
with no warning.
"""

from __future__ import annotations

import math
import random
import re
import warnings
from pathlib import Path

import popmix as pm


def caught(f) -> list[str]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f()
    return [str(x.message) for x in w if issubclass(x.category, pm.PopmixWarning)]


def _noise(tmp_path: Path) -> str:
    """Three chromosomes of 300 SNPs 0.05 cM apart; source A fixed for one
    allele, B for the other, 20 admixed samples at random: no ancestry LD."""
    rng = random.Random(4)
    samples = [(f"A{i}", "SourceA") for i in range(10)] + [(f"B{i}", "SourceB") for i in range(10)] + \
        [(f"X{i}", "Admixed") for i in range(20)]
    snps, geno = [], []
    for chrom in range(1, 4):
        for k in range(300):
            snps.append(f"rs{chrom}_{k}\t{chrom}\t{0.0005 * k:.6f}\t{1 + 50_000 * k}\tA\tG")
            geno.append("2" * 10 + "0" * 10 + "".join(rng.choice("012") for _ in range(20)))
    prefix = tmp_path / "noise"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def _flat(tool: str, f: str, p: str, bins: int) -> re.Pattern[str]:
    return re.compile(rf"{tool}: the decay fits the LD curve no better than a constant does \(F = {f}, p = {p} "
                      rf"over {bins} bins\), so the curve shows no admixture LD to date: the [0-9.]+ generations "
                      r"reported is not a date")


def test_rolloff_on_noise_warns_its_fit_is_not_a_date(tmp_path):
    messages = caught(lambda: pm.rolloff(_noise(tmp_path), "Admixed", ["SourceA", "SourceB"], maxdis=0.1,
                                         chithresh=0.0))
    assert [m for m in messages if _flat("ROLLOFF", "0.63", "0.54", 191).fullmatch(m)] == \
        [m for m in messages if "not a date" in m]
    assert len([m for m in messages if "not a date" in m]) == 1


def test_dates_on_noise_warns_its_fit_is_not_a_date(tmp_path):
    messages = caught(lambda: pm.dates(_noise(tmp_path), "Admixed", ["SourceA", "SourceB"], max_distance_cm=10.0,
                                       jackknife=False))
    assert [m for m in messages if _flat("DATES", "0.51", "0.60", 96).fullmatch(m)] == \
        [m for m in messages if "not a date" in m]
    assert len([m for m in messages if "not a date" in m]) == 1


def _admixed(tmp_path: Path) -> str:
    """Admixture 50 generations ago: two sources of 20 samples with allele
    frequencies drawn uniformly at 3 x 600 SNPs 0.05 cM apart; each of 20
    admixed samples' haplotypes a mosaic of the two ancestries 1:1,
    switching at rate 50 per Morgan, its alleles drawn at its ancestry's
    frequency."""
    rng = random.Random(1)
    n_source, n_admixed, n_snps, step_cm, t = 20, 20, 600, 0.05, 50.0
    samples = [(f"A{i}", "SourceA") for i in range(n_source)] + [(f"B{i}", "SourceB") for i in range(n_source)] + \
        [(f"X{i}", "Admixed") for i in range(n_admixed)]
    switch = 1 - math.exp(-t * step_cm / 100)
    snps, geno = [], []
    for chrom in range(1, 4):
        freq = [(rng.random(), rng.random()) for _ in range(n_snps)]
        ancestry = [[rng.random() < 0.5 for _ in range(2 * n_admixed)]]
        for _ in range(1, n_snps):
            ancestry.append([(rng.random() < 0.5) if rng.random() < switch else a for a in ancestry[-1]])
        for k, (pa, pb) in enumerate(freq):
            snps.append(f"rs{chrom}_{k}\t{chrom}\t{step_cm / 100 * k:.6f}\t{1 + 50_000 * k}\tA\tG")

            def allele(p: float) -> int:
                return int(rng.random() < p)

            row = [allele(pa) + allele(pa) for _ in range(n_source)] + \
                [allele(pb) + allele(pb) for _ in range(n_source)] + \
                [allele(pa if ancestry[k][2 * i] else pb) + allele(pa if ancestry[k][2 * i + 1] else pb)
                 for i in range(n_admixed)]
            geno.append("".join(map(str, row)))
    prefix = tmp_path / "admixed"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def test_rolloff_dates_simulated_admixture_without_warning(tmp_path):
    result = []
    messages = caught(lambda: result.append(pm.rolloff(_admixed(tmp_path), "Admixed", ["SourceA", "SourceB"],
                                                       maxdis=0.1, chithresh=0.0)))
    assert [m for m in messages if "not a date" in m] == []
    assert 40 < result[0].decay < 60


def test_dates_dates_simulated_admixture_without_warning(tmp_path):
    result = []
    messages = caught(lambda: result.append(pm.dates(_admixed(tmp_path), "Admixed", ["SourceA", "SourceB"],
                                                     max_distance_cm=10.0, jackknife=False)))
    assert [m for m in messages if "not a date" in m] == []
    assert 40 < result[0].fit.decay_rate < 60
