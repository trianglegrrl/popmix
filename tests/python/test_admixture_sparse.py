"""ADMIXTURE's model on sparse and single samples (hardening/ancient_pool.py).

- Projection asks only for Q at a given P, one sample at a time, so one
  sample is enough; popmix asked for two ("1 samples and 350 SNPs: too few
  to fit") where ADMIXTURE -P projects it.
- A sample with no genotype at the SNPs used has no ancestry to estimate.
  ADMIXTURE stops and asks for it to be removed; popmix returned the Q it
  started from.
- A supervised fit started from random Q and P, and could end with the
  admixed samples in the wrong cluster: Papuans with French and Mbuti as
  references ended 57,000 log-likelihood units below ADMIXTURE's fit, from
  every seed. It is now also fit from the references' allele frequencies,
  and the better of the two is kept.
"""

from __future__ import annotations

import random
from pathlib import Path

import numpy as np
import pytest

import popmix as pm


def _data(tmp_path: Path) -> str:
    """300 SNPs: 10 samples of A, 10 of B (other frequencies), 5 of X and
    one of One drawn half from each, and one sample, Empty, with no
    genotype."""
    rng = random.Random(3)
    samples = [(f"A{i}", "A") for i in range(10)] + [(f"B{i}", "B") for i in range(10)] + \
        [(f"X{i}", "X") for i in range(5)] + [("O0", "One"), ("E0", "Empty")]
    snps, geno = [], []
    for k in range(300):
        pa, pb = rng.uniform(0.05, 0.95), rng.uniform(0.05, 0.95)
        row = [sum(rng.random() < f for _ in range(2)) for f in [pa] * 10 + [pb] * 10 + [(pa + pb) / 2] * 6]
        snps.append(f"rs{k}\t1\t{0.001 * k:.6f}\t{1000 + 100 * k}\tA\tG")
        geno.append("".join(map(str, row)) + "9")
    prefix = tmp_path / "three"
    Path(f"{prefix}.snp").write_text("\n".join(snps) + "\n", encoding="utf-8")
    Path(f"{prefix}.geno").write_text("\n".join(geno) + "\n", encoding="utf-8")
    Path(f"{prefix}.ind").write_text("".join(f"{s}\tU\t{p}\n" for s, p in samples), encoding="utf-8")
    return str(prefix)


def test_one_sample_is_projected(tmp_path):
    prefix = _data(tmp_path)
    fit = pm.admixture(prefix, 2, ["A", "B"])
    together = pm.admixture(prefix, 2, ["X", "One"], fixed_p=np.asarray(fit.P), snps=fit.snps, tolerance=1e-10)
    alone = pm.admixture(prefix, 2, ["One"], fixed_p=np.asarray(fit.P), snps=fit.snps, tolerance=1e-10)
    # each sample's Q is its own maximum at the P given
    np.testing.assert_allclose(alone.q_matrix(), together.q_matrix()[5:], atol=1e-6)


def test_a_sample_without_genotypes_is_refused(tmp_path):
    with pytest.raises(pm.InputError, match=r"1 sample has no genotype at any of the 300 SNPs used, so its ancestry "
                                            r"cannot be estimated \(leave it out\): E0$"):
        pm.admixture(_data(tmp_path), 2, ["A", "B", "Empty"])


def test_a_supervised_fit_is_at_least_as_likely_as_its_references_frequencies(tmp_path):
    prefix = _data(tmp_path)
    fit = pm.admixture(prefix, 2, ["A", "B", "X"], supervised=["A", "B"])
    # the references' own allele frequencies as P (of the allele the codes do not count), X half of each
    geno = pm.read_genotypes(prefix, populations=["A", "B", "X"]).to_numpy()
    p = np.clip(np.column_stack([1 - geno[:, :10].mean(axis=1) / 2, 1 - geno[:, 10:20].mean(axis=1) / 2]), 1e-5,
                1 - 1e-5)
    q = np.array([[1 - 1e-5, 1e-5]] * 10 + [[1e-5, 1 - 1e-5]] * 10 + [[0.5, 0.5]] * 5)
    assert fit.loglik >= pm.admixture_loglik(prefix, q, p, ["A", "B", "X"])
