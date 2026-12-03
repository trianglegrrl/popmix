"""FST of a pair, whatever other populations there are (DEVIATIONS.md ADMIXTOOLS2-0010).

admixtools2 fst() given several populations leaves out of every pair's
jackknife each block in which any pair's FST is undefined, so a pair's FST
depends on the others (up to 40% on ancient samples in the Q3 sweep).
popmix leaves out only that pair's undefined blocks, as admixtools2 does
for a pair read alone; compat="admixtools2-2.0.10" reproduces the joint
behaviour. The references (tests/golden/admixtools2/v2.0.10/fst_joint.json,
generate_fst_joint.R) hold both, on AADR v66.p1.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

import popmix as pm

REF = json.loads((Path(__file__).parent / "admixtools2" / "v2.0.10" / "fst_joint.json").read_text(encoding="utf-8"))
AADR = Path(os.environ.get("POPMIX_REFERENCE_CACHE", Path.home() / ".cache/popmix-references")) / "aadr_v66p1" \
    / "aadr_v66p1"
F_RTOL, F_ATOL, SE_RTOL = 1e-10, 1e-15, 1e-6

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not Path(f"{AADR}.geno").exists(), reason=f"AADR v66.p1 build not available: {AADR}"),
]


@pytest.fixture(scope="module")
def f2():
    p = REF["params"]
    return pm.extract_f2(str(AADR), REF["pops"], block_size=p["blgsize"], maxmiss=p["maxmiss"], minmaf=p["minmaf"],
                         maxmaf=p["maxmaf"], transitions=p["transitions"], transversions=p["transversions"],
                         auto_only=p["auto_only"], poly_only=p["poly_only"] == "f2", pseudohaploid="admixtools2")


def check(got: dict, want: dict) -> None:
    assert got["est"] == pytest.approx(want["est"], rel=F_RTOL, abs=F_ATOL)
    assert got["se"] == pytest.approx(want["se"], rel=SE_RTOL)


def test_the_reference_has_pairs_whose_fst_depends_on_the_others():
    joint = {(r["pop1"], r["pop2"]): r["est"] for r in REF["joint"]}
    differ = [r for r in REF["one_pair"] if abs(r["est"] - joint[(r["pop1"], r["pop2"])]) > 1e-6 * abs(r["est"])]
    assert len(differ) >= 3


@pytest.mark.parametrize("row", REF["one_pair"], ids=lambda r: f"{r['pop1']}-{r['pop2']}")
def test_fst_is_the_pair_s_own_as_admixtools2_computes_a_pair_alone(f2, row):
    check(f2.fst(row["pop1"], row["pop2"]), row)


@pytest.mark.parametrize("row", REF["joint"], ids=lambda r: f"{r['pop1']}-{r['pop2']}")
def test_compat_reproduces_fst_given_every_population(f2, row):
    check(f2.fst(row["pop1"], row["pop2"], compat="admixtools2-2.0.10"), row)

