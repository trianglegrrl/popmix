"""The family data are what build_family.py makes from AADR v66.p1.

tests/golden/dates/build_family.py simulates the admixed samples with a
fixed seed; rerun into a temporary directory, it must write byte-identical
files, with the checksums family_truth.json records for the files in the
repository.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import pytest

from .reference_paths import cache, missing

DATES = Path(__file__).parent / "dates"


def md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def differences(ours: object, shipped: object, where: str = "") -> list[str]:
    """Where two JSON values differ: floats to 1e-12 relative, the rest exactly."""
    if isinstance(ours, float) and isinstance(shipped, float):
        return [] if math.isclose(ours, shipped, rel_tol=1e-12) else [where]
    if isinstance(ours, dict) and isinstance(shipped, dict):
        if ours.keys() != shipped.keys():
            return [where]
        return [d for k in ours for d in differences(ours[k], shipped[k], f"{where}.{k}")]
    if isinstance(ours, list) and isinstance(shipped, list):
        if len(ours) != len(shipped):
            return [where]
        return [d for i, (a, b) in enumerate(zip(ours, shipped)) for d in differences(a, b, f"{where}[{i}]")]
    return [] if ours == shipped else [where]


@pytest.mark.slow
def test_build_is_reproducible(tmp_path):
    if missing(cache() / "aadr_v66p1" / "aadr_v66p1.geno"):
        pytest.skip("AADR v66.p1 subset not built (tests/golden/aadr/build_aadr_v66p1.py)")
    spec = importlib.util.spec_from_file_location("build_family", DATES / "build_family.py")
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)
    if not Path(build.CONVERTF).exists():
        pytest.skip("AdmixTools 8 convertf not installed (POPMIX_CONVERTF)")
    build.main(tmp_path)
    ours = json.loads((tmp_path / "family_truth.json").read_text(encoding="utf-8"))
    shipped = json.loads((DATES / "family_truth.json").read_text(encoding="utf-8"))
    # the numpy that built it is recorded; the files do not depend on it
    # (numpy 1.26.4 built them, 2.0.2 rebuilds them byte for byte)
    ours["simulation"].pop("numpy")
    shipped["simulation"].pop("numpy")
    # the files must match byte for byte; the tract summaries are sums of
    # floats, whose last digit varies with the numpy and the maths library
    assert ours["outputs"] == shipped["outputs"]
    assert differences(ours, shipped) == []
    for ext in ("geno", "snp", "ind"):
        assert md5(DATES / f"family_chr20_22.{ext}") == shipped["outputs"][f"family_chr20_22.{ext}"]
