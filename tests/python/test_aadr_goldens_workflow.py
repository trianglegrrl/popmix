"""The weekly AADR golden workflow fetches the Zenodo subset and runs the
goldens on it (TASKS.md K2)."""

from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = ROOT / ".github/workflows/aadr-goldens.yml"


@pytest.fixture(scope="module")
def workflow() -> dict:
    return yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def steps(workflow: dict) -> list[dict]:
    return workflow["jobs"]["goldens"]["steps"]


def _run(steps: list[dict]) -> str:
    return "\n".join(s.get("run", "") for s in steps)


def test_runs_weekly_and_by_hand_only(workflow: dict) -> None:
    on = workflow.get("on", workflow.get(True))  # YAML 1.1 reads `on` as True
    assert set(on) == {"schedule", "workflow_dispatch"}


def test_the_schedule_is_once_a_week(workflow: dict) -> None:
    on = workflow.get("on", workflow.get(True))
    minute, hour, day, month, weekday = on["schedule"][0]["cron"].split()
    assert (day, month, weekday.isdigit()) == ("*", "*", True)


def test_fetches_the_subset_with_the_archive_script(steps: list[dict]) -> None:
    assert "tests/golden/aadr/archive_aadr_v66p1.py fetch" in _run(steps)


def test_caches_the_subset_keyed_on_the_archive_script(steps: list[dict]) -> None:
    cache = [s for s in steps if s.get("uses", "").startswith("actions/cache")]
    assert "hashFiles('tests/golden/aadr/archive_aadr_v66p1.py')" in cache[0]["with"]["key"]


def test_runs_the_golden_tests(steps: list[dict]) -> None:
    assert "pytest tests/golden --run-slow" in _run(steps)


def test_reads_the_subset_where_the_goldens_look(workflow: dict) -> None:
    assert workflow["env"]["POPMIX_REFERENCE_CACHE"] == "${{ github.workspace }}/.references"


ADMIXTOOLS_COMMIT = "b10ddcfdf43792125052c8bc8b8a96cf5335eb56"  # DReichLab/AdmixTools v8.0.2
BUILD = ROOT / ".github/scripts/build-convertf.sh"


def test_builds_admixtools_8_convertf_from_the_pinned_commit() -> None:
    script = BUILD.read_text(encoding="utf-8")
    assert ADMIXTOOLS_COMMIT in script
    assert "make convertf" in script


def test_the_convertf_build_runs_before_the_goldens(steps: list[dict]) -> None:
    runs = [s.get("run", "") for s in steps]
    build = next(i for i, r in enumerate(runs) if "build-convertf.sh" in r)
    goldens = next(i for i, r in enumerate(runs) if "pytest tests/golden" in r)
    assert build < goldens


def test_the_goldens_find_the_built_convertf(workflow: dict) -> None:
    assert workflow["env"]["POPMIX_CONVERTF"] == "${{ github.workspace }}/.references/admixtools-8.0.2/convertf"


def test_caches_convertf_keyed_on_the_build_script(steps: list[dict]) -> None:
    keys = [s["with"]["key"] for s in steps if s.get("uses", "").startswith("actions/cache")]
    assert "admixtools-8.0.2-${{ runner.os }}-${{ hashFiles('.github/scripts/build-convertf.sh') }}" in keys
