"""A release tag sets the version the wheels carry (TASKS.md K8).

`v1.0.0` must match the version in Cargo.toml and pyproject.toml; a test tag
`v1.0.0rc1` builds 1.0.0rc1 (Cargo `1.0.0-rc.1`), which goes to TestPyPI
only. Any other ref (a branch, run by hand) builds the version as it is.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / ".github/scripts/set-version.py"
# the version the files hold now, and one past it
VERSION = re.search(r'(?m)^version = "([^"]+)"', (ROOT / "Cargo.toml").read_text(encoding="utf-8")).group(1)
NEXT = ".".join([*VERSION.split(".")[:2], str(int(VERSION.split(".")[2]) + 1)])
FILES = ["Cargo.toml", "pyproject.toml", "crates/popmix-python/Cargo.toml", "crates/popmix-io/Cargo.toml"]


def copy(tmp_path: Path) -> Path:
    for name in FILES:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / name, tmp_path / name)
    return tmp_path


def run(ref: str, root: Path) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), ref, str(root)], capture_output=True, text=True)


def test_a_final_tag_matching_the_version_changes_nothing(tmp_path):
    root = copy(tmp_path)
    assert run(f"v{VERSION}", root).returncode == 0
    assert [(root / f).read_text(encoding="utf-8") for f in FILES] == [(ROOT / f).read_text(encoding="utf-8") for f in FILES]


def test_a_branch_changes_nothing(tmp_path):
    root = copy(tmp_path)
    assert run("main", root).returncode == 0
    assert (root / "pyproject.toml").read_text(encoding="utf-8") == (ROOT / "pyproject.toml").read_text(encoding="utf-8")


def test_a_test_tag_sets_the_python_version(tmp_path):
    root = copy(tmp_path)
    run(f"v{VERSION}rc1", root)
    assert f'version = "{VERSION}rc1"' in (root / "pyproject.toml").read_text(encoding="utf-8")


def test_a_test_tag_sets_the_workspace_version(tmp_path):
    root = copy(tmp_path)
    run(f"v{VERSION}rc1", root)
    assert f'version = "{VERSION}-rc.1"' in (root / "Cargo.toml").read_text(encoding="utf-8")


def test_a_test_tag_moves_the_pinned_path_dependencies(tmp_path):
    root = copy(tmp_path)
    run(f"v{VERSION}rc2", root)
    for name in ("crates/popmix-python/Cargo.toml", "crates/popmix-io/Cargo.toml"):
        text = (root / name).read_text(encoding="utf-8")
        assert f'version = "={VERSION}-rc.2"' in text, name
        assert f'version = "={VERSION}"' not in text, name


def test_a_tag_for_another_version_is_refused(tmp_path):
    out = run(f"v{NEXT}", copy(tmp_path))
    assert out.returncode != 0
    assert VERSION in out.stderr


def test_a_tag_of_another_shape_is_refused(tmp_path):
    assert run(f"v{VERSION}-beta", copy(tmp_path)).returncode != 0


def test_prints_the_python_version_it_builds(tmp_path):
    assert run(f"v{VERSION}rc3", copy(tmp_path)).stdout.strip() == f"{VERSION}rc3"
