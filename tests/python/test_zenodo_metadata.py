""".zenodo.json: what Zenodo archives each GitHub release with.

Zenodo read CITATION.cff for v1.0.0 and failed ("Citation metadata load
failed"), so no DOI was minted. With a .zenodo.json at the tag, Zenodo
takes the record from it instead (its GitHub integration documentation);
CITATION.cff stays for GitHub's "Cite this repository".
"""

from __future__ import annotations

import json
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
CITATION = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
ZENODO = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))


def test_the_record_is_software_titled_as_cited():
    assert ZENODO["upload_type"] == "software"
    assert ZENODO["title"] == CITATION["title"]
    assert ZENODO["description"] == CITATION["abstract"]
    assert ZENODO["keywords"] == CITATION["keywords"]


def test_the_creator_is_the_cited_author_with_her_orcid():
    author = CITATION["authors"][0]
    assert ZENODO["creators"] == [{
        "name": f"{author['family-names']}, {author['given-names']}",
        "orcid": author["orcid"].removeprefix("https://orcid.org/"),
    }]


def test_the_licence_is_one_zenodo_licence_id():
    assert ZENODO["license"] == "mit"


def test_the_version_is_left_to_the_release_tag():
    assert "version" not in ZENODO


def test_the_record_points_at_the_repository():
    assert ZENODO["related_identifiers"] == [{
        "identifier": CITATION["repository-code"],
        "relation": "isSupplementTo",
        "resource_type": "software",
        "scheme": "url",
    }]
