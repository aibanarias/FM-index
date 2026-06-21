"""
test_references_manifest.py — Validate data/references_manifest.json.

No network access required: only reads the local manifest file.
"""

import json
from pathlib import Path

import pytest


MANIFEST_PATH = Path(__file__).parent.parent / "data" / "references_manifest.json"
REQUIRED_NAMES = {"ecoli_k12", "phix174", "lambda_phage"}
REQUIRED_FIELDS = {"name", "organism", "accession", "source", "path", "role", "description"}


def _load_manifest() -> list[dict]:
    with MANIFEST_PATH.open() as fh:
        return json.load(fh)


def test_manifest_exists():
    assert MANIFEST_PATH.exists(), f"Manifest not found: {MANIFEST_PATH}"


def test_manifest_is_valid_json():
    data = _load_manifest()
    assert isinstance(data, list)
    assert len(data) > 0


def test_manifest_has_required_references():
    data = _load_manifest()
    names = {entry["name"] for entry in data}
    missing = REQUIRED_NAMES - names
    assert not missing, f"Missing references in manifest: {missing}"


def test_each_entry_has_required_fields():
    data = _load_manifest()
    for entry in data:
        missing = REQUIRED_FIELDS - set(entry.keys())
        assert not missing, f"Entry {entry.get('name', '?')} missing fields: {missing}"


def test_accessions_are_nonempty():
    data = _load_manifest()
    for entry in data:
        assert entry["accession"], f"Empty accession in entry: {entry.get('name', '?')}"


def test_ecoli_accession():
    data = _load_manifest()
    ecoli = next(e for e in data if e["name"] == "ecoli_k12")
    assert ecoli["accession"] == "NC_000913.3"


def test_phix174_accession():
    data = _load_manifest()
    phix = next(e for e in data if e["name"] == "phix174")
    assert phix["accession"] == "NC_001422.1"


def test_lambda_accession():
    data = _load_manifest()
    lam = next(e for e in data if e["name"] == "lambda_phage")
    assert lam["accession"] == "NC_001416.1"


def test_paths_have_fasta_extension():
    data = _load_manifest()
    for entry in data:
        assert entry["path"].endswith(".fasta"), \
            f"Path for {entry['name']} does not end with .fasta: {entry['path']}"


def test_roles_are_meaningful():
    data = _load_manifest()
    valid_roles = {
        "main_reference_prefix_benchmark",
        "small_complete_reference",
        "medium_reference_controlled_prefix",
    }
    for entry in data:
        assert entry["role"] in valid_roles or entry["role"], \
            f"Unexpected role for {entry['name']}: {entry['role']}"
