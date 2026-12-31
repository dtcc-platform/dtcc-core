"""Static hygiene checks for curated public demos."""

import re
from collections import Counter
from pathlib import Path

from tests.demos.demo_inventory import (
    DATASET_DEMOS,
    DTCC_DEMO_DISPOSITION,
    MIGRATED_FROM_DTCC,
    NO_DEMO_REASONS,
    REPLACED_BY,
    RETIRED_DEMOS,
    TABLE_DEMO_MAPPING,
    WORKFLOW_DEMOS,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DEMO_DIR = REPO_ROOT / "demos"

FORBIDDEN_PATTERNS = (
    "from __future__ import annotations",
    "from pathlib import Path",
    "import pathlib",
    "import os",
    "import tempfile",
    "import sys",
    "argparse",
    "MPLCONFIGDIR",
    "MPLBACKEND",
    "os.environ",
    "mkdir",
    "publish",
    "upload",
    "DTCC_UPLOAD",
    "dataset_key",
    "importlib.util",
    "spec_from_file_location",
)


def test_design_document_exists_and_demo_catalog_references_it():
    design = REPO_ROOT / "DESIGN.md"
    catalog = REPO_ROOT / "docs" / "datasets" / "demo-catalog.md"

    assert design.is_file()
    assert catalog.is_file()
    references = catalog.read_text(encoding="utf-8")
    assert "DESIGN.md" in references
    assert "../../demos/README.md" in references


def test_demo_catalog_matches_inventory():
    catalog = (DEMO_DIR / "README.md").read_text(encoding="utf-8")
    for heading, inventory in (
        ("Dataset examples", DATASET_DEMOS),
        ("Workflow examples", WORKFLOW_DEMOS),
    ):
        _, section_heading, remainder = catalog.partition(f"\n## {heading}\n")
        assert section_heading, f"Missing demo catalog section {heading!r}"
        section = remainder.partition("\n## ")[0]
        targets = re.findall(r"^\|\s*\[[^]]+\]\(([^)]+)\)\s*\|", section, re.MULTILINE)
        assert Counter(targets) == Counter(inventory), heading


def test_legacy_table_case_entry_points_are_removed():
    legacy_demos = sorted(DEMO_DIR.glob("*table*case*.py"))
    legacy_scripts = sorted((REPO_ROOT / "scripts").glob("**/table_cases/**/*.py"))

    assert legacy_demos == []
    assert legacy_scripts == []


def test_every_demo_is_intentionally_classified():
    actual = {path.name for path in DEMO_DIR.glob("*.py") if path.name != "__init__.py"}

    assert actual == set(DATASET_DEMOS) | set(WORKFLOW_DEMOS)
    assert all(name.startswith("dataset_") for name in DATASET_DEMOS)
    assert not any(name.startswith("dataset_") for name in WORKFLOW_DEMOS)


def test_demos_are_small_and_boring():
    for demo_name in DATASET_DEMOS + WORKFLOW_DEMOS:
        path = DEMO_DIR / demo_name
        text = path.read_text(encoding="utf-8")
        lines = text.splitlines()

        assert "import dtcc_core as dtcc" in lines, demo_name
        extra_imports = [
            line
            for line in lines
            if line.startswith("import ") or line.startswith("from ")
            if line != "import dtcc_core as dtcc"
            and not (
                demo_name in WORKFLOW_DEMOS
                and line == "from shapely.geometry import box"
            )
            and not (
                demo_name == "weather_history_comparison.py"
                and line == "import matplotlib.pyplot as plt"
            )
            and not (
                demo_name == "dataset_weather_forecast.py"
                and line == "from datetime import UTC, datetime, timedelta"
            )
        ]
        assert extra_imports == [], f"{demo_name} has extra imports: {extra_imports}"
        assert len(lines) <= 40, f"{demo_name} should stay readable in under a minute"

        for pattern in FORBIDDEN_PATTERNS:
            assert pattern not in text, (
                f"{demo_name} contains forbidden pattern {pattern!r}"
            )


def test_table_demo_mapping_is_complete_and_points_to_real_files():
    mapped = set(TABLE_DEMO_MAPPING)
    explained = set(NO_DEMO_REASONS)

    assert mapped.isdisjoint(explained)
    assert mapped | explained

    for dataset_id, demo_path in TABLE_DEMO_MAPPING.items():
        path = REPO_ROOT / demo_path
        assert path.is_file(), f"{dataset_id} maps to missing demo {demo_path}"
        assert path.name in DATASET_DEMOS

    for dataset_id, reason in NO_DEMO_REASONS.items():
        assert reason.strip(), f"{dataset_id} needs an explicit no-demo reason"


def test_full_retired_inventory_is_classified():
    """Every retired ``dtcc`` demo has exactly one disposition, and every
    disposition points at a real replacement or a written reason."""
    valid = {"migrated", "replaced", "retired"}

    for old_name, disposition in DTCC_DEMO_DISPOSITION.items():
        assert disposition in valid, (
            f"{old_name} has unknown disposition {disposition!r}"
        )

    migrated = {n for n, d in DTCC_DEMO_DISPOSITION.items() if d == "migrated"}
    replaced = {n for n, d in DTCC_DEMO_DISPOSITION.items() if d == "replaced"}
    retired = {n for n, d in DTCC_DEMO_DISPOSITION.items() if d == "retired"}

    assert set(MIGRATED_FROM_DTCC) == migrated
    assert set(REPLACED_BY) == replaced
    assert set(RETIRED_DEMOS) == retired

    for old_name, new_path in MIGRATED_FROM_DTCC.items():
        path = REPO_ROOT / new_path
        assert path.is_file(), f"{old_name} migrated to missing {new_path}"
        assert path.name in WORKFLOW_DEMOS, f"{new_path} not listed in WORKFLOW_DEMOS"

    for old_name, new_path in REPLACED_BY.items():
        if not new_path:
            continue
        path = REPO_ROOT / new_path
        assert path.is_file(), f"{old_name} replaced by missing {new_path}"
        assert path.name in DATASET_DEMOS, f"{new_path} not listed in DATASET_DEMOS"

    for old_name, reason in RETIRED_DEMOS.items():
        assert reason.strip(), f"Retired demo {old_name} needs an explicit reason"
