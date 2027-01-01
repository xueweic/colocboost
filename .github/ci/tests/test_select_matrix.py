import json
import os
from pathlib import Path
import subprocess
import sys

import yaml


def test_workflow_selects_original_rows_and_preserves_full_inventory():
    ci = Path(__file__).resolve().parents[1]
    groups = yaml.safe_load((ci / "runner-matrices.yml").read_text())
    for retry, sizes in [("false", (6, 8, 4, 11, 2)), ("true", (0, 5, 0, 1, 2))]:
        output = subprocess.check_output(
            [sys.executable, "-B", ci / "select_matrix.py"],
            env=dict(os.environ, RETRY_CI=retry), text=True,
        )
        rows = dict(line.split("=", 1) for line in output.splitlines())
        assert rows.pop("retry") == retry
        assert set(rows) == {"primary_linux", "primary_platform", "remaining_docker", "active_rhub", "linux_arm64"}
        if retry == "true":
            assert json.loads(rows["active_rhub"])[0]["environment_id"] == "valgrind"
            assert json.loads(rows["remaining_docker"]) == []
            assert json.loads(rows["linux_arm64"]) == groups["linux-arm64"]
            assert "m1mac" in {r["environment_id"] for r in json.loads(rows["primary_platform"])}
            assert {r["environment_id"] for r in json.loads(rows["primary_platform"]) if r["unit_enabled"]} == {
                f"r-{version}-macos-{arch}" for version in ["release", "oldrel"] for arch in ["arm64", "x86-64"]
            }
        for (name, original), size in zip(groups.items(), sizes):
            chosen = json.loads(rows[name.replace("-", "_")])
            assert len(chosen) == size and all(row in original for row in chosen)
            if retry == "false":
                assert chosen == original


def test_light_retry_uses_only_the_existing_m1mac_row():
    ci = Path(__file__).resolve().parents[1]
    output = subprocess.check_output(
        [sys.executable, "-B", ci / "select_matrix.py"],
        env=dict(os.environ, RETRY_CI="true", LIGHT_RETRY="true"), text=True,
    )
    rows = dict(line.split("=", 1) for line in output.splitlines())
    assert rows.pop("retry") == "true"
    platforms = yaml.safe_load((ci / "runner-matrices.yml").read_text())["primary-platform"]
    assert json.loads(rows.pop("primary_platform")) == [
        next(row for row in platforms if row["environment_id"] == "m1mac")
    ]
    assert all(json.loads(group) == [] for group in rows.values())


def test_failed_only_uses_original_rows_including_unit_suites():
    ci = Path(__file__).resolve().parents[1]
    groups = yaml.safe_load((ci / "runner-matrices.yml").read_text())
    for valgrind in ("true", "false"):
        raw = subprocess.check_output(
            [sys.executable, "-B", ci / "select_matrix.py"],
            env=dict(os.environ, RETRY_CI="true", FAILED_ONLY="true", RETRY_VALGRIND=valgrind),
            text=True,
        )
        rows = dict(line.split("=", 1) for line in raw.splitlines())
        assert rows.pop("retry") == "true"
        expected = {"primary-platform": {"m1mac", "r-release-macos-arm64"},
                    "remaining-docker": {"blis"},
                    "active-rhub": {"valgrind"} if valgrind == "true" else set()}
        for key, original in groups.items():
            selected = json.loads(rows.pop(key.replace("-", "_")))
            assert all(row in original for row in selected)
            assert {row["environment_id"] for row in selected} == expected.get(key, set())
        assert not rows
