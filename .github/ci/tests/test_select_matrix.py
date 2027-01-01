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


def test_size_retry_only_rechecks_three_platform_packages():
    ci = Path(__file__).resolve().parents[1]
    rows = subprocess.check_output(
        [sys.executable, "-B", ci / "select_matrix.py"],
        env=dict(os.environ, RETRY_CI="true", OLDREL_SIZE_RETRY="true"), text=True,
    )
    groups = dict(line.split("=", 1) for line in rows.splitlines())
    assert groups.pop("retry") == "true"
    platform = json.loads(groups.pop("primary_platform"))
    assert [row["environment_id"] for row in platform] == [
        "r-oldrel-windows-x86-64", "r-oldrel-macos-arm64", "r-oldrel-macos-x86-64",
    ]
    assert all(row["unit_enabled"] is False for row in platform)
    assert all(json.loads(v) == [] for v in groups.values())


def test_arm_nosuggests_retry_only_selects_oldrel_arm_package():
    ci = Path(__file__).resolve().parents[1]
    raw = subprocess.check_output(
        [sys.executable, "-B", ci / "select_matrix.py"],
        env=dict(os.environ, RETRY_CI="true", OLDREL_SIZE_RETRY="true", ARM_NOSUGGESTS="true"),
        text=True,
    )
    groups = dict(line.split("=", 1) for line in raw.splitlines())
    assert groups.pop("retry") == "true"
    rows = json.loads(groups.pop("primary_platform"))
    assert [(r["environment_id"], r["unit_enabled"]) for r in rows] == [("r-oldrel-macos-arm64", False)]
    assert all(json.loads(v) == [] for v in groups.values())
