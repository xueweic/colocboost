import json
import os
from pathlib import Path
import subprocess
import sys

import yaml


def test_workflow_selects_original_rows_and_preserves_full_inventory():
    ci = Path(__file__).resolve().parents[1]
    groups = yaml.safe_load((ci / "runner-matrices.yml").read_text())
    for retry, sizes in [("false", (6, 8, 4, 11, 2)), ("true", (0, 8, 1, 1, 1))]:
        output = subprocess.check_output(
            [sys.executable, "-B", ci / "select_matrix.py"],
            env=dict(os.environ, RETRY_CI=retry), text=True,
        )
        rows = dict(line.split("=", 1) for line in output.splitlines())
        assert rows.pop("retry") == retry
        assert set(rows) == {"primary_linux", "primary_platform", "remaining_docker", "active_rhub", "linux_arm64"}
        if retry == "true":
            assert json.loads(rows["active_rhub"])[0]["environment_id"] == "valgrind"
            assert json.loads(rows["remaining_docker"])[0]["environment_id"] == "rlibro"
            assert json.loads(rows["linux_arm64"])[0]["architecture"] == "arm64"
            assert {r["environment_id"] for r in json.loads(rows["primary_platform"]) if r["unit_enabled"]} == {
                f"r-{version}-macos-{arch}" for version in ["release", "oldrel"] for arch in ["arm64", "x86-64"]
            }
        for (name, original), size in zip(groups.items(), sizes):
            chosen = json.loads(rows[name.replace("-", "_")])
            if retry == "true" and name == "primary-platform":
                original = [dict(r, unit_enabled=False) if "-windows-" in r["environment_id"] else r
                            for r in original]
            assert len(chosen) == size and all(row in original for row in chosen)
            if retry == "false":
                assert chosen == original
