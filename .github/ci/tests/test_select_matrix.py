import json
import os
from pathlib import Path
import subprocess
import sys

import yaml


def test_workflow_selects_original_rows_and_preserves_full_inventory():
    ci = Path(__file__).resolve().parents[1]
    groups = yaml.safe_load((ci / "runner-matrices.yml").read_text())
    for retry, sizes in [("false", (6, 8, 4)), ("true", (1, 4, 3))]:
        output = subprocess.check_output(
            [sys.executable, "-B", ci / "select_matrix.py"],
            env=dict(os.environ, RETRY_CI=retry), text=True,
        )
        rows = dict(line.split("=", 1) for line in output.splitlines())
        assert set(rows) == {"primary_linux", "primary_platform", "remaining_docker"}
        for (name, original), size in zip(groups.items(), sizes):
            chosen = json.loads(rows[name.replace("-", "_")])
            assert len(chosen) == size and all(row in original for row in chosen)
            if retry == "false":
                assert chosen == original
