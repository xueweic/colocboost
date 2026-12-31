"""Select complete jobs for this fork, with an explicit, separate repair run."""

import json
import os
from pathlib import Path

import yaml


RETRY = {
    "primary-linux": set(),
    "primary-platform": {
        "r-devel-windows-x86-64", "r-release-windows-x86-64", "r-oldrel-windows-x86-64",
        "r-release-macos-arm64", "r-oldrel-macos-arm64", "m1mac",
        "r-release-macos-x86-64", "r-oldrel-macos-x86-64",
    },
    "remaining-docker": {"rlibro"},
    "active-rhub": {"valgrind"},
    "linux-arm64": {"arm64"},
}


def select(retry):
    matrices = yaml.safe_load(Path(__file__).with_name("runner-matrices.yml").read_text())
    if set(matrices) != set(RETRY):
        raise ValueError("inconsistent runner groups")
    for group, rows in matrices.items():
        if retry:
            key = "architecture" if group == "linux-arm64" else "environment_id"
            rows = [row for row in rows if row[key] in RETRY[group]]
            if group == "primary-platform":
                for row in rows:
                    if "-windows-" in row[key]:
                        row["unit_enabled"] = False  # Passed in run 52990411859.
            if len(rows) != len(RETRY[group]) or {row[key] for row in rows} != RETRY[group]:
                raise ValueError(f"incomplete retry inventory in {group}")
        yield group.replace("-", "_"), rows


if __name__ == "__main__":
    retry = os.environ["RETRY_CI"]
    if retry not in ("true", "false"):
        raise ValueError("expected a boolean retry selector")
    print(f"retry={retry}")
    for key, matrix in select(retry == "true"):
        print(f"{key}={json.dumps(matrix, separators=(',', ':'))}")
