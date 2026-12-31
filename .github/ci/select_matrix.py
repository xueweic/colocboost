"""Select complete jobs for this fork, with an explicit, separate repair run."""

import json
import os
from pathlib import Path

import yaml


RETRY = {
    "primary-linux": {"r-release-linux-x86-64"},
    "primary-platform": {"r-oldrel-macos-x86-64", "r-release-macos-arm64", "m1mac",
                         "r-release-macos-x86-64"},
    "remaining-docker": {"blis", "noomp", "rlibro"},
}


def select(retry):
    matrices = yaml.safe_load(Path(__file__).with_name("runner-matrices.yml").read_text())
    if set(matrices) != set(RETRY):
        raise ValueError("inconsistent runner groups")
    for group, rows in matrices.items():
        if retry:
            rows = [row for row in rows if row["environment_id"] in RETRY[group]]
            if {row["environment_id"] for row in rows} != RETRY[group]:
                raise ValueError(f"incomplete retry inventory in {group}")
        yield group.replace("-", "_"), rows


if __name__ == "__main__":
    retry = os.environ["RETRY_CI"]
    if retry not in ("true", "false"):
        raise ValueError("expected a boolean retry selector")
    for key, matrix in select(retry == "true"):
        print(f"{key}={json.dumps(matrix, separators=(',', ':'))}")
