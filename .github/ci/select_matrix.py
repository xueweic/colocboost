"""Select complete jobs for this fork, with an explicit, separate repair run."""

import json
import os
from pathlib import Path

import yaml


RETRY = {
    "primary-linux": set(),
    "primary-platform": {
        "r-release-macos-arm64", "r-oldrel-macos-arm64", "m1mac",
        "r-release-macos-x86-64", "r-oldrel-macos-x86-64",
    },
    "remaining-docker": set(),
    "active-rhub": {"valgrind"},
    "linux-arm64": {"amd64", "arm64"},
}


def select(retry, light=False, oldrel=False, arm_nosuggests=False):
    matrices = yaml.safe_load(Path(__file__).with_name("runner-matrices.yml").read_text())
    if set(matrices) != set(RETRY):
        raise ValueError("inconsistent runner groups")
    targets = RETRY
    if arm_nosuggests and not oldrel:
        raise ValueError("the ARM + noSuggests retry requires the verified oldrel source")
    if oldrel:
        if not retry or light:
            raise ValueError("oldrel size retry must run separately")
        targets = {name: set() for name in RETRY}
        targets["primary-platform"] = {
            "r-oldrel-windows-x86-64", "r-oldrel-macos-arm64", "r-oldrel-macos-x86-64",
        }
        if arm_nosuggests:
            targets["primary-platform"] = {"r-oldrel-macos-arm64"}
    elif retry and light:
        # noSuggests is a standalone job, outside the matrix.
        targets = {name: set() for name in RETRY}
        targets["primary-platform"] = {"m1mac"}
    for group, rows in matrices.items():
        if retry:
            key = "architecture" if group == "linux-arm64" else "environment_id"
            rows = [row for row in rows if row[key] in targets[group]]
            if oldrel and group == "primary-platform":
                # Only package-check failed. R CMD check still runs installed tests.
                rows = [dict(row, unit_enabled=False) for row in rows]
            elif group == "primary-platform":
                # Interleave native Intel and ARM runners to avoid queuing all ARM jobs at once.
                order = ["r-release-macos-x86-64", "r-release-macos-arm64",
                         "r-oldrel-macos-x86-64", "r-oldrel-macos-arm64", "m1mac"]
                rows.sort(key=lambda row: order.index(row[key]))
            if len(rows) != len(targets[group]) or {row[key] for row in rows} != targets[group]:
                raise ValueError(f"incomplete retry inventory in {group}")
        yield group.replace("-", "_"), rows


if __name__ == "__main__":
    retry = os.environ["RETRY_CI"]
    if retry not in ("true", "false"):
        raise ValueError("expected a boolean retry selector")
    print(f"retry={retry}")
    for key, matrix in select(
        retry == "true", os.environ.get("LIGHT_RETRY") == "true",
        os.environ.get("OLDREL_SIZE_RETRY") == "true",
        os.environ.get("ARM_NOSUGGESTS") == "true",
    ):
        print(f"{key}={json.dumps(matrix, separators=(',', ':'))}")
