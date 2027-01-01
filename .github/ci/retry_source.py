"""Reuse only the identical source built in fork run 52990411859."""

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

from artifact_contract import (
    append_github_outputs, create_metadata, github_output_values, verify_tarball,
)

PRIOR_SHA = "729c2e9674b292f75e4616bbb12deb39cea323b9"
ARCHIVE_SHA256 = "ee6b915d979fcd60608c0262683ff44399f70a97f7f0df752f465106b7c4cb07"
AMD64_SHA256 = "d8c300887a026af226ce0e43e07317e0d447a276a082c4535323deecef319203"
# Native ARM proof passed in the first retry; only its download path failed.
ARM64_EVENT = "93c581aeb05e16dc48b5152b8dcb666c45fcefbe"
ARM64_SHA256 = "1af0a4c636cdec90e05edc49df3112003fe65766c2c92c123a2a05fe3c7d4306"
TREE_SHA256 = "49724771430a62c165528274572c8d52a30d11afdfc5f242bcba931fd6824425"


def verify_checkout(event):
    if subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip() != event:
        raise ValueError("wrong retry checkout")
    tree = subprocess.check_output(["git", "ls-tree", "-r", "HEAD"])
    outside_ci = b"".join(row for row in tree.splitlines(True) if b"\t.github/" not in row)
    if hashlib.sha256(outside_ci).hexdigest() != TREE_SHA256:
        raise ValueError("source changed since run 52990411859; use a full check")


def reuse(source, output, event, github_output):
    prior = Path(source) / "colocboost_1.0.11.tar.gz"
    doc = verify_tarball(prior, prior.with_name("source-metadata.json"),
                         expected_source_sha=PRIOR_SHA, expected_event_sha=PRIOR_SHA)
    if doc["sha256"] != ARCHIVE_SHA256 or doc["size"] != 7626381:
        raise ValueError("unexpected source archive from run 52990411859")
    archive = Path(output) / prior.name
    metadata = archive.with_name("source-metadata.json")
    shutil.copyfile(prior, archive)
    current = create_metadata(archive, metadata, source_sha=PRIOR_SHA, event_sha=event)
    if current["sha256"] != ARCHIVE_SHA256:
        raise ValueError("source changed during copy")
    append_github_outputs(github_output, github_output_values(current, archive, metadata))


if __name__ == "__main__":
    verify_checkout(sys.argv[3])
    reuse(*sys.argv[1:])
