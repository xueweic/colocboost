import json
import sys
from pathlib import Path

import pytest

CI_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CI_DIR))
from compare_arm_pair import ARM_INDEX, CHECK_ARGS, CHILD_IMAGES, compare_pair  # noqa: E402


def child(arch, source="a" * 40, event="b" * 40, tarball="c" * 64):
    machine = "x86_64" if arch == "amd64" else "aarch64"
    return {"environment_id": "linux-arm64", "architecture": arch, "image": CHILD_IMAGES[arch], "index": ARM_INDEX,
            "system_r": "/usr/bin/R", "source_sha": source, "event_sha": event, "tarball_sha256": tarball,
            "status": "pass", "check_status": "pass", "check_exit_code": 0,
            "check_args": CHECK_ARGS,
            "configuration": {"args": CHECK_ARGS, "r": "/usr/bin/R"}, "tarball": "shared-source",
            "native": {"clean": True, "uname_m": machine, "r_platform": machine + "-linux-gnu",
                       "r_home": "/usr/lib/R", "image": CHILD_IMAGES[arch], "index": ARM_INDEX}}


def write(path, doc):
    path.write_text(json.dumps(doc))


def test_pair_requires_two_explicit_native_identities(tmp_path):
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    write(a, child("amd64")); write(b, child("arm64"))
    result = tmp_path / "result.json"; evidence = tmp_path / "comparison.json"
    comparison = compare_pair(a, b, result_path=result, evidence_path=evidence, source_sha="a" * 40, event_sha="b" * 40, tarball_sha256="c" * 64)
    assert comparison["errors"] == []


def test_none_or_wrong_child_identity_cannot_compare_green(tmp_path):
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    left, right = child("amd64"), child("arm64")
    right["native"] = None
    write(a, left); write(b, right)
    comparison = compare_pair(a, b, result_path=tmp_path / "result.json", evidence_path=tmp_path / "comparison.json", source_sha="a" * 40, event_sha="b" * 40, tarball_sha256="c" * 64)
    assert comparison["errors"]
    assert json.loads((tmp_path / "result.json").read_text())["status"] == "fail"


def test_wrong_architecture_image_is_rejected(tmp_path):
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    left, right = child("amd64"), child("arm64")
    right["image"] = left["image"]
    write(a, left); write(b, right)
    comparison = compare_pair(a, b, result_path=tmp_path / "result.json", evidence_path=tmp_path / "comparison.json", source_sha="a" * 40, event_sha="b" * 40, tarball_sha256="c" * 64)
    assert comparison["errors"]


def test_extra_fields_and_nonexact_configuration_are_rejected(tmp_path):
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    left, right = child("amd64"), child("arm64")
    left["unexpected"] = True
    right["configuration"]["args"] = ["--as-cran"]
    write(a, left); write(b, right)
    comparison = compare_pair(a, b, result_path=tmp_path / "result.json", evidence_path=tmp_path / "comparison.json", source_sha="a" * 40, event_sha="b" * 40, tarball_sha256="c" * 64)
    assert any("fields differ" in error for error in comparison["errors"])
    assert any("configuration" in error for error in comparison["errors"])


def test_duplicate_json_keys_fail_closed(tmp_path):
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    a.write_text('{"environment_id":"linux-arm64","environment_id":"linux-arm64"}')
    write(b, child("arm64"))
    with pytest.raises(ValueError, match="duplicate JSON key"):
        compare_pair(a, b, result_path=tmp_path / "result.json", evidence_path=tmp_path / "comparison.json", source_sha="a" * 40, event_sha="b" * 40, tarball_sha256="c" * 64)


@pytest.mark.parametrize("exit_code", [0, 1])
def test_workflow_cli_records_both_results(tmp_path, exit_code):
    from compare_arm_pair import main
    for arch in ("amd64", "arm64"):
        data = child(arch)
        if arch == "arm64":
            data["check_exit_code"] = exit_code
        write(tmp_path / arch, data)
    assert main(["--amd64", str(tmp_path / "amd64"), "--arm64", str(tmp_path / "arm64"),
                 "--result", str(tmp_path / "result.json"), "--evidence", str(tmp_path / "comparison.json"),
                 "--source-sha", "a"*40, "--event-sha", "b"*40, "--tarball-sha256", "c"*64]) == exit_code
    assert json.loads((tmp_path / "result.json").read_text())["status"] == ("fail" if exit_code else "pass")


def test_retry_requires_original_amd64_bytes_and_matching_arm_source(tmp_path, monkeypatch):
    import hashlib
    import compare_arm_pair as pair
    from retry_source import PRIOR_SHA, ARCHIVE_SHA256

    a, b = tmp_path / "a.json", tmp_path / "b.json"
    event = "f" * 40
    write(a, child("amd64", PRIOR_SHA, PRIOR_SHA, ARCHIVE_SHA256))
    write(b, child("arm64", PRIOR_SHA, event, ARCHIVE_SHA256))
    monkeypatch.setattr(pair, "AMD64_SHA256", hashlib.sha256(a.read_bytes()).hexdigest())

    def errors(name):
        return compare_pair(a, b, result_path=tmp_path / (name + ".json"),
                            evidence_path=tmp_path / (name + "-proof.json"),
                            source_sha=PRIOR_SHA, event_sha=event,
                            tarball_sha256=ARCHIVE_SHA256)["errors"]

    assert not errors("valid")
    write(b, child("arm64", PRIOR_SHA, PRIOR_SHA, ARCHIVE_SHA256))
    assert errors("stale-arm")
    write(b, child("arm64", PRIOR_SHA, event, ARCHIVE_SHA256))
    a.write_bytes(a.read_bytes() + b"\n")
    assert errors("altered-amd")


def test_archived_pair_requires_both_original_hashes_and_events(tmp_path, monkeypatch):
    import hashlib
    import compare_arm_pair as pair
    from retry_source import PRIOR_SHA, ARCHIVE_SHA256

    a, b = tmp_path / "amd", tmp_path / "arm"
    write(a, child("amd64", PRIOR_SHA, PRIOR_SHA, ARCHIVE_SHA256))
    arm_event = "93c581aeb05e16dc48b5152b8dcb666c45fcefbe"
    write(b, child("arm64", PRIOR_SHA, arm_event, ARCHIVE_SHA256))
    for name, path in (("AMD64_SHA256", a), ("ARM64_SHA256", b)):
        monkeypatch.setattr(pair, name, hashlib.sha256(path.read_bytes()).hexdigest(), raising=False)

    def errors(name):
        return compare_pair(a, b, result_path=tmp_path / (name + ".json"),
                            evidence_path=tmp_path / (name + "-proof.json"),
                            source_sha=PRIOR_SHA, event_sha="f" * 40,
                            tarball_sha256=ARCHIVE_SHA256, archived_arm64=True)["errors"]

    assert not errors("verified")
    b.write_bytes(b.read_bytes() + b"\n")
    assert errors("modified")
    write(b, child("arm64", PRIOR_SHA, "d" * 40, ARCHIVE_SHA256))
    monkeypatch.setattr(pair, "ARM64_SHA256", hashlib.sha256(b.read_bytes()).hexdigest())
    assert errors("unexpected-event")
