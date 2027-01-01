import json
import sys
from pathlib import Path

import pytest

CI_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CI_DIR))

from run_host_docker import DEPENDENCY_PACKAGES, _check_counts, docker_argv, run_prepare, validate_proxy_dockerfile  # noqa: E402
from verify_backend_runtime import validate as validate_backend_runtime  # noqa: E402


def test_direct_r_cmd_check_is_network_isolated_and_explicit_mounts(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    argv = docker_argv(
        "ghcr.io/bastistician/rcheck-musl@sha256:" + "a" * 64,
        mounts=[(source, "/input", True), (tmp_path, "/work", False)],
        command=["/R/bin/R", "CMD", "check", "--as-cran", "/input/pkg.tar.gz"],
        user="1000:1000",
    )
    assert argv[:8] == ["docker", "run", "--rm", "--network", "none", "--user", "1000:1000", "--workdir"]
    assert "/R/bin/R" in argv and "/usr/local/bin/r-check" not in argv
    assert any("dst=/input,readonly" in value for value in argv)


def test_network_prep_is_explicitly_distinct_from_check(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    none = docker_argv("local/colocboost-blis-proxy", mounts=[(source, "/input", True)], command=["R"])
    enabled = docker_argv("local/colocboost-blis-proxy", mounts=[(source, "/input", True)], command=["R"], network="default")
    assert none[4] == "none"
    assert enabled[4] == "default"


def test_proxy_identity_drift_fails_closed(tmp_path):
    dockerfile = tmp_path / "Dockerfile"
    dockerfile.write_text("FROM docker.io/library/fedora@sha256:" + "0" * 64)
    with pytest.raises(ValueError, match="missing contract"):
        validate_proxy_dockerfile(dockerfile, "blis")


def test_committed_proxy_dockerfiles_validate():
    validate_proxy_dockerfile(CI_DIR / "images" / "blis" / "Dockerfile", "blis")
    validate_proxy_dockerfile(CI_DIR / "images" / "noomp" / "Dockerfile", "noomp")


def test_external_tag_and_root_readonly_identity_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="immutable digest"):
        docker_argv("ghcr.io/example/rcheck:latest", mounts=[(tmp_path, "/work", False)], command=["R"])


def test_check_log_requires_exact_clean_ending_and_counts_diagnostics(tmp_path):
    log = tmp_path / "00check.log"
    log.write_text("* checking ... WARNING\n* DONE\nStatus: 1 WARNING\n")
    counts, clean = _check_counts(log)
    assert counts["warnings"] == 2
    assert clean is False
    log.write_text("* checking ... OK\n* DONE\nStatus: OK\n")
    assert _check_counts(log)[1] is True


def test_musl_runtime_proof_is_pinned_and_structured(tmp_path):
    proof = tmp_path / "runtime.json"
    document = {
        "kind": "backend-runtime", "backend": "musl", "r_binary": "/R/bin/R",
        "r_home": "/R/lib/R", "r_version": "R version 4.6.1",
        "alpine_version": "3.24.1", "musl": True,
        "architecture": "x86_64", "locale": "C.UTF-8",
    }
    proof.write_text(json.dumps(document))
    assert validate_backend_runtime(proof, "musl")["musl"] is True
    document["alpine_version"] = "latest"
    proof.write_text(json.dumps(document))
    with pytest.raises(ValueError, match="pinned image contract"):
        validate_backend_runtime(proof, "musl")


def test_dependency_prep_has_explicit_direct_packages_and_hard_edge_recursion():
    source = (CI_DIR / "run_host_docker.py").read_text(encoding="utf-8")
    assert DEPENDENCY_PACKAGES == ("Rfast", "matrixStats", "testthat", "knitr", "rmarkdown", "ashr", "MASS", "susieR")
    assert "dependencies=c('Depends','Imports','LinkingTo')" in source
    assert "'Suggests'" not in source


def test_dependency_prep_embeds_explicit_packages_and_hard_edges(tmp_path, monkeypatch):
    source = tmp_path / "source"; source.mkdir()
    tarball = tmp_path / "pkg.tar.gz"; tarball.write_bytes(b"x")
    library = tmp_path / "library"; evidence = tmp_path / "evidence.json"
    monkeypatch.setattr("run_host_docker.verify_tarball", lambda *a, **k: {"filename": "pkg.tar.gz", "sha256": "c" * 64})
    seen = {}
    class Completed: returncode = 0
    def fake_run(command, **kwargs):
        seen["command"] = command
        return Completed()
    monkeypatch.setattr("run_host_docker.subprocess.run", fake_run)
    run_prepare(image="local/colocboost-blis-proxy", r_binary="R", tarball=tarball, metadata=tmp_path / "meta", source_sha="a", event_sha="b", library=library, work_dir=tmp_path / "work", evidence=evidence, environment_id="x")
    command = seen["command"][-1]
    assert "dependencies=c('Depends','Imports','LinkingTo')" in command
    for package in DEPENDENCY_PACKAGES:
        assert repr(package) in command


def test_dependency_prep_subprocess_timeout_maps_to_124(tmp_path, monkeypatch):
    import subprocess
    tarball = tmp_path / "pkg.tar.gz"; tarball.write_bytes(b"x")
    library = tmp_path / "library"; evidence = tmp_path / "evidence.json"
    monkeypatch.setattr("run_host_docker.verify_tarball", lambda *a, **k: {"filename": "pkg.tar.gz", "sha256": "c" * 64})
    def fake_run(*args, **kwargs):
        assert kwargs["timeout"] == 2700
        raise subprocess.TimeoutExpired(args[0], kwargs["timeout"])
    monkeypatch.setattr(subprocess, "run", fake_run)
    assert run_prepare(image="local/colocboost-blis-proxy", r_binary="R", tarball=tarball, metadata=tmp_path / "meta", source_sha="a", event_sha="b", library=library, work_dir=tmp_path / "work", evidence=evidence, environment_id="x") == 124
    assert json.loads(evidence.read_text())["exit_code"] == 124


def test_blis_unit_mounts_ci_separately_from_package(tmp_path, monkeypatch):
    import run_host_unit
    import json
    from subprocess import CompletedProcess
    package = tmp_path / "source"
    package.mkdir()
    runtime = tmp_path / "runtime.json"
    runtime.write_text(json.dumps(dict(backend="blis", matrix_operation=True,
                                       same_process_maps=True, loaded_blis=True)))
    output = tmp_path / "unit.json"
    def check_command(command, **kwargs):
        assert any("dst=/ci/run-unit-tests.R,readonly" in a for a in command)
        assert any("dst=/ci/policy.yml,readonly" in a for a in command)
        assert "--policy=/ci/policy.yml" in command
        assert "/ci/run-unit-tests.R" in command
        output.write_text("{}")
        return CompletedProcess(command, 0)
    monkeypatch.setattr(run_host_unit.subprocess, "run", check_command)
    assert run_host_unit.run_unit(image="local/colocboost-blis-proxy", package=package,
                                  output=output, environment_id="blis", policy=CI_DIR / "check-policy.yml",
                                  runtime_proof=runtime) == 0


def test_rlibro_requires_readonly_mount_flags_not_superblock_flags():
    from run_host_docker import _readonly_library_mount
    assert _readonly_library_mount("815 803 8:1 /dir /library ro,relatime - ext4 /dev/vda rw")
    assert not _readonly_library_mount("815 803 8:1 /dir /library rw,relatime - ext4 /dev/vda ro")
    assert not _readonly_library_mount("815 803 8:1 /dir /library2 ro - ext4 /dev/vda ro")


def test_rlibro_requires_working_pandoc_in_image(tmp_path):
    recipe = (CI_DIR / "images/rlibro/Dockerfile").read_text()
    assert "pandoc" in recipe.split("apt-get install", 1)[1].split("&&", 1)[0].split()
    dockerfile = tmp_path / "Dockerfile"
    dockerfile.write_text(recipe.replace("pandoc --version", "true"))
    with pytest.raises(ValueError, match="pandoc"):
        validate_proxy_dockerfile(dockerfile, "rlibro")


def test_rlibro_check_limits_threads_inside_container(tmp_path, monkeypatch):
    import run_host_docker
    from subprocess import CompletedProcess

    tarball = tmp_path / "pkg.tar.gz"
    tarball.write_bytes(b"x")
    monkeypatch.setattr(run_host_docker, "verify_tarball", lambda *a, **k: {"filename": tarball.name})
    commands = []

    def fake_run(command, **kwargs):
        commands.append(command)
        return CompletedProcess(command, 0)

    monkeypatch.setattr(run_host_docker.subprocess, "run", fake_run)
    with pytest.raises(ValueError, match="exactly one regular"):
        run_host_docker.run_check(
            image="local/colocboost-rlibro-proxy", direct=True, r_binary="R",
            environment_id="rlibro", environment={"OPENBLAS_NUM_THREADS": "8"},
            tarball=tarball, metadata=tmp_path / "meta", source_sha="a", event_sha="b",
            work_dir=tmp_path / "work", result=tmp_path / "result", evidence=tmp_path / "proof",
        )
    command, = commands
    assert command[command.index("CMD") + 1] == "check"
    env = dict(command[i + 1].split("=", 1) for i, arg in enumerate(command) if arg == "--env")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS"):
        assert env[key] == "1"


def test_remaining_docker_inputs_match_pinned_builds():
    import hashlib
    import yaml
    matrices = yaml.safe_load((CI_DIR / "runner-matrices.yml").read_text())
    manifest = yaml.safe_load((CI_DIR / "check-matrix.yml").read_text())
    rows = {row["id"]: row for row in manifest["coverage"]}
    for job in matrices["remaining-docker"]:
        if not job["dockerfile"]:
            continue
        name = job["environment_id"]
        dockerfile = validate_proxy_dockerfile(CI_DIR.parents[1] / job["dockerfile"], name)
        assert hashlib.sha256(dockerfile.read_bytes()).hexdigest() == job["dockerfile_sha256"]
        if name == "rlibro":
            assert dockerfile.read_text().splitlines()[0] == "FROM " + rows[name]["image"]
            assert job["direct"] and job["prepare"]
        else:
            assert job["dockerfile_sha256"] == rows[name]["dockerfile_sha256"]


@pytest.mark.parametrize("size,accepted", [(5000000, False), (5000001, True), (8701309, True)])
def test_docker_and_arm_verify_incoming_size_only(tmp_path, size, accepted):
    import subprocess

    log = tmp_path / "00check.log"
    template = (CI_DIR / "source-size-note.txt").read_text(encoding="utf-8")
    note = template.replace("{bytes}", str(size))
    for extra, total, ok in [("", size, accepted), ("Unrelated problem\n", size, False),
                             ("", size + 1, False), ("* checking tests ... WARNING\n", size, False)]:
        log.write_text(note + extra + "* checking examples ... OK\n* DONE\nStatus: 1 NOTE\n")
        counts, clean = _check_counts(log, str(total))
        assert clean is ok
        if ok:
            assert counts["notes"] == 1
        run = subprocess.run([sys.executable, CI_DIR / "check_note.py", log, str(total)])
        assert (run.returncode == 0) is ok
