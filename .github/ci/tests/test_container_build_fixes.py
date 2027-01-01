"""Contracts for the Fedora CRAN preflight proxies."""
from pathlib import Path
import subprocess

import pytest

IMAGES = Path(__file__).resolve().parents[1] / "images"


@pytest.mark.parametrize("name", ["blis", "noomp"])
def test_fedora_proxy_can_build_r_and_its_direct_dependencies(name):
    recipe = (IMAGES / name / "Dockerfile").read_text()
    for dep in ("libXt-devel", "cmake", "libuv-devel"):
        assert dep in recipe
    assert "svn info -r 90483" in recipe and "> SVNINFO" in recipe
    assert recipe.index("tools/fetch-recommended") < recipe.index("&& ./configure --", recipe.index("cd /opt/R-src"))
    assert '"Suggests"' not in recipe
    for package in ("testthat", "Rfast", "matrixStats", "knitr", "rmarkdown", "ashr", "MASS", "susieR", "yaml", "jsonlite"):
        assert f'"{package}"' in recipe
    assert "requireNamespace" in recipe
    if name == "blis":
        assert "CC=clang CXX=clang++ ./configure --enable-threading=no" in recipe
        assert recipe.index("LD_LIBRARY_PATH=") < recipe.index("--with-blas=")
    else:
        assert "--disable-openmp" in recipe
    for instruction in recipe.replace("\\\n", " ").splitlines():
        if instruction.startswith("RUN "):
            subprocess.run(["sh", "-n", "-c", instruction[4:]], check=True)


def test_external_blas_creates_install_directory_for_r_lapack():
    recipe = (Path(__file__).resolve().parents[1] / "images/blis/Dockerfile").read_text()
    assert "--libdir=/opt/R/devel-blis/lib" in recipe
    assert recipe.index("mkdir -p /opt/R/devel-blis/lib/R/lib") < recipe.rindex("make install")


@pytest.mark.parametrize("name", ["blis", "noomp", "rlibro"])
def test_images_provide_utf8_check_locale_and_build_tools(name):
    recipe = (Path(__file__).resolve().parents[1] / f"images/{name}/Dockerfile").read_text()
    assert "LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8" in recipe
    if name == "rlibro":
        assert "libcurl4-openssl-dev" in recipe and "localedef -i en_US" in recipe
    else:
        assert "glibc-langpack-en" in recipe


@pytest.mark.parametrize("mode", ["verified", "corrupt", "outage"])
def test_blis_r_source_checks_digest_and_retries_cleanly(tmp_path, mode):
    import hashlib
    import os
    import re
    import tarfile

    recipe = (IMAGES / "blis/Dockerfile").read_text().replace("\\\n", " ")
    download = next(line[4:] for line in recipe.splitlines() if line.startswith("RUN set -eu;"))
    assert "--retry 3" in download and "sha256sum -c -" in download
    assert re.search(r"r-source/tar.gz/[0-9a-f]{40}\b", download)
    fixture = tmp_path / "fixture"
    fixture.mkdir()
    (fixture / "configure").write_text("#!/bin/sh\n")
    (fixture / "configure").chmod(0o755)
    archive = tmp_path / "fixture.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(fixture, arcname="R")
    if mode == "verified":
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        download, count = re.subn(r"[0-9a-f]{64}", digest, download)
        assert count == 1
    download = download.replace("/opt/R-src", "./R-src").replace("/tmp/R-90483", "./R-90483")
    setup = """
    curl() { cp fixture.tar.gz "$archive"; }
    sleep() { :; }
    svn() {
        if [ "$1" = info ]; then echo 'Revision: 90483'; return; fi
        echo attempt >> attempts
        mkdir "$5" || exit 2
        if [ "$MODE" = corrupt ] && [ "$(wc -l < attempts)" -eq 2 ]; then
            cp fixture/configure "$5/configure"
        else
            return 1
        fi
    }
    """
    run = subprocess.run(["sh", "-c", setup + download], cwd=tmp_path,
                         env=dict(os.environ, TMPDIR=str(tmp_path), MODE=mode))
    attempts = tmp_path / "attempts"
    assert (len(attempts.read_text().splitlines()) if attempts.exists() else 0) == {
        "verified": 0, "corrupt": 2, "outage": 3}[mode]
    assert (run.returncode == 0) == (mode != "outage")
    if mode != "outage":
        assert "Revision: 90483" in (tmp_path / "R-src/SVNINFO").read_text()
