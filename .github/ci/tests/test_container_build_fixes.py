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
