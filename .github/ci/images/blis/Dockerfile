FROM docker.io/library/fedora@sha256:be9d65e2344d805cc11114319c685ecaa96b6d9b4350a0a6460cdb931babbd19

ENV LD_LIBRARY_PATH=/opt/blis-install/lib

# GCC 16 rejects the pinned Haswell assembly (flame/blis#845). Use Clang only for BLIS.
RUN dnf -y install clang git subversion make gcc gcc-gfortran gcc-c++ tar xz curl which \
    libcurl-devel openssl-devel zlib-devel bzip2-devel xz-devel pcre2-devel readline-devel \
    libicu-devel libjpeg-turbo-devel libpng-devel libtiff-devel cairo-devel texinfo perl \
    glibc-langpack-en libXt-devel cmake libuv-devel pkgconf-pkg-config \
 && git clone --depth 1 --branch 2.0 https://github.com/flame/blis.git /opt/blis \
 && cd /opt/blis && git fetch --depth 1 origin e8566eb3e773fb54d11b33e371d13f22d2941e50 \
 && git checkout --detach e8566eb3e773fb54d11b33e371d13f22d2941e50 \
 && CC=clang CXX=clang++ ./configure --enable-threading=no --prefix=/opt/blis-install auto \
 && make -j2 && make install

# Use a verified archive of SVN r90483 to avoid thousands of individual requests.
# On a mirror outage, export the same revision into a fresh directory per attempt.
RUN set -eu; \
    archive=/tmp/R-90483.tar.gz; \
    if curl -fsSL --retry 3 --retry-all-errors --connect-timeout 15 --max-time 180 \
         https://codeload.github.com/wch/r-source/tar.gz/3d177cb702d6bb7f23da7ed7f47e847dd7f3b3b3 -o "$archive" \
       && echo "b813fe4e781d349e08bdd910f48b28370a61316fa3db55e83a314d343649ced1  $archive" | sha256sum -c -; then \
      mkdir /opt/R-src; \
      tar -xzf "$archive" --strip-components=1 -C /opt/R-src; \
      printf '%s\n' 'Revision: 90483' 'Last Changed Date: 2026-09-03 21:44:36 +0000 (Thu, 03 Sep 2026)' > /opt/R-src/SVNINFO; \
    else \
      for attempt in 1 2 3; do \
        stage=$(mktemp -d); \
        if svn export -r 90483 https://svn.r-project.org/R/trunk "$stage/src" --non-interactive --quiet \
           && (cd "$stage/src" && LC_ALL=C TZ=GMT svn info -r 90483 https://svn.r-project.org/R/trunk --non-interactive > SVNINFO) \
           && grep -qx 'Revision: 90483' "$stage/src/SVNINFO"; then \
          mv "$stage/src" /opt/R-src; break; \
        fi; \
        if [ "$attempt" -eq 3 ]; then exit 1; fi; \
        sleep $((attempt * 10)); \
      done; \
    fi; \
    test -x /opt/R-src/configure; \
    test -s /opt/R-src/SVNINFO; \
    rm -f "$archive"

RUN cd /opt/R-src \
 && sh tools/fetch-recommended \
 && ./configure --with-blas='-L/opt/blis-install/lib -lblis' --prefix=/opt/R/devel-blis --libdir=/opt/R/devel-blis/lib \
 && make -j2 && mkdir -p /opt/R/devel-blis/lib/R/lib && make install \
 && mkdir -p /opt/blis-library \
 && R_LIBS_USER=/opt/blis-library /opt/R/devel-blis/bin/R --vanilla -s \
    -e 'wanted <- c("testthat", "Rfast", "matrixStats", "knitr", "rmarkdown", "ashr", "MASS", "susieR", "yaml", "jsonlite")' \
    -e 'install.packages(setdiff(wanted, rownames(installed.packages())), lib="/opt/blis-library", repos="https://cloud.r-project.org", dependencies=c("Depends", "Imports", "LinkingTo"), type="source", Ncpus=2L)' \
    -e 'stopifnot(all(vapply(wanted, requireNamespace, logical(1), quietly=TRUE)))' \
 && printf '%s\n' '#!/bin/sh' 'set -eu' 'exec /opt/R/devel-blis/bin/R CMD check --no-manual --no-build-vignettes "$1/"*.tar.gz' > /usr/local/bin/r-check \
 && chmod 0755 /usr/local/bin/r-check \
 && dnf clean all

ENV BLIS_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 R_LIBS_USER=/opt/blis-library PATH=/opt/R/devel-blis/bin:$PATH

ENV LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
