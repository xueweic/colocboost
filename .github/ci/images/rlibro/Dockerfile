FROM ghcr.io/r-hub/containers/ubuntu-clang@sha256:b66e5f86ce6f8fa3e6afd497fabfdb3aeac79c74ee3525e8a8814de79aa2bc82
USER 0
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    cmake libuv1-dev pkg-config libnode-dev libcurl4-openssl-dev libssl-dev locales pandoc \
 && pandoc --version \
 && localedef -i en_US -f UTF-8 en_US.UTF-8 \
 && apt-get clean

ENV LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
