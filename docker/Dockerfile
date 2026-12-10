# Build from the repository root:
#   docker build -f docker/Dockerfile -t telophon:$(git rev-parse --short HEAD) .
#
# The build stage runs on the builder's own architecture and cross-compiles
# when the target differs, so an arm64 machine can produce the amd64 image
# without compiling under emulation.
FROM --platform=$BUILDPLATFORM rust:1.99-slim-bookworm AS build
ARG TARGETARCH
RUN set -eu; \
    case "$TARGETARCH" in \
      amd64) triple=x86_64-unknown-linux-gnu; gnu=x86_64-linux-gnu; pkg=x86-64-linux-gnu ;; \
      arm64) triple=aarch64-unknown-linux-gnu; gnu=aarch64-linux-gnu; pkg=aarch64-linux-gnu ;; \
      *) echo "unsupported architecture: $TARGETARCH" >&2; exit 1 ;; \
    esac; \
    echo "$triple" > /triple; \
    if [ "$(dpkg --print-architecture)" != "$TARGETARCH" ]; then \
      apt-get update; \
      apt-get install -y --no-install-recommends "gcc-$pkg" "libc6-dev-$TARGETARCH-cross"; \
      rm -rf /var/lib/apt/lists/*; \
      rustup target add "$triple"; \
      var="$(echo "$triple" | tr 'a-z-' 'A-Z_')"; \
      echo "export CARGO_TARGET_${var}_LINKER=$gnu-gcc" > /cross.env; \
    else \
      : > /cross.env; \
    fi
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src src
RUN . /cross.env \
    && CARGO_PROFILE_RELEASE_STRIP=true cargo build --release --locked --target "$(cat /triple)" \
    && cp "target/$(cat /triple)/release/telophon" /telophon

FROM python:3.12-slim-bookworm
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /telophon /usr/local/bin/telophon
COPY resources /opt/telophon/resources
# Progress and retry causes go to stderr; errors alone are not enough to
# diagnose a failed shard.
ENV RUST_LOG=info
RUN telophon --version
