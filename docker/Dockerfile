# Build from the repository root:
#   docker build -f docker/Dockerfile -t telophon:$(git rev-parse --short HEAD) .
FROM rust:1.99-slim-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src src
RUN cargo build --release --locked && strip target/release/telophon

FROM python:3.12-slim-bookworm
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /src/target/release/telophon /usr/local/bin/telophon
COPY resources /opt/telophon/resources
RUN telophon --version
