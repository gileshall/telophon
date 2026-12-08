#!/usr/bin/env bash
# Build the image(s) under docker/ for linux/amd64, push them to Artifact
# Registry, and point the workflow's default image at what was pushed.
#
#   docker/publish.sh             build, push, update the defaults in wdl/*.wdl
#   docker/publish.sh --public    also make the registry repository world readable
#   docker/publish.sh --no-push   build only
#
# docker/Dockerfile builds the image "telophon"; docker/<name>.Dockerfile
# builds the image "<name>". Tags are <crate version>-<short commit>, with
# "-dirty" appended when the image inputs have uncommitted changes.
#
# Override with environment variables:
#   PROJECT   (default: gcloud's current project)
#   LOCATION  (default: us-central1)
#   REPO      (default: telophon)
set -euo pipefail

public=false
push=true
for arg in "$@"; do
  case "$arg" in
    --public) public=true ;;
    --no-push) push=false ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done

cd "$(dirname "$0")/.."

PROJECT="${PROJECT:-$(gcloud config get-value project 2>/dev/null)}"
LOCATION="${LOCATION:-us-central1}"
REPO="${REPO:-telophon}"
[ -n "$PROJECT" ] || { echo "no project: set PROJECT or run gcloud config set project" >&2; exit 1; }

host="${LOCATION}-docker.pkg.dev"
prefix="${host}/${PROJECT}/${REPO}"

version="$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)"
tag="${version}-$(git rev-parse --short HEAD)"
if ! git diff --quiet HEAD -- Cargo.toml Cargo.lock src resources docker; then
  tag="${tag}-dirty"
fi

# Use a private docker config holding only the gcloud credential helper, so
# the push does not depend on whatever credential store ~/.docker names.
# The daemon address is taken from the current context first, since a fresh
# config directory has no contexts.
export DOCKER_HOST="${DOCKER_HOST:-$(docker context inspect --format '{{.Endpoints.docker.Host}}')}"
DOCKER_CONFIG="$(mktemp -d)"
export DOCKER_CONFIG
trap 'rm -rf "$DOCKER_CONFIG"' EXIT
plugins="$(brew --prefix 2>/dev/null || echo /usr/local)/lib/docker/cli-plugins"
printf '{"credHelpers":{"%s":"gcloud"},"cliPluginsExtraDirs":["%s"]}\n' \
  "$host" "$plugins" > "$DOCKER_CONFIG/config.json"

# Cross-building for amd64 needs BuildKit; the legacy builder cannot do it.
docker buildx version >/dev/null 2>&1 || {
  echo "docker buildx is not installed: brew install docker-buildx" >&2; exit 1; }

if $push; then
  if ! gcloud artifacts repositories describe "$REPO" \
        --project "$PROJECT" --location "$LOCATION" >/dev/null 2>&1; then
    echo "creating Artifact Registry repository ${REPO} in ${PROJECT}/${LOCATION}"
    gcloud artifacts repositories create "$REPO" \
      --project "$PROJECT" --location "$LOCATION" \
      --repository-format docker --description "telophon images"
  fi
  if $public; then
    gcloud artifacts repositories add-iam-policy-binding "$REPO" \
      --project "$PROJECT" --location "$LOCATION" \
      --member allUsers --role roles/artifactregistry.reader >/dev/null
    echo "repository ${REPO} is world readable"
  fi
fi

for dockerfile in docker/Dockerfile docker/*.Dockerfile; do
  [ -f "$dockerfile" ] || continue
  name="$(basename "$dockerfile" .Dockerfile)"
  [ "$name" = "Dockerfile" ] && name="telophon"
  ref="${prefix}/${name}:${tag}"

  echo "building ${ref}"
  if $push; then output=--push; else output=--load; fi
  docker buildx build --platform linux/amd64 "$output" -f "$dockerfile" -t "$ref" .

  if $push; then
    if [ "$name" = "telophon" ]; then
      # In each workflow, the first "String docker" is the workflow input;
      # the tasks' stay required.
      for wdl in wdl/*.wdl; do
        awk -v ref="$ref" '
          !done && /^ *String docker( = ".*")?$/ {
            sub(/String docker.*/, "String docker = \"" ref "\""); done = 1
          }
          { print }' "$wdl" > "$wdl.tmp"
        mv "$wdl.tmp" "$wdl"
        echo "${wdl} default image set to ${ref}"
      done
    fi
  fi
  echo "done: ${ref}"
done
