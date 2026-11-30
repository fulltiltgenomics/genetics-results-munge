#!/bin/bash
# Build a trait-name embedding release from a running results API, then (behind --stage only)
# publish it to the daly bucket and point releases/CURRENT at it.
#
# Build, build_trait_embeddings.py: enumerate the API's traits, embed the names the previous
# release does not already hold, write <OUT_DIR>/<release>/. Skipped when RELEASE_DIR names an
# already built release. PREVIOUS picks the release whose vectors are reused: "current" (the
# default) is whatever releases/CURRENT names, or nothing when there is no pointer yet; "none"
# embeds everything again; anything else is a release directory, local or gs://.
#
# Stage: every file create-only, manifest.json after the others, the pointer last, so a server
# following the pointer never sees a release that is still arriving. A release id already in the
# bucket is refused. The bucket is daly's and is not configurable: the python script holds it.
# Staging is OFF by default; --dry-run with --stage prints the copies without running them.
#
# See the .py header and docs/trait-embeddings.md.
set -euo pipefail

SCRIPTS_DIR=$(dirname "$0")
BUILDER="$SCRIPTS_DIR/build_trait_embeddings.py"
OUT_DIR=${OUT_DIR:-"$HOME/trait_embeddings_build"}
RELEASE_DIR=${RELEASE_DIR:-}
PREVIOUS=${PREVIOUS:-current}
MODEL_DIR=${MODEL_DIR:-}
PYTHON=${PYTHON:-python3}

STAGE=0 DRY_RUN=0
for arg in "$@"; do
  case "$arg" in
    --stage) STAGE=1 ;;
    --dry-run) DRY_RUN=1 ;;
    *) echo "unknown argument $arg" >&2; exit 1 ;;
  esac
done
# a bare --dry-run would otherwise run the full build for real
if [ "$DRY_RUN" = 1 ] && [ "$STAGE" = 0 ]; then
  echo "--dry-run only applies to --stage; pass --stage --dry-run" >&2
  exit 1
fi

json_field() { "$PYTHON" -c 'import json, sys; print(json.load(sys.stdin)[sys.argv[1]])' "$1"; }

if [ -z "$RELEASE_DIR" ]; then
  : "${API_BASE:?set API_BASE to the results API to enumerate traits from, e.g. http://127.0.0.1:4000/api/v1}"
  mkdir -p "$OUT_DIR"
  BUILD_ARGS=(--api-base "$API_BASE" --out-dir "$OUT_DIR" --cache-dir "$OUT_DIR/cache")
  [ -n "$MODEL_DIR" ] && BUILD_ARGS+=(--model-dir "$MODEL_DIR")
  if [ "$PREVIOUS" = current ]; then
    # the bucket is the builder's constant; read it rather than restate it here
    POINTER_URI=$("$PYTHON" -c 'import sys; sys.path.insert(0, sys.argv[1]); import build_trait_embeddings as b; print(f"{b.BUCKET_ROOT}/{b.POINTER}")' "$SCRIPTS_DIR")
    if CURRENT=$(gcloud storage cat "$POINTER_URI" 2>/dev/null); then
      PREVIOUS=$(echo "$CURRENT" | json_field uri)
      echo "reusing vectors of $PREVIOUS" >&2
    else
      echo "no pointer at $POINTER_URI: embedding every name" >&2
      PREVIOUS=none
    fi
  fi
  [ "$PREVIOUS" != none ] && BUILD_ARGS+=(--previous "$PREVIOUS")
  # the script names the dir after the build time, so the path is read back rather than rebuilt
  RELEASE_DIR=$("$PYTHON" "$BUILDER" "${BUILD_ARGS[@]}" | sed -n 's/^wrote //p')
  [ -n "$RELEASE_DIR" ] && [ -d "$RELEASE_DIR" ] || { echo "build produced no directory" >&2; exit 1; }
fi
echo "release: $RELEASE_DIR"

[ "$STAGE" = 1 ] || exit 0

POINTER_JSON=$("$PYTHON" "$BUILDER" --pointer-for "$RELEASE_DIR")
TARGET=$(echo "$POINTER_JSON" | json_field uri)
POINTER_URI="${TARGET%/releases/*}/releases/CURRENT"
# manifest.json after the others: its presence marks the release complete
FILES=(model/model.onnx model/tokenizer.json traits.tsv names.tsv vectors.f16.npy manifest.json)
for f in "${FILES[@]}"; do
  [ -s "$RELEASE_DIR/$f" ] || { echo "$RELEASE_DIR/$f is missing or empty" >&2; exit 1; }
done

if [ "$DRY_RUN" = 1 ]; then
  echo "would stage to $TARGET"
  for f in "${FILES[@]}"; do echo "  gcloud storage cp --if-generation-match=0 $RELEASE_DIR/$f $TARGET$f"; done
  echo "  then write $POINTER_URI:"
  echo "$POINTER_JSON"
  exit 0
fi

if [ -n "$(gcloud storage ls "$TARGET" 2>/dev/null)" ]; then
  echo "$TARGET already holds objects; a release is never overwritten. If it is a partial upload, delete it by hand (gcloud storage rm -r $TARGET) and re-run" >&2
  exit 1
fi
for f in "${FILES[@]}"; do
  gcloud storage cp --if-generation-match=0 "$RELEASE_DIR/$f" "$TARGET$f"
done
# the pointer is the one object that is overwritten, and only once the release is whole
echo "$POINTER_JSON" | gcloud storage cp --content-type=application/json - "$POINTER_URI"
echo "staged $TARGET"
echo "pointer $POINTER_URI:"
gcloud storage cat "$POINTER_URI"
