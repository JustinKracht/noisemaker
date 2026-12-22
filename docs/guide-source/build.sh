#!/bin/sh
set -eu

guide_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
docs_dir=$(dirname -- "$guide_dir")
repo_dir=$(dirname -- "$docs_dir")

pandoc "$repo_dir/.github/methods.md" --standalone --mathml \
  --metadata pagetitle="Methods guide" -o "$docs_dir/noisemaker-methods.html"
