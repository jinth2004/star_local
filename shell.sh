#!/usr/bin/env bash
# Mounts this repo at /work in the STAR software container. Always start in /work
# so macros (e.g. run_AP_toy.C) and paths like output_ana.root resolve correctly.
set -euo pipefail
docker run --rm -v "${PWD}:/work" -w /work -it ghcr.io/star-bnl/star-sw:SL20c \
  bash -lc 'cd /work && exec bash'
