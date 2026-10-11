#!/usr/bin/env bash
# Fetch the pinned CLASS4GL numerical core used by the mixed-layer experiment (only needed to rerun the model).
set -e
mkdir -p vendor
[ -d vendor/class4gl/.git ] || git clone https://github.com/hendrikwout/class4gl.git vendor/class4gl
git -C vendor/class4gl checkout 324f7671
echo "CLASS4GL core ready at vendor/class4gl (commit 324f7671)"
