#!/bin/sh
set -eu
source_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
lean --version
exec lean -j1 "$source_dir/ProjectedStrainSobolev.lean"
