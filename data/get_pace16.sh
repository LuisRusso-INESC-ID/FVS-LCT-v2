#!/usr/bin/bash
# Fetch the PACE 2016 FVS instances (public and hidden) into
# data/pace16, at the commit used in the experiments.
cd "$(dirname "$0")" || exit 1
[ -d pace16 ] || git clone https://github.com/ckomus/PACE-fvs pace16
git -C pace16 checkout -q 7d0b1580bd5bacd1efde625abc461240d9095609
