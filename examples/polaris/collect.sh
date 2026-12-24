#!/bin/bash
# Packs what is needed to check a run (decks, logs, small results) into
# NAME.tar.gz next to the run folder:  collect.sh RUN_FOLDER
set -e
cd "$1"; N=$(basename "$PWD")
find . -type f \( -name input_deck -o -name '*.log' -o -name 'upic_*.o*' -o -name fv_ele.dat -o -name moments_x.bin \
   -o -name lineouts.bin -o -name es_energy.dat -o -name 'U*.dat' \) -size +0 -print0 |
   tar --null -T - --transform "s,^\./,$N/," -czf "../$N.tar.gz"
ls -lh "../$N.tar.gz"
