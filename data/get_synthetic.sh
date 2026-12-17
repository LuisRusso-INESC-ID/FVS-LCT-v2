#!/usr/bin/bash
# Generate the synthetic graphs into data/synthetic and the lists
# random_list.txt (random graphs) and grid_list.txt (grids).
cd "$(dirname "$0")" || exit 1
G=../src/gen.py
gen(){ mkdir -p synthetic/$1; python3 $G $1 $2 $3 $4 \
  > synthetic/$1/n$2_p$3_s$4.graph; echo $1/n$2_p$3_s$4.graph; }
for n in 10000 100000; do
  for s in 1 2; do
    for c in 3 5 10; do gen er $n $c $s; done
    for d in 3 4 5; do gen rrg $n $d $s; done
  done
done > random_list.txt
for n in 10000 100000; do
  for w in 2 3 4; do gen grid $n $w 1; done
done > grid_list.txt
