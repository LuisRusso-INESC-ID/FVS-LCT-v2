#!/usr/bin/bash
# Fixed steps (identical moves): splay vs pointer LCT, both moves,
# one seed, all PACE 2016 instances, sequential for clean timing.
P=${PACE:-$(dirname "$0")/../data/pace16}
echo "inst,move,lct,V,E,mv,best,tbest,time,ops,valid"
for f in "$P"/public/*.graph "$P"/hidden/*.graph; do
  i=$(basename $(dirname "$f"))/$(basename "$f")
  for mv in rand opt; do
    for b in splay ptr; do
      echo "$i,$mv,$b,$(timeout 900 ./fvs_$b "$f" $mv 1 4 \
        | sed -E 's/[a-zA-Z]+=//g; s/ /,/g')"
    done
  done
done
