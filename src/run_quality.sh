#!/usr/bin/bash
# Budget $1 (default t9, 9 s of CPU) for wrapper or binary BIN,
# moves MOVES and seeds SEEDS on all PACE 2016 instances in PACE;
# PAR runs in parallel. LIST, a file of instance names such as
# hidden/10.graph, limits the set. Run from src/.
P=${PACE:-$(dirname "$0")/../data/pace16}
B=${1:-t9}
L=$(sed "s#^#$P/#" ${LIST:-/dev/null})
for f in ${L:-"$P"/public/*.graph "$P"/hidden/*.graph}; do
  for mv in ${MOVES:-rand opt}; do
    for sd in ${SEEDS:-1 2}; do echo "$f $mv $sd"; done
  done
done | xargs -P ${PAR:-4} -L 1 bash -c \
  'r=$(./${BIN:-fvs_ptr} $0 $1 $2 '"$B"' \
     | sed -E "s/[a-zA-Z]+=//g; s/ /,/g")
   echo "$(basename $(dirname $0))/$(basename $0),$1,$2,$r"'
