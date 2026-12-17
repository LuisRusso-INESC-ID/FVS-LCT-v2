#!/usr/bin/bash
# Equal step budgets: each instance of equal_steps.txt gets the
# mean steps of the hybrid rand move at 9 s; seeds SEEDS, PAR
# runs in parallel, wrapper BIN, moves MOVES.
P=${PACE:-$(dirname "$0")/../data/pace16}
while read -r g k; do
  for mv in ${MOVES:-rand}; do
    for sd in ${SEEDS:-1 2}; do echo "$P/$g $mv $sd s$k"; done
  done
done < "${STEPS:-$(dirname "$0")/../data/equal_steps.txt}" \
  | xargs -P ${PAR:-4} -L 1 bash -c \
  'r=$(./${BIN:-fvs_ptr} $0 $1 $2 $3 \
     | sed -E "s/[a-zA-Z]+=//g; s/ /,/g")
   echo "$(basename $(dirname $0))/$(basename $0),$1,$2,$r"'
