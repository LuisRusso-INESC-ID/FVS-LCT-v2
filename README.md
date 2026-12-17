# FVS-LCT-v2

Simulated annealing for the undirected Feedback Vertex Set
problem with a dynamic-forest interface: code, data and
results for the paper "Cycle-Aware Moves for Feedback Vertex
Set: Simulated Annealing with a Dynamic-Forest Interface"
(L. M. S. Russo, in preparation).

The forest is kept behind the interface of the link-cut tree
library [LCT](https://github.com/LuisRusso-INESC-ID/LCT),
included as the submodule `lct`, with two implementations:
parent pointers (`fvs_ptr`) and splay-based link-cut trees
(`fvs_splay`).

## Layout

- `src/fvs.c`: the moves (random, optimal and neighbour
  repair) under the schedule of the 2023 paper or, with `-s`,
  the schedule of SALS.
- `src/sals.c`: our reimplementation of SALS (Qin and Zhou,
  2014); built with `-DMEASURE` as `sals_meas`, it also counts
  the removals of sampled steps.
- `src/idts.c`: our reimplementation of IDTS (Sun et al.,
  2023).
- `src/fvsgraph.h`, `src/legal.h`: shared graph code,
  reductions and the legal list.
- `src/*_nt*`: wrappers that fix the schedule parameters;
  `src/extra`: helper scripts for the early results.
- `src/run_quality.sh`, `src/run_steps.sh`: batch runners
  with time and step budgets; `src/score.py` scores results.
- `src/gen.py`: generator of the synthetic graphs.
- `data/`: instance lists, step budgets, known optima, a
  script that fetches the PACE 2016 instances and one that
  generates the synthetic graphs (`get_synthetic.sh`).
- `results/`: the raw results used in the paper.

## Build

    git clone --recursive \
      https://github.com/LuisRusso-INESC-ID/FVS-LCT-v2
    cd FVS-LCT-v2
    data/get_pace16.sh
    cd src && make all sals_meas

The pointer build needs `libbsd`.

## Single runs

    ./fvs_ptr -s -r ../data/pace16/public/084.graph rand 8 t9 \
      0.99 500 50

runs the random repair (`rand`; also `opt`, `nbr`) with
reductions (`-r`) and the SALS schedule (`-s`), seed 8, for
9 s of CPU time (`t9`; `sN` gives N steps), with alpha 0.99,
Nt 500 and Nfail 50. `./sals -r FILE x SEED t9 0.99 5000 50`
runs SALS. Each run prints one line of `key=value` fields,
including `best`, the size of the feedback vertex set, and
`valid`, which is 1 when the set was checked against the
original graph.

## Reproducing the results

Run from `src/`. Each runner prints rows without a header;
prepend the first line of the corresponding results file.
`S="8 9 10 11 12"` gives the evaluation seeds; seeds 3-7 were
used for tuning.

Time budgets (`run_quality.sh`):

    # cpu_hyb_s8to12, cpu_hybsplay_s8to12, abl_hyb5000_s8to12
    MOVES="opt rand" SEEDS="$S" BIN=hyb_nt500 ./run_quality.sh t9
    MOVES="opt rand" SEEDS="$S" BIN=hyb_splay_nt500 \
      ./run_quality.sh t9
    MOVES="opt rand" SEEDS="$S" BIN=hyb_nt5000 ./run_quality.sh t9
    # cpu_nbr_s8to12
    MOVES=nbr SEEDS="$S" BIN=hyb_nt500 ./run_quality.sh t9
    # cpu_sals5k_s8to12, abl_sals500_s8to12
    MOVES=sals SEEDS="$S" BIN=sals_nt5000 ./run_quality.sh t9
    MOVES=sals SEEDS="$S" BIN=sals_nt500 ./run_quality.sh t9
    # cpu_idts_s8to12, cpu_sa2023_s8to12
    MOVES="idts idtsP" SEEDS="$S" BIN="idts -r" ./run_quality.sh t9
    MOVES=rand SEEDS="$S" BIN="fvs_ptr -r" ./run_quality.sh t9
    # long_hyb500_t60, long_sals5000_t60
    LIST=../data/long_list.txt MOVES=rand SEEDS="$S" \
      BIN=hyb_nt500 ./run_quality.sh t60
    LIST=../data/long_list.txt MOVES=sals SEEDS="$S" \
      BIN=sals_nt5000 ./run_quality.sh t60

Step budgets (`run_steps.sh`, budgets in
`data/equal_steps.txt`):

    # eq_hyb500, eq_sals500, eq_sals5000
    SEEDS="$S" BIN=hyb_nt500 ./run_steps.sh
    MOVES=sals SEEDS="$S" BIN=sals_nt500 ./run_steps.sh
    MOVES=sals SEEDS="$S" BIN=sals_nt5000 ./run_steps.sh
    # meas2_sals500, meas2_sals5000
    MOVES=sals SEEDS="$S" BIN=meas_nt500 ./run_steps.sh
    MOVES=sals SEEDS="$S" BIN=meas_nt5000 ./run_steps.sh

The paper's runs used `PAR=6` on an Intel Core i3-1315U.
Budgets are CPU time, so time-budgeted results depend
slightly on the machine; step-budgeted runs (`run_steps.sh`)
are deterministic. `meas_sals500` and `meas_sals5000` come
from an earlier version of the instrumentation that sampled
accepted steps only; they are superseded by `meas2_*`.

Synthetic graphs (`rnd_*` and `grid_*` results): first run
`../data/get_synthetic.sh`, then run, with B=t9 and
SEEDS="8 9 10 11 12", and with B=t60 and SEEDS="8 9 10":

    export PACE=../data/synthetic SEEDS
    L=../data/random_list.txt
    LIST=$L MOVES=rand BIN=hyb_nt500 ./run_quality.sh $B
    LIST=$L MOVES=rand BIN=hyb_splay_nt500 ./run_quality.sh $B
    LIST=$L MOVES=sals BIN=sals_nt5000 ./run_quality.sh $B
    LIST=$L MOVES=sals BIN=sals_nt500 ./run_quality.sh $B
    L=../data/grid_list.txt
    LIST=$L MOVES="rand opt" BIN=hyb_nt500 ./run_quality.sh $B
    LIST=$L MOVES="rand opt" BIN=hyb_splay_nt500 \
      ./run_quality.sh $B
    LIST=$L MOVES=sals BIN=sals_nt5000 ./run_quality.sh $B

To score, for example:

    python3 score.py ../results/cpu_hyb_s8to12.csv:rand \
      ../results/cpu_sals5k_s8to12.csv:sals

## Data and licenses

The code is under the MIT license (`LICENSE`). The PACE 2016
instances come from https://github.com/ckomus/PACE-fvs. The
known optima in `data/optima` come from the solver of Iwata
and Imanishi (https://github.com/wata-orz/fvs, MIT) and the
experiments of Kiljan and Pilipczuk
(github.com/karek/FeedbackVertexSet-Experiments,
BSD-3-Clause); their licenses are in the same folder.
