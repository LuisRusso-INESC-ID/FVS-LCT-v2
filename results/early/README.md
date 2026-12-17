# Early and superseded results

Runs made before the final protocol (SALS schedule, CPU-time
budgets, seeds 8-12). Kept for the record; the paper does not
use them directly. Unless noted, budgets are 9 s of wall time.

- `quality_t9` (rand, opt), `quality_mix_t9` (mix) and
  `quality_all_t9` (all three): the 2023 schedule without
  reductions, seeds 1-2.
- `quality_red_t9`: the same with reductions (`-r`).
- `quality_red_s3to7`, `quality_red_s8to12`: rand and opt with
  reductions on tuning and fresh seeds; source of the density
  rule (move `auto`).
- `quality_sals_s3to7`, `quality_sals5k_s3to7`: SALS at
  Nt=50 and Nt=5000 on the tuning seeds.
- `quality_idts_s3to7`: the original IDTS code (not included
  here) through `src/extra/idts_run.py`.
- `quality_hyb_s8to12`, `quality_sals5k_s8to12`: first runs of
  the hybrid and SALS on seeds 8-12 with wall-time budgets;
  the SALS file is partial. Superseded by `results/cpu_*`.
- `lct_steps4`: splay against pointer LCT at a fixed number
  of steps (4|V|), one seed, timing only.
- `steps_t9`, `long_t60`: steps per second at 9 s (seed 13),
  and 60 s runs on `data/long_list.txt` (seeds 13-14), 2023
  schedule with reductions.
- `red_stats.txt`: vertices before and after the reductions.

The scripts in `src/extra` produced the summaries of these
files.
