# Pre-registered rerun: 28 instance–size pairs

This directory sets up a confirmatory rerun, on fresh random seeds, of the (instance, disjunction size)
pairs that the screen of the saved `bb0bb` results flagged as VPCs making Gurobi faster (13 pairs) or
slower (15 pairs). The plan below is fixed before any run; `analyze_rerun.py` implements it as written.

Files:
- `pairs.csv`: the 28 pairs, with the screen's numbers for reference.
- `prepare_rerun.sh`: writes the job list, one command per pair (both arms, 20 seeds).
- `run_rerun.sh`: runs a job list with GNU parallel, each job pinned to its own core (`pin_run.sh` is its helper).
- `run_test.sh` and `pairs_test.csv`: a short end-to-end test (5 small jobs, 2 seeds) to run first.
- `baseline_check.sh` and `compare_baseline.py`: a no-cut-only check of the 28 pairs on 2 seeds under
  Gurobi 14, compared with the screen's Gurobi 10 times (see [Gurobi version](#gurobi-version)).
- `analyze_rerun.py`: reads the new results and applies the tests below (`--setup solgiven` for the
  second setup).
- `check_solgiven.py` and `compare_setups.py`: for the second, secondary setup, which gives Gurobi the
  optimal solution (see [Second setup](#second-setup-optimal-solution-given)): a check of the stored optima
  and solution files before it runs, and a per-pair comparison of the two setups after.
- `requirements.txt`: the Python packages the two analysis scripts need.

Quick start (details in [Setup and running](#setup-and-running)):
```
export VPC_DIR=/path/to/vpc                    # this repository, on branch claude/vpc-rerun-28
cd $VPC_DIR && make release GUROBI_DIR=... GUROBI_LINK=gurobi140   # Gurobi 14; see "Build" below
python3 -m pip install --user -r $VPC_DIR/scripts/rerun28/requirements.txt   # numpy, pandas, scipy (or a venv, or distro packages)
$VPC_DIR/scripts/rerun28/run_test.sh           # about 5 minutes; must end with "Test passed"
$VPC_DIR/scripts/rerun28/baseline_check.sh     # no cuts, 2 seeds, up to about 4 h; look at the flags
cd /where/the/job/list/should/go
$VPC_DIR/scripts/rerun28/prepare_rerun.sh      # writes job_list_rerun28.txt
nohup $VPC_DIR/scripts/rerun28/run_rerun.sh -c 0,2,4,6,8,10 job_list_rerun28.txt > run_rerun.out 2>&1 &
python3 $VPC_DIR/scripts/rerun28/analyze_rerun.py $VPC_DIR/results/<date>/rerun28
# Second setup (secondary), after the primary run has finished:
$VPC_DIR/scripts/rerun28/prepare_rerun.sh -S solgiven -p $VPC_DIR/results/<date>/rerun28   # writes job_list_rerun28-solgiven.txt
nohup $VPC_DIR/scripts/rerun28/run_rerun.sh -c 0,2,4,6,8,10 job_list_rerun28-solgiven.txt > run_solgiven.out 2>&1 &
python3 $VPC_DIR/scripts/rerun28/analyze_rerun.py $VPC_DIR/results/<date2>/rerun28-solgiven --setup solgiven \
    --primary $VPC_DIR/results/<date>/rerun28
python3 $VPC_DIR/scripts/rerun28/compare_setups.py rerun28_results.csv rerun28-solgiven_results.csv
```

## Where the pairs come from

Screen data: `results/saved/vpc-bb0bb.csv` (7 seeds, `random_seed=628`, Gurobi 10.0.3, vpc `#b1d6e0d`).
Instances: the `plots.ipynb` selection with timing data (282 instances), kept if the mean no-cut time over
the 7 seeds is at least 10 s (114 instances). For each instance and each disjunction size with cuts, a
paired Wilcoxon signed-rank test on log B&B time over the 7 shared seeds; per instance, the size with the
smallest one-sided p-value (ties broken by the larger effect), Bonferroni over the number of sizes tried.

- **Faster set (13):** one-sided "VPC faster", Bonferroni p < 0.05 (11 pairs), plus neos-911970 (d=8,
  8.4x) and neos-911880 (d=4, 5.0x), added on effect size; their no-cut runs often hit the 3600 s limit.
  - VPC gain survived generation time in the screen: ns2081729 d32, gmu-35-40 d32, icir97_tension d64,
    rococoC10-001000 d8, prod1 d32, seymour1 d4.
  - Gain lost to generation time: 30n20b8 d4, neos-538916 d64, neos-1330346 d8, bc d16, neos-1616732 d64.
- **Slower set (15):** one-sided "VPC slower", same rule: bienst2 d32, cov1075 d64, gen-ip021 d64,
  gen-ip036 d64, gmu-35-50 d16, graphdraw-domain d16, iis-100-0-cov d64, iis-bupa-cov d32, lrn d2,
  mas074 d32, mcsched d64, mik-250-1-100-1 d32, neos-1595230 d64, newdano d64, ns1830653 d64.

The screen selected these pairs from the same data it tested them on, so its p-values are not evidence on
their own. The rerun is the test.

## Runs

- Settings: the `bb0bb` mode of `scripts/prepare_batch.sh` (`--bb_mode=11`, `--bb_strategy=536`,
  `--rounds=1`, `-t 3600`, same cut-generation options), at the pair's disjunction size only.
- Seeds: `--random_seed=7919 --bb_runs=20`. The code uses seed `7919 * (run + 1)`, so the seeds are
  7919, 15838, ..., 158380; none repeats the screen's 628, ..., 4396.
- Pairing: each command runs both arms (no cuts, then with VPCs) on every seed. The cuts are generated
  once per command; partial tree and PRLP do not use the seed. The cuts can still differ from the
  screen's, because PRLP time limits use CPU time (issue #54), so the rerun tests the pair, not the exact
  cut set. `analyze_rerun.py` reports the new generation time and number of cuts next to the screen's.
- B&B time limit: 3600 s, except 7200 s for neos-911970 and neos-911880 (the same limit for both arms).
  Their no-cut arm hit 3600 s in 5 of 7 and 2 of 7 screen runs; at 3600 s most of their seeds would be
  censored.
- Cuts saved: each job also writes its cuts to `vpc-rerun28.cuts.gz` in its folder (`--save_cuts`), after
  generating them and before B&B, for the [second setup](#second-setup-optimal-solution-given). This does
  not change the run. If the file cannot be written (e.g., a full disk), the code stops the job with an
  error, so check the free space before starting (the files are small: one row per cut).
- Gurobi 14, single-threaded (the code sets `Threads=1`); the screen used Gurobi 10.0.3 (see
  [Gurobi version](#gurobi-version)). Each job runs on one P-core of its own (see [Cores](#cores)).
  `analyze_rerun.py` reports the Gurobi and vpc versions it finds and flags any setting that differs from
  this plan, including a Gurobi version other than 14.

## Gurobi version

The screen's results were run with Gurobi 10.0.3, and the 28 pairs were picked from them. The rerun uses
Gurobi 14. The pairs and the test are still fixed before any Gurobi 14 run, so the test is still
pre-registered, but it now asks a slightly different question: do VPCs make Gurobi 14 faster (or slower) on
these pairs? A pair that does not confirm may mean the effect was noise in the screen, or that Gurobi 14
behaves differently on that instance; the rerun cannot tell those apart.

What may change from the screen:
- No-cut times. Gurobi 14 may solve some of these instances much faster or slower than 10.0.3, so the
  screen's no-cut means are only a guide. An instance that now solves in a few seconds tells us little,
  and one that now times out in most runs will be censored in the no-cut arm.
- The time limits. The 7200 s limit for neos-911970 and neos-911880 was chosen because their no-cut arm
  timed out at 3600 s under Gurobi 10. Under Gurobi 14 that may no longer fit: too long if they now solve
  quickly, too short if they still time out at 7200 s. The same applies, less sharply, to the 3600 s
  pairs with screen times near the limit (newdano's VPC arm, cov1075).
- The compute estimate below, which comes from Gurobi 10 times.

So before the full run, run `run_test.sh` (checks the setup), then `baseline_check.sh`, which runs only the
no-cut arm (no cut generation) of all 28 pairs on the rerun's first 2 seeds at the pre-registered limits and
compares with the screen (`compare_baseline.py`). It flags a pair when a run hit the time limit (`timeout`),
took under 10 s (`<10s`, the screen's selection threshold), or when the mean moved by more than 3x from the
screen's (`x3`). It takes about 7.5 core-hours by the screen's times; wall time is at most about 4 h, set
by neos-911970 (2 runs at up to 7200 s). Its seeds are the rerun's seeds 1 and 2, so the numbers are a
preview of those runs, not extra data for the test.

If the check flags pairs, decide what to do about them (keep, change a time limit, drop) before the full
run and write the change into `pairs.csv` and this README, so the plan stays fixed before the data. The
check looks only at no-cut times, so it does not peek at the VPC arm.

Code changes for Gurobi 14: none were needed. The code uses only long-stable parts of the Gurobi C++ API
(`GRBEnv`, `GRBModel`, `GRBCallback` with `MIPNODE`/`MIP` callbacks and `addCut`, `Threads`, `Seed`,
time and node limits, `Runtime`, `ObjVal`, `ObjBound`, `SolCount`). Gurobi's release notes for 11, 12, 13
and 14 remove or rename none of these
([changes](https://docs.gurobi.com/projects/optimizer/en/current/reference/releasenotes/changes.html)).
Not built against Gurobi 14 here, so `run_test.sh` is the first real check.

## Code version

The screen ran vpc `#b1d6e0d` (2024-01-20). This branch is newer `main` plus bug fixes, so the rerun tests
each pair under the current code and its cuts need not match the screen's. It includes changes to the partial
tree and cut generation (for example `8d55559`, which re-solves parent nodes with `initialSolve`).

Fixes merged here that can change the cuts in these runs:
- Cut-generation time limit (#53, `claude/enforce-cut-gen-timelimit`): neos-1330346 d8 spent 3641 s generating
  cuts in the screen and will now stop at 3600 s, possibly with fewer than its 5 cuts.
- Partial tree (#55, `79ba213`): provisional prune-by-integrality is reconciled with Cbc's decision, and Cbc's
  incumbent is kept, so leaves and their bounds can change.
- Partial tree (#56, `2c445f5`): Cbc's earlier default gap tolerances are restored, so the partial tree proves
  optimality instead of stopping at a 1e-4 relative gap.
- CglVPC retry check (#59, `77c9e66`): a successful re-solve no longer aborts cut generation.

Fixes that do not touch the Gurobi path used here: Cbc permutation in B&B tests (#47-#51), `--bb_mode` (#52),
temporary MPS copies (#60, `55cc845`).

Three more fixes to `src/test/GurobiHelper.cpp` were made on this branch for the rerun (not yet on `main`):
- Cuts are added at the first root callback whose node relaxation is optimal. Before, they were added only
  if the very first root callback was optimal; otherwise the VPC arm ran without its cuts. If no root
  callback is ever optimal (e.g., solved in presolve), the run prints a warning that the cuts were not
  added.
- When Gurobi stops (for example, at the time limit) with no feasible solution, the objective is recorded
  as infinity with a warning, instead of throwing, which ended the job and lost all of its seeds.
- A cut that Gurobi rejects in the user cut callback (an exception from `addCut`), or that has a NaN or
  infinite coefficient or right-hand side, is skipped and counted, instead of ending the job (#107); the
  other cuts are still added. The run prints a warning `Gurobi: k of N cuts could not be added (first
  error: ...)`, and k is logged in the results columns `... NUM_CUTS_NOT_ADDED` (e.g.,
  `ALL REF+V NUM_CUTS_NOT_ADDED`, one value per seed).

`analyze_rerun.py` counts these warnings in each job's `log.out` (including the `cuts could not be added` and `lazy copies could not be added`
warnings) and flags a pair whose `NUM_CUTS_NOT_ADDED` columns are non-zero; it reports them in `notes`.
They do not change the test: a VPC run without all of its cuts still counts as a VPC run, as the plan
tests the pair.

The `NUM_CUTS_NOT_ADDED` columns are inserted in the middle of the results row, and vpc appends rows to an
existing logfile without rewriting its header (as `scripts/merge.sh` keeps the first file's header), so do
not combine results CSVs from builds before and after this change in one file.

Issue #54 (cut generation is not reproducible, because PRLP time limits use measured CPU time) is not fixed
here, on purpose. The screen ran with the same default PRLP limits, and changing them (a large
`--prlp_timelimit`, or an iteration-based limit) changes which cuts the generator produces, so the rerun
would test a different cut generator from the one that was screened. The paired test stays valid with #54
open: each job generates its cuts once and uses them for all 20 seeds of the VPC arm, and both arms run on
the same seeds. What #54 limits is the scope of the conclusion: each pair is tested with one draw of its
cuts, so a confirmed pair says these cuts helped (or hurt) on fresh seeds, not that every regeneration
would.

## Measures and tests

- Primary measure: B&B time (Gurobi `Runtime`) per seed, as `ALL REF TIME` (no cuts) and `ALL REF+V TIME`
  (with VPCs). Per seed, `delta = log(no-cut time) - log(VPC time)`.
- Test per pair: one-sided Wilcoxon signed-rank on the 20 `delta` values. Faster set: H1 is VPC faster
  (`delta > 0`). Slower set: H1 is VPC slower (`delta < 0`). Zero differences are dropped
  (`zero_method='wilcox'`). Exact p-value when there are no zeros and no ties; otherwise the normal
  approximation with continuity correction.
- Multiple testing: Holm within each set (over 13 and over 15 pairs), alpha = 0.05. A pair is confirmed
  if its Holm-adjusted p-value is below 0.05.
- Censoring: a run that reaches its time limit (time at least 99.9% of the limit) is recorded at the
  limit. If both arms hit the limit on a seed, `delta = 0` and the seed drops out. Recording a censored
  run at the limit understates the slower arm's time, which works against both alternatives, so the test
  stays conservative.
- A pair with no VPCs generated in the rerun has no B&B runs (the code skips both arms) and counts as not
  confirmed (p = 1). So does a pair whose job is missing or failed.
- Reported alongside, not part of the confirmation: geometric-mean speedup, wins out of 20, timeouts per
  arm, and the same test with VPC generation time added to each VPC run (`p_holm_incl_gen`), with its own
  Holm correction.
- Also reported, for information only (issue #154): Gurobi's work units of each run (`ALL REF WORK` and
  `ALL REF+V WORK`, the `Work` attribute). For a given seed, thread count and Gurobi version they do not
  depend on the clock speed or on other load on the machine, so `speedup_work` and `p_work` (the same test
  on work units, without Holm, over the seeds where neither run reached the time limit, since the work
  done by the limit depends on the machine) show how much of a time result could be machine noise. They need a vpc
  built at or after #154, so the primary run started on December 11 does not have them; rebuild after it
  finishes and before the second setup (and do not rebuild in the checkout it uses while it runs, since jobs
  that have not started yet launch the binary from disk). The four WORK columns come after `instname`, at
  the end of the row, so every earlier column keeps its place. A new binary that appends to a results file
  whose header an older binary wrote leaves the WORK columns out of its rows (with a warning), so the
  file stays readable.

## Compute estimate

From the screen's mean times per arm, plus generation time once per pair (times on the screen's machine,
with Gurobi 10.0.3; expect them to scale with your machine's single-core speed, and to shift under Gurobi 14;
`baseline_check.sh` gives a first look at the no-cut side):

| | Core-hours |
|---|---|
| Faster set (13 pairs) | 60 to 86 |
| Slower set (15 pairs) | 105 |
| Total | 165 to 191 |

The range comes from neos-911970 and neos-911880: their timed-out no-cut runs count as 3600 s at the low
end and 7200 s at the high end. Largest single jobs: neos-911970 about 35 h, newdano about 31 h (its VPC
arm hit 3600 s on all 7 screen seeds), cov1075 about 24 h, neos-911880 about 20 h.

Wall time is set by the longest job, because a pair cannot be split across jobs (the cuts are generated
once per job, and the seeds are fixed by `--random_seed` and `--bb_runs`). Packing the jobs longest-first:

| Jobs at a time | Wall time |
|---|---|
| 4 | 41 to 48 h |
| 6 | 31 to 35 h |
| 8 | 31 to 35 h |
| more than 8 | 31 to 35 h |

So 6 jobs finish as soon as 8 or more do. Generation time is paid once per pair, not per seed:
neos-1330346 spends about 3640 s (now capped at 3600 s) and mcsched about 3580 s generating cuts, then 20
seeds of B&B (about 12 h and 2 h).

## Second setup: optimal solution given

A second, secondary setup runs the same 28 pairs on the same 20 seeds, with the optimal solution given to
Gurobi. It was added after the plan above was fixed, so it confirms nothing; it is reported separately,
labeled secondary. It separates two ways the cuts can change B&B time: the primary setup measures the whole
solve (finding a good solution and proving it optimal); with the solution given, what is left is mostly the
proof (closing the bound). A pair that is significant in the primary setup but not here gains mainly through
the search for the solution; one that is significant only here gains on the bound side, hidden in the
primary setup by the search.

- Settings: the primary settings with `--bb_strategy=8728` (536 plus `use_best_bound`, 8192). Heuristics stay
  on, as in 536. With `use_best_bound`, the code (`src/test/GurobiHelper.cpp`) has Gurobi read
  `<solution_dir>/<collection>/<instance>_presolved_gurobi.mst.gz` as a MIP start, in both arms and on every
  seed. With the stored optimum z from `data/ip_obj.csv` (row `<instance>_presolved`) and
  t = 1e-9 * max(1, |z|) (`bestBoundTolerance`, `include/test/BBHelper.hpp`; since #136), it sets
  `Cutoff` to z + t, so Gurobi discards every solution worse than z + t (the start included), and
  `BestBdStop` to z - t, so a run stops once its bound reaches the stored value. Nothing else changes.
- Same cuts: the solgiven job of a pair loads the cuts that the primary job saved (`--load_cuts`), so both
  setups branch with exactly the same cuts. The solgiven setup therefore runs after the primary run. Its
  `VPC_GEN_TIME` is only the time to load the cuts; `analyze_rerun.py --primary` takes the generation time
  and the number of cuts from the primary run.
- Test: the same paired one-sided Wilcoxon test with Holm within each set, and the same censoring; the
  output is labeled secondary, and its "confirmed" column only means Holm p < 0.05.
- The stored optimum has to be right to within t. A stored value better than the true optimum (lower, for a
  minimization model) by more than t makes the cutoff remove the optimum, and every run ends with no solution
  (`CUTOFF_NO_SOL` = 1 in the results). A start worse than the stored value by more than t is rejected by the
  cutoff, and the runs have to find a solution themselves. A stored value worse than the optimum changes
  nothing: the cutoff keeps the optimal start, and `BestBdStop` never fires before optimality is proven
  (Gurobi's own 1e-4 gap stop ends the run).
- Checks before it runs: `prepare_rerun.sh -S solgiven` fails, and writes no job list, if a pair's `.mst`
  file or saved cut file is missing; each job checks both files again when it starts and fails with the
  reason in its `log.out`. It also runs `check_solgiven.py`, which computes the objective value of each start
  on the presolved model (from the `.mps` file) and compares it with the stored optimum, using the same t as
  the code (issue #149). Its flags stop `prepare_rerun.sh`: no usable stored value, a value marked `*` (best
  found, not proven; #112), a start worse than the stored value by more than t (start not optimal, or stored
  value too good; either breaks the runs), a start naming variables the model does not have, and a stored
  value that looks rounded (the rules of `scripts/ip_obj/build_list.py`, or the #112 list) when the start's
  value cannot be computed and the rounding could exceed t: a full unit in its last shown decimal (some stored
  values were cut off, not rounded; for a value just off an integer, at least its distance to it). In that
  case any other stored value with a decimal part gets the same test, since a value with many decimals can
  still be cut off by more than t when it is small; whole numbers are taken as exact. Of the 28
  pairs, one is above that: gmu-35-50 (stored -2607958.33, up to 0.01 off, against t = 0.0026). A check
  against its MIPLIB solution put the optimum at -2607958.329999999, within t, so its runs should be fine;
  write the exact value into its `_presolved` row, or pass `-F` once you have checked it. Its warnings are
  printed but do not stop it, because they cannot change the runs: a value that looks rounded but agrees with
  the start, a start better than the stored value (the stored value is not the optimum, but it is worse than
  it, so the cutoff keeps the start and `BestBdStop` never fires early), and a start whose value cannot be computed
  because it leaves out variables with objective coefficients. The `.mst` files hold only the integer
  variables (mas074's start gives 147 of its 148 columns), and Gurobi solves for the rest itself. If such a
  stored value can be off by at most t, the cutoff keeps the optimum, so it is a warning. Note that
  `scripts/ip_obj/merge_optima.py` updates the original rows of `data/ip_obj.csv`, not the `_presolved` rows
  this setup reads; the check notes when the two differ. If it flags a pair, fix the row (or the solution
  file), or pass `-F` to write the job list anyway (it overrides every flag, so read them first).
- Checks after: `analyze_rerun.py --setup solgiven` notes, per pair and arm, runs (finished or at the time
  limit) that ended with no solution under the cutoff (`CUTOFF_NO_SOL` = 1: the stored optimum is better than
  the true optimum by more than t, or the cutoff rejected the start and no solution was found; issue #151;
  their times stay in the test but are not proofs of optimality), runs that stopped with a solution and a gap
  above 1e-4 (unexpected with the cutoff), runs whose last improving solution came after 1 s and 1% of the run
  and whose final objective value is below `IP OBJ` by more than Gurobi's gap tolerance (1e-4, relative; the
  stored optimum, and so the start, was not optimal), and finished runs with a solution whose objective value
  differs from `IP OBJ`. A late improvement that ends closer to `IP OBJ` is treated as within Gurobi's
  feasibility and integrality tolerances and is not counted (issues #147 and #157; the 1e-4 is a convention
  borrowed from MIPGap, and the code's 1e-9 tolerance for `Cutoff` and `BestBdStop` is unchanged); so a run
  that did not use its start but still ended at the stored optimum is not flagged either. It also checks that
  the cut count matches the primary run.
- Compare: `compare_setups.py` puts the two results tables side by side: speedups, Holm p-values, timeouts,
  how much the start alone sped up each arm, and a category per pair: `both`, `primary` (significant
  without the start only), `solgiven` (with the start only) or `neither`.
- Exploratory (not pre-registered; issue #159): `explore_rerun.py PRIMARY_DIR --solgiven SOLGIVEN_DIR` writes,
  per pair and setup, for B&B time, time with generation time and work units: the geometric-mean speedup with
  an approximate bootstrap 95% CI over seeds, the Hodges-Lehmann speedup, the raw one-sided p in the
  pre-registered direction, and a two-sided Wilcoxon p with Holm over all pairs with data, so pairs that moved
  against the screen's direction count (`rerun28_explore.csv`). It also writes, per set, the average speedup
  across the pairs with two bootstrap CIs (two-level, for pairs like these; seeds only, for these exact pairs),
  with and without pairs that hit the time limit (`rerun28_explore_pooled.csv`). Its `confirmed` column
  (primary only) repeats `analyze_rerun.py`'s pre-registered result, which stays the headline. Work units leave
  out seeds at the time limit, so read them with care on pairs with timeouts. Takes about half a minute with
  the default 10000 resamples.
- Compute: at most about the primary run's B&B time, that is up to about 160 to 190 core-hours and 31 to
  35 h of wall time on 6 jobs (neos-911970 and neos-911880 keep their 7200 s limits), with no cut
  generation. Probably much less, since Gurobi no longer has to find the solution, and no-cut runs that hit
  the limit in the primary run may finish. Running both setups one after the other takes up to about 2.5 to
  3 days of wall time on 6 P-cores.

## Setup and running

### Build

The rerun needs the `Release` build of this branch with Gurobi 14 and Cbc built with `SAVE_NODE_INFO`, as
in the main [README](../../README.md#installation). Gurobi 14 needs GCC 8.5 or later.

1. Check out this branch: `git fetch origin && git checkout claude/vpc-rerun-28`, and set
   `export VPC_DIR=/path/to/vpc`.
2. If Cbc is not built yet, run `setup/install_coin.sh` (it builds Cbc with `SAVE_NODE_INFO` under
   `$VPC_DIR/lib/Cbc-trunk`).
3. Build with `make release`. The `Makefile` picks the Gurobi and Cbc paths by user name and host name; for
   user `akazachkov` on Linux, any host other than `ISE-D41L3Q3` and the `rupert*` machines gets the
   HiPerGator settings (`gurobi95`, `$GUROBI_LOCAL`), and `ISE-D41L3Q3` and `rupert*` get Gurobi 10
   (`gurobi100`). None of these is Gurobi 14, so set the paths on the command line, which overrides the
   `Makefile`:
   ```
   make clean
   make release GUROBI_DIR=/path/to/gurobi14/linux64 GUROBI_LINK=gurobi140 COIN_OR=/path/to/Cbc-trunk
   ```
   `GUROBI_DIR` is the `linux64` directory of your Gurobi 14 install (it holds `include/` and `lib/`).
   `GUROBI_LINK` is the name of the library in `$GUROBI_DIR/lib` without `lib` and `.so`: check with
   `ls $GUROBI_DIR/lib/libgurobi*.so`; for 14.0 it should be `libgurobi140.so`, hence `gurobi140`.
   `make clean` makes sure nothing built against Gurobi 10 is reused.
   If linking fails with undefined references to `GRB...` C++ symbols, rebuild Gurobi's C++ library with
   your compiler: `cd $GUROBI_DIR/src/build && make && cp libgurobi_c++.a ../../lib/`.
   `make release` prints `GUROBI_DIR` and `GUROBI_LINK`; check that they point to Gurobi 14.
4. The binary finds the Gurobi library at run time through `LD_LIBRARY_PATH` (the `Makefile` sets no
   rpath for it), so put Gurobi 14's `lib` first, and make sure no Gurobi 10 `lib` comes before it:
   `export LD_LIBRARY_PATH=/path/to/gurobi14/linux64/lib:$LD_LIBRARY_PATH`. Put this (and `GUROBI_HOME`
   and the license, `GRB_LICENSE_FILE`, if needed) in the shell that runs the jobs. A Gurobi 10 license
   does not cover 14.
5. Check: `$VPC_DIR/Release/vpc -f $VPC_DIR/test/bm23.mps -d 2 --bb_runs=1 --bb_mode=11 --bb_strategy=536`
   should print `Running B&B with Gurobi` for both arms and, at the end, `Gurobi Version: 14.` followed by
   the minor and technical release digits with no dot between them (for example `Gurobi Version: 14.01`
   for 14.0.1). `run_test.sh` fails if the
   version is not 14.

### Instances

`prepare_rerun.sh` looks for each instance at `<instance_dir>/<path>.mps` (or `.mps.gz`, `.mps.bz2`), where
`<path>` is the `path` column of `pairs.csv` (the Gurobi-presolved instances, for example
`presolved_gurobi/miplib2017/prod1_presolved`), and `<instance_dir>` is `~/instances` unless you give `-i`.
It lists any instance it cannot find and exits with status 2, so run it once and fix the paths before
launching. Solution files (`<solution_dir>/<subdir>/<instance>_gurobi.mst.gz`, `-s`, default `~/solutions`)
are optional; with strategy 536 Gurobi does not use them.

### Test first

```
$VPC_DIR/scripts/rerun28/run_test.sh [-i instance_dir] [-c 0,2,4,6,8]
```
runs 5 short jobs from `pairs_test.csv` with the rerun's settings, except 2 seeds, a 600 s B&B limit and a
600 s cut-generation limit: prod1 d32, seymour1 d4, mik-250-1-100-1 d32, lrn d2, and prod1 d2 with a 5 s B&B
limit to exercise the time-limit path. It takes a few minutes on 5 cores. It checks that each job wrote its
results row, that Gurobi 14 ran both arms, and that VPCs were generated; lists any errors and warnings from
the logs; and runs `analyze_rerun.py` on the output. It should end with `Test passed`. The p-values from
2 seeds mean nothing; the point is that times, cut counts and generation times are filled in. Results go
to `$VPC_DIR/results/rerun28-test` (`-o` to change).

A second part then runs the same 5 jobs in the [second setup](#second-setup-optimal-solution-given), loading
the cuts the first part saved; it needs the `.mst` files of prod1, seymour1, mik-250-1-100-1 and lrn under
the solution directory (`-s`). The two parts get separate verdicts; `-P` skips the second part.

Before both parts, it runs one job the way `baseline_check.sh` does (prod1, no cuts, 2 seeds, under a minute)
and checks that B&B ran and that `compare_baseline.py` passes on it, so that a baseline check that would
measure nothing fails here first (issue #145). It has its own verdict; `-B` skips it.

### Baseline check

```
nohup $VPC_DIR/scripts/rerun28/baseline_check.sh [-i instance_dir] [-c 0,2,4,6,8,10] > baseline_check.out 2>&1 &
```
runs the no-cut arm only (`--rounds=0 --bb_mode=1 -d0`, no cut generation) of all 28 pairs, 2 seeds, at the
pre-registered time limits, then `compare_baseline.py`, which prints one line per pair (new times, screen
mean, ratio, flags) and writes `baseline28_compare.csv`. See [Gurobi version](#gurobi-version) for what
the flags mean and what to do about them. Results go to `$VPC_DIR/results/baseline28` (`-o` to change).
The jobs pass `-d0` because with `-d` > 0 and no cuts, vpc skips B&B altogether, no-cut arm included
(issue #145); the job folders keep the pair's `d` in their names. The script ends with
`Baseline check FAILED` and exits 1 if preparing the job list failed, any job failed, or any pair has
missing or incomplete no-cut times (flags `missing`, `no times`, `too few times`).

### Cores

Timing comparisons need every job on the same kind of core, alone on it. The i9-13900K has 8 P-cores (with
hyperthreading, 16 logical CPUs) and 16 E-cores (one logical CPU each). E-cores are much slower per
thread, and two jobs on the two hyperthreads of one P-core slow each other down.

- Check the numbering with `lscpu -e=CPU,CORE,MAXMHZ`. On Linux the P-core threads are usually CPUs 0-15,
  in sibling pairs (0 and 1 share core 0, 2 and 3 share core 1, ...), with the higher `MAXMHZ`; the
  E-cores are CPUs 16-31.
- Recommended: **6 jobs on 6 P-cores, one thread each**: `-c 0,2,4,6,8,10`. That finishes in the same
  31-35 h as 8 jobs (the longest job sets the wall time), keeps two P-cores free for anything else you
  run, and runs the busy P-cores a little cooler, so they hold higher clocks.
- `-c 0,2,4,6,8,10,12,14` (the default, one thread on each of the 8 P-cores, as `prepare_batch.sh`
  pinned the screen) gives the same wall time with less headroom.
- Do not use the E-cores (16-31) or both threads of a P-core for these jobs. A pair's two arms always
  run on the same core, so a slow core would not bias a pair's comparison by itself, but it would
  stretch that job's wall time and make its times hard to compare with the screen's.
- Avoid other heavy work on the machine while it runs, including on the E-cores: it shares the cache,
  memory bandwidth and power budget and slows the P-cores.

`run_rerun.sh` uses GNU parallel (`sudo apt install parallel`) and pins the job in slot *k* to the *k*-th
CPU of `-c` with `taskset`, so no two jobs share a CPU. `-j` sets fewer jobs than CPUs; `-c none -j N`
turns pinning off.

### Clock log

The cores of one machine do not always run at the same clock, and the same core can switch between fast and
slow periods. So each job logs the clock of its own CPU (issue #153). The command that
`prepare_rerun.sh` writes runs vpc under `clock_log.sh`, which reads the job CPU's
`/sys/devices/system/cpu/cpuN/cpufreq/scaling_cur_freq` (or `/proc/cpuinfo` where that is missing) every
second, from another CPU, into `cpufreq.csv` (`epoch,cpu,khz`) in the job folder, and writes
`cpufreq_summary.csv` (min, mean and max MHz over the job) when the job ends. The sampler never runs on a
job's CPU or its hyperthread sibling: `run_rerun.sh` picks the highest-numbered online CPU that no job uses
(an E-core on the i9-13900K), or the CPU given with `-s` (`-s 16`); `-s none` turns the log off. One read a
second from an idle core costs the jobs' cores nothing measurable. `CLOCK_INTERVAL=5` changes the interval.

vpc also prints `B&B run wall clock start:` and `end:` around each Gurobi B&B run (in `log.out`), so
`analyze_rerun.py` gives each run its own mean and minimum clock: per pair `clock_ref_mhz` and
`clock_vpc_mhz` (mean over all samples inside that arm's runs), `clock_seeds_vpc_slower` and
`clock_seeds_ref_slower` (seeds where one arm's mean was more than 2% below the other's), a note when the
arm means differ by more than 2%, and one row per run in `<out>_clock_runs.csv`. These columns are for
information only; the pre-registered tests do not use them. The start and end lines need a vpc built
from this branch at or after #153, so a job run with an older binary gets only the per-job summary.

For a run started without the per-job log (such as the primary run started on December 11), log the CPUs
from a free core in a separate file and pass it with the joblog:
```
taskset -c 16 nohup bash -c 'echo "epoch,cpu0,cpu2,cpu4,cpu6,cpu8,cpu10"; while true; do printf "%s" "$(date +%s)"; for c in 0 2 4 6 8 10; do printf ",%s" "$(cat /sys/devices/system/cpu/cpu$c/cpufreq/scaling_cur_freq)"; done; echo; sleep 10; done' > cpufreq_rerun28.csv 2> cpufreq_rerun28.err &
python3 $VPC_DIR/scripts/rerun28/analyze_rerun.py <results_dir>/<date>/rerun28 --cpufreq cpufreq_rerun28.csv --joblog job_list_rerun28.txt.joblog
```
That gives each job's clock (from the CPU in its `cpu_id` column, over its start and end in the joblog),
not each run's. At one sample every 10 s, a run shorter than about 30 s gets two or three samples at most.

### Run

```
cd /where/the/job/list/should/go
$VPC_DIR/scripts/rerun28/prepare_rerun.sh [-o results_dir] [-i instance_dir] [-s solution_dir]
$VPC_DIR/scripts/rerun28/run_rerun.sh -n -c 0,2,4,6,8,10 job_list_rerun28.txt      # dry run
nohup $VPC_DIR/scripts/rerun28/run_rerun.sh -c 0,2,4,6,8,10 job_list_rerun28.txt > run_rerun.out 2>&1 &
```
Each job writes `vpc-rerun28.csv` and `log.out` under `<results_dir>/<date>/rerun28/NN_<instance>_d<d>/`
(default `<results_dir>` is `$VPC_DIR/results`). GNU parallel keeps a job log in
`job_list_rerun28.txt.joblog`; each job also saves its cuts as `vpc-rerun28.cuts.gz` in its own folder. If the machine stops partway, rerun the same command with `-r`: it skips the
jobs that finished successfully and reruns the others from the start. A rerun job first renames its old
`vpc-rerun28.csv` (which holds a partial row, since the code writes the row's parameters when it starts and
the results when it ends) to `vpc-rerun28.csv.prev.<time>`, and the analysis reads only `vpc-rerun28.csv`. `prepare_rerun.sh` uses the date it was run
in the results path, so keep the job list you started with, instead of regenerating it on a later day.

### Analyze

```
python3 $VPC_DIR/scripts/rerun28/analyze_rerun.py <results_dir>/<date>/rerun28 [--out rerun28_results.csv]
```
It prints one row per pair, writes the full table to `rerun28_results.csv`, and ends with how many pairs
each set confirms. It needs `numpy`, `pandas` and `scipy` (listed in `requirements.txt`; `compare_baseline.py`
needs `numpy` and `pandas`). `run_test.sh` checks for them before its analysis step.

### Second setup

After the primary run has finished (every job folder has its `vpc-rerun28.cuts.gz`), update this branch and
rebuild vpc (see Build) so the second setup gets the per-run clock times. Do not pull or rebuild in the
checkout the primary run uses while it is still running: jobs that have not started yet launch the binary
from disk, so a rebuild would change the code partway through the run.
```
cd /where/the/job/list/should/go
$VPC_DIR/scripts/rerun28/prepare_rerun.sh -S solgiven -p <results_dir>/<date>/rerun28 [-o results_dir] [-i instance_dir] [-s solution_dir]
nohup $VPC_DIR/scripts/rerun28/run_rerun.sh -c 0,2,4,6,8,10 job_list_rerun28-solgiven.txt > run_solgiven.out 2>&1 &
python3 $VPC_DIR/scripts/rerun28/analyze_rerun.py <results_dir>/<date2>/rerun28-solgiven --setup solgiven \
    --primary <results_dir>/<date>/rerun28                  # writes rerun28-solgiven_results.csv
python3 $VPC_DIR/scripts/rerun28/compare_setups.py rerun28_results.csv rerun28-solgiven_results.csv   # writes rerun28_compare.csv
```
Results go to `<results_dir>/<date2>/rerun28-solgiven/NN_<instance>_d<d>/`. `prepare_rerun.sh` prints the
`check_solgiven.py` table first; it writes the job list only if no pair is flagged (warnings are fine; `-F`
overrides flags; a missing file always stops it). To run the check alone:
`python3 $VPC_DIR/scripts/rerun28/check_solgiven.py --instance-dir ~/instances --solution-dir ~/solutions`.
