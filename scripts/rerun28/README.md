# Pre-registered rerun: 28 instance–size pairs

This directory sets up a confirmatory rerun, on fresh random seeds, of the (instance, disjunction size)
pairs that the screen of the saved `bb0bb` results flagged as VPCs making Gurobi faster (13 pairs) or
slower (15 pairs). The plan below is fixed before any run; `analyze_rerun.py` implements it as written.

Files:
- `pairs.csv`: the 28 pairs, with the screen's numbers for reference.
- `prepare_rerun.sh`: writes `job_list_rerun28.txt`, one command per pair (both arms, 20 seeds).
- `analyze_rerun.py`: reads the new results and applies the tests below.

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
- Same Gurobi version (10.0.3) and machine type as the screen. `analyze_rerun.py` reports the Gurobi and
  vpc versions it finds and flags any setting that differs from this plan.

## Code version

The screen ran vpc `#b1d6e0d` (2024-01-20). This branch is `main` plus three bug-fix branches
(`claude/fix-cbc-permutation`, `claude/reject-gmic-bb-mode`, `claude/enforce-cut-gen-timelimit`), which is
64 commits newer and includes changes to the partial tree and cut generation (for example `8d55559`, which
re-solves parent nodes with `initialSolve`). So the rerun tests each pair under the current code; its cuts
need not match the screen's. Of the merged fixes, only the cut-generation time limit can change these runs:
neos-1330346 d8 spent 3641 s generating cuts in the screen and will now stop at 3600 s, possibly with fewer
than its 5 cuts. The Cbc and `--bb_mode` fixes do not touch the Gurobi path used here.

Two more fixes to `src/test/GurobiHelper.cpp` were made on this branch for the rerun (not yet on `main`):
- Cuts are added at the first root callback whose node relaxation is optimal. Before, they were added only
  if the very first root callback was optimal; otherwise the VPC arm ran without its cuts. If no root
  callback is ever optimal (e.g., solved in presolve), the run prints a warning that the cuts were not
  added.
- When Gurobi stops (for example, at the time limit) with no feasible solution, the objective is recorded
  as infinity with a warning, instead of throwing, which ended the job and lost all of its seeds.

`analyze_rerun.py` counts both warnings in each job's `log.out` and reports them in `notes`. They do not
change the test: a VPC run without its cuts still counts as a VPC run, as the plan tests the pair.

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

## Compute estimate

From the screen's mean times per arm, plus generation time once per pair:

| | Core-hours |
|---|---|
| Faster set (13 pairs) | 60 to 86 |
| Slower set (15 pairs) | 105 |
| Total | 165 to 191 |

The range comes from neos-911970 and neos-911880: their timed-out no-cut runs count as 3600 s at the low
end and 7200 s at the high end. Largest single jobs: neos-911970 about 35 h, newdano about 31 h (its VPC
arm hit 3600 s on all 7 screen seeds), cov1075 about 24 h, neos-911880 about 20 h. With 8 jobs at a time
(the 8 cores `prepare_batch.sh` pins to), the job list finishes in about 35 h, set by neos-911970;
`prepare_rerun.sh` orders the jobs longest first for that reason.

Generation time is paid once per pair, not per seed: neos-1330346 spends about 3640 s and mcsched about
3580 s generating cuts, then 20 seeds of B&B (about 12 h and 2 h).

## Usage

```
export VPC_DIR=/path/to/vpc
cd /where/the/job/list/should/go
$VPC_DIR/scripts/rerun28/prepare_rerun.sh [results_dir]   # writes job_list_rerun28.txt
# run job_list_rerun28.txt the way the bb0bb job list was run
python3 $VPC_DIR/scripts/rerun28/analyze_rerun.py [results_dir]/<date>/rerun28
```
