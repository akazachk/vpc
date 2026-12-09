# Recomputing rounded optima in `data/ip_obj.csv` (issue #112)

With `bb_strategy` bit 8192 (`use_best_bound`), vpc gives the solver a cutoff at the stored optimum
± 1e-7. Hundreds of values in `data/ip_obj.csv` are rounded (e.g., misc04 stores 2666.699; the
optimum is 2666.69924677...), and a value rounded down cuts off the true optimum. The files here
list those rows, solve them to gap 0 with Gurobi, and write the proven values back.

| File | What it is |
| --- | --- |
| `rounded_instances.csv` | the list: one line per row of `data/ip_obj.csv` to recompute, easiest first |
| `build_list.py` | rebuilds the list from the repository (and, optionally, checks the paths on disk) |
| `solve_optima.py` | solves the list with Gurobi (MIPGap=0, MIPGapAbs=0), appending to a CSV; resumable, parallel, pinned |
| `merge_optima.py` | writes the proven optima into `data/ip_obj.csv` (standard library only) |

## Commands for rupert5

Assumes the instances are under `~/instances` (as for `scripts/rerun28`), Gurobi 14 is installed
with `GUROBI_HOME` set, and the license is where Gurobi finds it (`GRB_LICENSE_FILE`, or
`~/gurobi.lic`, or `/opt/gurobi/gurobi.lic`).

### 1. gurobipy for Gurobi 14

`solve_optima.py` uses gurobipy if it imports, and otherwise runs `gurobi_cl` (from `PATH` or
`$GUROBI_HOME/bin`). gurobipy is preferred; get the version that matches the installed Gurobi:

```bash
python3 -m pip install --user 'gurobipy==14.*'
# if pip refuses ("externally-managed-environment"), use a virtual environment instead:
#   python3 -m venv ~/venv-grb14 && ~/venv-grb14/bin/pip install 'gurobipy==14.*'
#   and run the scripts below with ~/venv-grb14/bin/python3
python3 -c "import gurobipy as gp; print(gp.gurobi.version())"   # expect (14, 0, x)
```

The pip package carries its own copy of the Gurobi library. It uses your full license only if it
finds the license file; otherwise it falls back to a size-limited license, and solves fail with
"Model too large for size-limited license". If that happens, `export GRB_LICENSE_FILE=/path/to/gurobi.lic`.
If your Gurobi installation still ships `$GUROBI_HOME/bin/gurobi.sh` (its bundled Python), you can run
`$GUROBI_HOME/bin/gurobi.sh scripts/ip_obj/solve_optima.py ...` instead of `python3 scripts/ip_obj/solve_optima.py ...`.

To force the command line tool: `--backend gurobi_cl`. It writes a JSON result file
(`ResultFile=<tmp>.json`), which is parsed for the status, objective, bound, gap, runtime and node
count. If no JSON file is written, the status and values are read from the log; the log has only
about 13 significant digits, so the row's `note` says so and `merge_optima.py` does not use it.

### 2. Optional: check the paths and sort the lines that have no saved time

```bash
cd ~/repos/vpc            # or wherever the vpc clone is
git fetch origin && git checkout claude/ip-obj-precision-112
python3 scripts/ip_obj/build_list.py --instance-dir ~/instances
```

This rewrites `rounded_instances.csv` in place. Each `path_status` gets `found`,
`found_elsewhere` (the path was replaced by the only file with that name in another set
directory), or `missing`, and the lines with no saved time move from tier T6 to T5, sorted by the
nonzeros read from their MPS files (reading the larger files takes a few minutes). Without this
step, `solve_optima.py` does the same path fallback on its own, per instance.

### 3. Sanity test on 3 lines

```bash
python3 scripts/ip_obj/solve_optima.py --max-lines 3 --dry-run      # shows the files it would read
python3 scripts/ip_obj/solve_optima.py --max-lines 3 --time-limit 60 --out ~/ip_obj_test.csv
column -s, -t < ~/ip_obj_test.csv | less -S
python3 scripts/ip_obj/merge_optima.py ~/ip_obj_test.csv --dry-run -v
```

### 4. The run: 8 P-cores, 300 s per instance

```bash
nohup python3 scripts/ip_obj/solve_optima.py \
  --jobs 8 --cpus 0,2,4,6,8,10,12,14 --threads 1 --time-limit 300 \
  --out ~/ip_obj_solves.csv --log-dir ~/ip_obj_logs > ~/ip_obj_solves.out 2>&1 &
tail -f ~/ip_obj_solves.out
```

- One worker per CPU in `--cpus`; each worker is pinned with `os.sched_setaffinity` to its own CPU
  (to its own `--threads` CPUs if `--threads` > 1), and Gurobi runs inside it. On the i9-13900K the
  even CPUs 0-14 are one hardware thread on each P-core (`lscpu -e=CPU,CORE,MAXMHZ`), as in
  `scripts/rerun28/run_rerun.sh`. Timing does not matter here, only the values, so you may add
  E-cores for throughput (e.g., `--jobs 24 --cpus 0,2,4,6,8,10,12,14,16,17,...,31`) if memory allows.
- The list is sorted easiest first, so a slice gets the most instances per hour:
  `--max-lines 333` covers the lines with a saved time (tiers T1-T4); `--start 334` the rest.
- Each finished instance is appended to `--out` and flushed under a lock, so stopping the run (Ctrl-C,
  `kill`, a reboot) loses only the solves that were running. A solve that Gurobi reports as
  INTERRUPTED (Ctrl-C) is not written.
- Other options: `--only name1,name2`, `--param NumericFocus=1` (any Gurobi parameter, repeatable),
  `--backend gurobi_cl`, `--gurobi-cl /path/to/gurobi_cl`.

### 5. Resume, and retry with more time

Run the same command again: instances already in `--out` are skipped. To try again the ones that
hit the time limit, with a longer limit:

```bash
python3 scripts/ip_obj/solve_optima.py --jobs 8 --cpus 0,2,4,6,8,10,12,14 --time-limit 3600 \
  --retry TIME_LIMIT --out ~/ip_obj_solves.csv --log-dir ~/ip_obj_logs
```

(`--retry` takes any statuses, e.g. `TIME_LIMIT,ERROR,MISSING_FILE`; the new rows are appended,
and the last row of an instance decides whether it is done.)

### 6. Merge into `data/ip_obj.csv` (dry run first)

```bash
python3 scripts/ip_obj/merge_optima.py ~/ip_obj_solves.csv --dry-run -v
python3 scripts/ip_obj/merge_optima.py ~/ip_obj_solves.csv
git diff --stat data/ip_obj.csv && git diff data/ip_obj.csv | less
```

The merge uses a row only if its status is OPTIMAL and |objective − bound| ≤ 1e-9 · max(1, |objective|).
It changes only the value field of the rows it updates, written with `repr()` (the shortest text
that reads back as the same double; an integral value as an integer), keeps a trailing `*`, and
keeps every other byte: the UTF-8 BOM, the CRLF line endings, row order, the SET column.
It flags, and does not write, a row where the new value disagrees with the stored one beyond
rounding: rounding the new value to the stored value's last digit (for E notation, its last
significant digit) must give the stored value, give or take one unit in that place. Look at the
flagged rows, and write any you trust with `--accept-flagged name1,name2`. With several solve files,
pass them all; rows of one instance whose proven values differ by more than 1e-9 are flagged.
The summary counts rows updated, already exact, flagged, not proven, and missing (no solve yet).

## How the list was made

`python3 scripts/ip_obj/build_list.py` (no arguments) reproduces `rounded_instances.csv` from
`data/ip_obj.csv`, the instance lists, and `results/saved/`.

**Which rows (726 lines; reasons in the `reasons` column).** A numeric row is listed if:

| reason | rule | lines |
| --- | --- | --- |
| `dec<=4` | non-integer with 1-4 decimals (the criterion in issue #112) | 442 |
| `dec5-6` | non-integer with 5 or 6 decimals: rounding at the last digit can be off by 5e-6 or 5e-7, more than the 1e-7 tolerance. Many fill exactly 11 characters, the width of Excel's "General" format (the file is an Excel export: BOM, CRLF), e.g. a1c1s1's 11503.44413 | 212 |
| `enotation` | E notation (e.g., bmocbd's -3.2041E+13), i.e., Excel cut it to 5-6 significant digits | 18 |
| `wide_int` | integer with 10 or more digits, which in 11 characters cannot show a fraction (neos-1225589 stores 1231065192; Gurobi 10 found 1231065191.85) | 38 |
| `near_int` | non-integer within 1e-4 of an integer, at most 11 digits: a solver's tolerance-level output (noswot stores -41.00000885; Gurobi 10 finds -41, so the stored value is below the optimum) | 28 |

(A line can have two reasons.) Values with 7 or more decimals are otherwise kept: their rounding error
is at most 5e-8. Full-precision best known values such as n3700's `1218974.9999999998*` are not
listed. Integers, `?`, `Infeasible`, `Unbounded`, and empty values are not listed. Rows marked `*`
(best known, not proven optimal) that meet a rule are listed (64 lines), in the last tier.

**Paths.** `path` is relative to the instance root, as in `scripts/rerun28/prepare_rerun.sh`
(`<instance_dir>/<path>.mps[.gz|.bz2]`). `verified` (458 lines) means the path appears in
`data/batches/*.instances`, `data/batches/{original,presolved}/*.batch`, `data/experiments/*.test`,
`data/instances/`, `scripts/rerun28/pairs.csv`, or the `filename` column of `results/saved/*.csv`
(run on rupert); where several set directories appear, the one matching the SET column is used.
`derived` (268 lines) means `original/<SET>/<name>` or `presolved_gurobi/<SET>/<name>`, not seen in the
repository. Step 2 above checks all of them on disk.

**`_presolved` rows are their own lines (363 of 726), solved from their own model.** The stored
values of X and X_presolved are equal for all 1,466 pairs in the file, but the presolved model
does not always have the original's optimum. In the saved Gurobi 10 runs of `vpc-preprocess.csv`
(bound equal to the objective):
- `ej`, `enlight8`, `enlight13`, `enlight15`, `enlight_hard`, `flugpl`, `h80x6320`: the presolved
  model has 0 rows and 0 columns and optimum 0, while the stored values are 25508, 27, 71, 69, 37,
  1201500, 3700. Gurobi's presolve solved the whole model, and the written model does
  not keep its objective value.
- `rocI-3-11`: -50403 for the original, -50303 for the presolved model.
- `neos-3661949-lesse_presolved`: 689000000, vs the stored 688995225; `control30-3-2-3_presolved`:
  -21.4017, vs the stored -17.25658927.
The presolved files come from `presolveModelWithGurobi` in `src/test/GurobiHelper.cpp`
(`GRBModel::presolve()`, then `model.write`), so they should keep the objective constant whenever
presolve leaves a model, but the repository cannot show that for every file.
So the merge updates a `_presolved` row only from a solve of the presolved model, never from the
original's, and prints (for information) the pairs whose proven optima differ.

**Order (easiest first).** Each line uses the best signal available for it, in this order:
1. Saved no-cut branch-and-bound runs in `results/saved/` on the same model (only 2 lines use the other
   version of the instance as a proxy, as the `signal` column says). All are Gurobi 10, one thread,
   presolve off (`bb_strategy=536`), default MIPGap 1e-4:
   - `vpc-preprocess.csv`: Gurobi 10.0.2, 1 run per model, time limit 7200 s, on the original model
     (ORIG) and on the presolved model (CLEANED);
   - `vpc-bb0bb.csv`, `vpc-bb0.csv`, `vpc-rounds.csv`, `vpc-sparse.csv`, `vpc-disjset.csv`: Gurobi 10.0.3,
     7 seeds, time limit 3600 s, presolved models (the no-cut "REF" runs);
   - `vpc-bb.csv`: Gurobi 10.0.1, 1 run, time limit 3600 s, presolved models.
   The signal is the median time over all saved runs of the model. All B&B runs saved in
   `results/saved/` are Gurobi runs; there are no saved Cbc B&B times.
2. MIPLIB 2017 easy/hard/open tags: not in the repository, and the MIPLIB site could not be reached
   from the environment where the list was built, so no line uses them.
3. Size: nonzeros from the saved results or the MPS file (only with `--instance-dir`, step 2).
4. Otherwise no signal.

| tier | signal | lines |
| --- | --- | --- |
| T1 | saved median time < 10 s | 203 |
| T2 | saved median time 10-60 s | 67 |
| T3 | saved median time 60-600 s | 63 |
| T4 | saved median time ≥ 600 s | 38 |
| T5 | no saved time; nonzeros from the MPS file (empty until step 2) | 0 |
| T6 | no signal (mostly MIPLIB 2017 instances outside the saved experiments) | 222 |
| T7 | median saved run hit the time limit (3600/7200 s); sorted by the smallest final gap | 69 |
| T8 | best known only (`*`); within it, the same order (all 64 are T6 now) | 64 |

T7 comes after T6 on purpose: Gurobi 10 did not solve those models in one to two hours, so they
are unlikely to finish in a few minutes, while a line with no signal might.

**Rough estimate** (one thread each; the saved times are Gurobi 10 with presolve off and gap 1e-4,
and closing the gap to exactly 0 can take much longer, so this is only a guess):
- under 1 minute: about 200-270 lines (203 lines have a saved time under 10 s, 270 under 60 s);
- under 10 minutes: about 280-360 lines (333 have a saved time under 600 s, plus some of the 222
  lines without a signal).
With `--time-limit 300` on 8 CPUs, the whole list takes at most 726 × 300 s / 8 ≈ 7.6 h, and in
practice about 5 h, since the first ~270 lines take seconds.

The list also carries `saved_grb10_obj`: a saved Gurobi 10 objective whose saved bound equals it, if
any, for comparison with the new value (it is not used by the merge).
