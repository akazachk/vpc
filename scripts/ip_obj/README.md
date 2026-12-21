# Recomputing rounded optima in `data/ip_obj.csv` (issue #112)

With `bb_strategy` bit 8192 (`use_best_bound`), vpc gives the solver a cutoff at the stored optimum
± 1e-7. Hundreds of values in `data/ip_obj.csv` are rounded (e.g., misc04 stores 2666.699; the
optimum is 2666.69924677...), and a value rounded down cuts off the true optimum. The files here
list those rows, solve them to gap 0 with Gurobi, and write the proven values back.

Only the **original** models are solved. The `_presolved` rows are left as they are: the presolved
models will be presolved again with Gurobi 14 for the rerun, and their values redone then. Until
then each `_presolved` row holds the value of its original row (issue #171, PR #174), which is wrong
where presolve loses the objective constant (see `build_list.py`). The
MIPLIB 2017 solution file (`data/miplib2017-v38.solu`) is only a cross-check: no line is left out
because of it and none of its values is written; see
[MIPLIB 2017 .solu values](#miplib-2017-solu-values).

| File | What it is |
| --- | --- |
| `rounded_instances.csv` | the list: one line per original-model row of `data/ip_obj.csv` to recompute (356 lines), easiest first |
| `build_list.py` | rebuilds the list from the repository, and with `--instance-dir` checks which files are on disk |
| `solve_optima.py` | solves the list with Gurobi to gap 0 with a tight integrality tolerance, appending to a CSV; resumable, parallel, pinned |
| `merge_optima.py` | writes the proven optima into `data/ip_obj.csv`, cross-checking them against the .solu file (standard library only) |
| `solu.py` | reads a MIPLIB .solu file and an MPS file's objective sense; the rules that compare .solu values with stored and solved ones (used by all three scripts) |
| `../../data/miplib2017-v38.solu` | MIPLIB 2017's solution file, v38 (1065 instances) |
| `instance_paths.py` | the file lookup shared by `build_list.py` and `solve_optima.py` |

## Commands for rupert5

Assumes Gurobi 14 is installed with `GUROBI_HOME` set and the license is where Gurobi finds it
(`GRB_LICENSE_FILE`, or `~/gurobi.lic`, or `/opt/gurobi/gurobi.lic`). Instances are looked up
under `~/instances` unless `--instance-dir` says otherwise (see [Missing instances](#missing-instances)).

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

**Size-limited license.** The pip package carries its own copy of the Gurobi library. It uses your
full license only if it finds the license file; otherwise it falls back to a size-limited license
(at most 2000 variables and 2000 constraints). You can tell by:
- the line `Restricted license - for non-production use only - expires ...` when gurobipy starts;
- solves failing with `Model too large for size-limited license`;
- `solve_optima.py` itself: before starting the workers it starts a Gurobi environment and solves a
  model with 2001 variables, and stops with a message if there is no license or the license is
  size-limited (`--allow-size-limited` goes on anyway).

Fix it with `export GRB_LICENSE_FILE=/path/to/gurobi.lic`. If your Gurobi installation still
ships `$GUROBI_HOME/bin/gurobi.sh` (its bundled Python), you can run
`$GUROBI_HOME/bin/gurobi.sh scripts/ip_obj/solve_optima.py ...` instead.

To force the command line tool: `--backend gurobi_cl`. It writes a JSON result file
(`ResultFile=<tmp>.json`), which is parsed for the status, objective, bound, gap, runtime, node
count and violations. If no JSON file is written, the status and values are read from the log; the
log has only about 13 significant digits, so the row's `note` says so and `merge_optima.py` does
not use it.

### 2. Check which instance files are on disk

```bash
cd ~/repos/vpc            # or wherever the vpc clone is
git fetch origin && git checkout claude/ip-obj-precision-112
python3 scripts/ip_obj/build_list.py --instance-dir ~/instances --instance-dir data/instances \
  --out ~/rounded_instances.csv --missing-out ~/ip_obj_missing.csv
```

This prints how many list files were found and how many are missing, per set folder, and writes the
missing ones to `--missing-out`. It writes the list to `~/rounded_instances.csv` (without `--out` it
would rewrite the committed `scripts/ip_obj/rounded_instances.csv` in place): each `path_status`
gets `found`, `found:<layout>` or `missing`, and lines with no saved time move from tier T6 to T5,
sorted by the nonzeros read from their MPS files, so the tier table it prints differs from the
committed list's (the lines are the same 356). Steps 3-6 pass
`--list ~/rounded_instances.csv` to use this list; leave it out to use the committed one.
`solve_optima.py` does the same file lookup on its own if you skip this step.

### 3. Sanity test on 3 lines

```bash
python3 scripts/ip_obj/solve_optima.py --list ~/rounded_instances.csv \
  --instance-dir ~/instances --instance-dir data/instances \
  --max-lines 3 --dry-run       # shows the files it would read and the MIP starts it found
python3 scripts/ip_obj/solve_optima.py --list ~/rounded_instances.csv \
  --instance-dir ~/instances --instance-dir data/instances \
  --max-lines 3 --time-limit 60 --out ~/ip_obj_test.csv
column -s, -t < ~/ip_obj_test.csv | less -S
python3 scripts/ip_obj/merge_optima.py ~/ip_obj_test.csv --list ~/rounded_instances.csv --dry-run -v
```

### 4. The run: 8 P-cores, 300 s per instance

```bash
nohup python3 scripts/ip_obj/solve_optima.py --list ~/rounded_instances.csv \
  --instance-dir ~/instances --instance-dir data/instances \
  --jobs 8 --cpus 0,2,4,6,8,10,12,14 --threads 1 --time-limit 300 --mem-limit-gb 12 \
  --out ~/ip_obj_solves.csv --log-dir ~/ip_obj_logs > ~/ip_obj_solves.out 2>&1 &
tail -f ~/ip_obj_solves.out
```

- **Tolerances.** Every solve uses MIPGap=0, MIPGapAbs=0 and, by default, IntegralityFocus=1 and
  IntFeasTol=1e-9. With Gurobi's default IntFeasTol (1e-5) an "optimal" solution can sit just below
  the exact optimum (e.g., 46.74999866786624 for 46.75), and the 1e-7 cutoff would then cut off the
  exact optimum. FeasibilityTol stays at Gurobi's default (1e-6); the merge accepts constraint and
  bound violations up to that FeasibilityTol, integrality violations up to 1e-9, and holds a value
  that tightens the cutoff to violations within 1e-9 (step 6, rules 3 and 10). `--param Name=Value` overrides any of these (and sets
  any other Gurobi parameter, e.g. `--param NumericFocus=1`); the row's `params` column records what
  was used. On 22 small models from `data/instances`, IntFeasTol=1e-9 and FeasibilityTol=1e-9 gave
  the same objective as the defaults up to the last one or two digits, in about the same time
  (noswot: 136 s vs 70 s).
- **Do not set FeasibilityTol=1e-9** (issue #131). The first full run used it, and Gurobi 14.0.0
  (build v14.0.0rc1) then reported wrong optima at gap 0 with no warning. On ger50-17-ptp-pop-3t
  (600 s, one thread), the defaults, IntegralityFocus=1 alone and IntFeasTol=1e-9 alone all end at
  the time limit with a gap of about 1.65% (best about 5265.9), while FeasibilityTol=1e-9 alone
  reports 7303.94 as optimal, and IntFeasTol=1e-9 with FeasibilityTol=1e-9 (with or without
  IntegralityFocus=1) reports 5531.29 as optimal in about 6 s. MIPLIB's best known solution,
  5219.444, is exactly integral and feasible for the same file. ger50-17-trans-dfn-3t did the same
  (4110.03 "optimal", MIPLIB's 3968.4334 exactly feasible). `merge_optima.py` therefore does not
  count an OPTIMAL row from a solve with FeasibilityTol ≤ 1e-9 as a proof (step 6, rule 9): an
  instance proven only that way is flagged, solve again. Write a rerun to a new `--out` file
  (step 5).
- **Memory.** `--mem-limit-gb` sets Gurobi's SoftMemLimit per solve; a solve that reaches it ends
  with status MEM_LIMIT instead of taking the machine down. 12 GB × 8 jobs fits a 128 GB machine with
  room to spare; set it to about (RAM − 16 GB) / jobs for rupert's actual RAM (`free -g`).
- **CPUs.** One worker per job; with `--cpus`, worker k is pinned with `os.sched_setaffinity` to its
  own `--threads` CPUs, and Gurobi runs inside it. On the i9-13900K the even CPUs 0-14 are one
  hardware thread on each P-core (`lscpu -e=CPU,CORE,MAXMHZ`), as in `scripts/run_experiments.sh`.
  Timing does not matter here, only the values, so you may add E-cores for throughput (e.g.,
  `--jobs 24 --cpus 0,2,4,6,8,10,12,14,16,17,...,31`) if memory allows.
- **Slices.** The list is sorted easiest first, so a slice gets the most instances per hour. In the
  committed list, `--max-lines 163` covers tiers T1-T3 (saved time under 600 s), `--max-lines 180`
  T1-T4 (every line with a saved time); `--start 181` the rest. For a list rebuilt in step 2, read
  the line numbers from the tier table it printed (or the `line` and `tier` columns).
- **MIP starts.** For an original model, `<sol-dir>/<set>/<name>_gurobi.mst.gz`, then
  `<sol-dir>/<name>_gurobi.mst.gz` (`--sol-dir`, default `~/solutions`; plain `.mst` is taken too) is
  loaded after the model is read and before the solve. `<set>` is the set in the list path
  (e.g. `miplib2017`), or the set folder the model was found in. A `_presolved_gurobi.mst.gz` file is
  never used. The row records the file (`mip_start`) and what Gurobi's log said about it
  (`mip_start_result`: `accepted obj=X`, `rejected`, `not read: ...`). A start only gives Gurobi an
  incumbent: the tolerances, the gap-0 proof and the merge's violation checks are the same with or
  without it. `--no-mip-start` loads none.
- Other options: `--only name1,name2`, `--backend gurobi_cl`, `--gurobi-cl /path/to/gurobi_cl`,
  `--require-all` (stop if any file is missing).

**Stopping.** Each finished instance is appended to `--out` and flushed under a lock, so stopping
loses only the solves that are running; a solve that Gurobi reports as INTERRUPTED is not written
and runs again next time.
- Ctrl-C (in the foreground), or `kill <PID>` (SIGTERM) to the main process (also `kill -HUP <PID>`
  when it was not started under `nohup`): the running solves are interrupted, the workers stop, and
  the script exits.
- `kill -- -<PGID>` stops the whole process group at once (`ps -o pgid= -p <PID>` gives the PGID;
  under `nohup ... &` from an interactive shell it is usually the PID itself).
- Under `nohup`, closing the terminal (SIGHUP) does not stop the run.

### 5. Resume, and retry with more time

Run the same command again: instances already in `--out` are skipped. Instances whose file was
missing are not written to `--out` (they are listed in `<out>.missing.txt`), so a later run with
another `--instance-dir` picks them up. To try again the ones that hit the time limit, with a
longer limit:

```bash
python3 scripts/ip_obj/solve_optima.py --list ~/rounded_instances.csv \
  --instance-dir ~/instances --instance-dir data/instances \
  --jobs 8 --cpus 0,2,4,6,8,10,12,14 --time-limit 3600 --mem-limit-gb 12 \
  --retry TIME_LIMIT --out ~/ip_obj_solves.csv --log-dir ~/ip_obj_logs
```

(`--retry` takes any statuses, e.g. `TIME_LIMIT,MEM_LIMIT,ERROR`; the new rows are appended, and the
last row of an instance decides whether it is done.)

**After issue #131:** a file written with FeasibilityTol=1e-9 (the first full run) holds proofs
that may be false; `merge_optima.py` no longer counts them (rule 9 in step 6). A rerun with the
current defaults into that file skips every instance already in it, so write the rerun to a new
`--out` file. Merging both files together is fine: the new proofs decide, and an instance proven
only in the old file is flagged, solve again.

**An output file from the first version of the script** (without the `max_vio`, `params`, ...
columns) is upgraded in place on the next run: the old file is copied to `<out>.v1.bak`, the header
gets the new columns, the old rows are kept, and their instances are solved again with the default
parameters above (the merge does not use the old rows; see step 6).

### 6. Merge into `data/ip_obj.csv` (dry run first)

```bash
python3 scripts/ip_obj/merge_optima.py ~/ip_obj_solves.csv --list ~/rounded_instances.csv --dry-run -v
python3 scripts/ip_obj/merge_optima.py ~/ip_obj_solves.csv --list ~/rounded_instances.csv
git diff --stat data/ip_obj.csv && git diff data/ip_obj.csv | less
```

A row is proven if its status is OPTIMAL, |objective − bound| ≤ 1e-9 · max(1, |objective|), and it
was not read from a gurobi_cl log (an instance proven only by such a log is never written, but it is
flagged, solve again, when the stored value's cutoff may exclude the log's value, whatever its 13th
digit; from 1e6 in magnitude up, 13 digits cannot certify a 1e-7 cutoff, so most such instances
are flagged there). A tightening within two units in the last place or 1e-12 (relative) of the
stored value, or a loosening within the same that the stored cutoff covers, is not written, and
the stored value stays (already exact), unless the stored cutoff excludes a proof; rule 6 then judges it only when it would be written (rule 5 still flags a loose
solve, solve again, if another flag is raised). The merge then **flags** it (prints it with the reason and does not
write it) when:
1. it comes from the first version of `solve_optima.py` (no violations or tolerances recorded);
2. the solved file is not an original model (by its name or folders);
3. the solution's violations are missing or too large (issue #134): `int_vio` must be at most
   1e-9, and `constr_vio`, `bound_vio` and `max_vio` at most the FeasibilityTol in that row's
   `params` (1e-6, Gurobi's default, if none is named; capped at 1e-6 and never below 1e-9), since
   Gurobi counts a solution within FeasibilityTol as feasible. A violation equal to it passes (a
   `constr_vio` of `1e-06` with FeasibilityTol=1e-6, as for momentum2). A row without all three of
   `constr_vio`, `bound_vio` and `int_vio` needs `max_vio` ≤ 1e-9, as before;
4. the new value disagrees with the stored one beyond rounding: rounding the new value to the
   stored value's last digit (for E notation, its last significant digit) must give the stored
   value, give or take one unit in that place (for a stored `*` value that the new value beats,
   the flag says it beats the best known value);
5. the new value would tighten the cutoff (lower for a minimization model, higher for a
   maximization model) and the solve did not use IntFeasTol ≤ 1e-9 (a looser value is harmless;
   FeasibilityTol does not count, since rules 3 and 10 check the violations and FeasibilityTol=1e-9
   gave wrong optima, issue #131). Below, "tight" means IntFeasTol ≤ 1e-9;
6. the new value tightens the cutoff, by any amount, but lies within 1e-3 of a unit in the stored
   value's last digit (e.g., 46.74999866786624 for 46.75, or 2984.4999999 for 2984.5), even with
   the tight tolerances: with large objective coefficients, violations within 1e-9 can still move
   the objective by more than 1e-7, and a tightening under 1e-7 leaves almost no slack below a
   round stored value, which is then more likely the exact optimum;
7. solves of the same instance disagree. Current-format rows supersede first-version rows, rows that
   pass rules 1-3 supersede the rest, and among those the solves with tight tolerances decide: they
   are flagged if they differ by more than min(1e-7, 1e-9 · max(1, |v|)) (never below float noise),
   and the weakest cutoff among them is the value written (with no tight solve, the weakest valid
   one). Any other solve (loose, first-version, with no `max_vio`, or an OPTIMAL value read from a
   `gurobi_cl` log, if weaker whatever its 13th digit; unless the wrong variant or a
   violation beyond rule 3 rules it out) is flagged too if it proves a weaker value than that, or a
   value that the cutoff of the value that stays (stored or written, ± 1e-7 in double) would
   exclude; above about 1e8 in magnitude, float noise alone can exceed that 1e-7. Loose tolerances
   can make a value too strong, never too weak, so such a proof points to an error in the value that
   stays. The flag names the solved value; a stored value is kept only if its cutoff admits every
   proof, and otherwise the stays note below says the stored cutoff excludes it. Whenever a row is flagged, the report also says if the stored value, which then
   stays, has a cutoff that excludes a proven value (with the model sense unknown, one more than 1e-7
   away);
8. the solve disagrees with the `=opt=` value of `data/miplib2017-v38.solu` (next section);
9. the only proofs come from solves that set FeasibilityTol ≤ 1e-9 (issue #131; a `gurobi_cl` log's
   included). Such a row is not a proof: with another proof, that one decides and this row is set
   aside; without one, the instance is flagged, solve again with FeasibilityTol at its default, and
   the stored value stays, even when it equals the solved value. The solution of such a solve still
   counts as a solution, as for an unproven solve: the flag adds what the checks under **Unproven
   solves** below find (a better solution, a bound beyond the stored cutoff, a best found value that
   would otherwise be written), and against another proof a better solution counts for rule 7. A
   row that rules 1-3 rule out is flagged with that reason, as before. Only FeasibilityTol ≤ 1e-9 counts
   (the setting that failed); values up to Gurobi's default 1e-6 are untested. Rows already in
   `data/ip_obj.csv` are not changed by this; it only decides what a merge writes.
10. the new value tightens the cutoff and the solution violates a constraint or bound by more than
    1e-9 (issue #134). Rule 3 lets such a solution prove a value, but a slightly infeasible
    solution can be better than the optimum, so a value that loosens the cutoff (or keeps it) may
    rest on it and a tightening waits for a look (can accept). The stored value, which is weaker,
    stays until then. In the FeasibilityTol 1e-6 rerun of the 61 flagged rows, six proofs do this
    (leo1, neos-3699377-maori, neos-3703351-marne, neos-3734794-moppy, neos-799711, ns2017839), each
    less than a unit in the stored value's last digit below it; the five with an `=opt=` value in
    the MIPLIB 2017 `.solu` file match it to its printed digits. A tightening within float noise of a stored value that stays is exempt.

The objective sense comes from the backend (gurobipy's ModelSense); for `gurobi_cl` rows it is read
from the MPS file's `OBJSENSE` section. "Weakest" needs the sense, so a row whose sense is unknown,
or whose valid solves disagree on it, is flagged and cannot be accepted (solve again). A new value
counts as already exact and is not written when its text equals the stored one; when it tightens the
cutoff by at most two units in the last place of a double or 1e-12 relative (e.g., 788.263 vs
788.2629999999999 for a minimization model); or when it loosens it by at most two units in the last
place or 1e-12 relative and the cutoff built from the stored value (stored + 1e-7 for min, − 1e-7
for max, computed in double) still covers it (e.g., bley_xs2's 1051266.38 vs 1051266.3800000027,
issue #128). Every other loosening is written: from about 1e5 in magnitude, 1e-12 relative exceeds
1e-7, so the cutoff test decides, and above about 1.07e9, stored + 1e-7 equals stored in double, so
even one unit in the last place would cut off the optimum. A row that fails
rules 1-3 is reported as flagged, never as already exact. `_presolved` rows are never written; the
summary counts them as "not re-solved (presolved; redo after Gurobi 14 presolve)".

Rule 4 always flags the `near_int` lines (14 on the list, e.g. noswot stores -41.00000885 and the
optimum is -41): their stored value is a solver's tolerance-level output, not a rounding of the
optimum, so the new value is meant to differ. It also flags real errors in the stored values (in a
test on the models in `data/instances`, bell4 stores 18541484.24 and Gurobi 14 proves 18541484.198).

**`--accept-flagged name1,name2`** writes flagged rows after a look, but only for the flags that
judge the value: rules 4, 6, 7, 8 and 10 (the report marks them `[can accept]`). Accept one if its row
in the solve file is OPTIMAL with gap 0, violations within rule 3 and IntFeasTol ≤ 1e-9 in `params` (and
not from a solve with FeasibilityTol ≤ 1e-9, which rule 9 sets aside), and the stored
value is plausibly a tolerance artifact or a typo; for rule 7 the weakest tight row is written (with
no tight solve, the weakest valid row). Rules 1, 2, 3, 5 and 9 are about how the row was solved and
cannot be accepted (`[solve again]`; `--accept-flagged` is ignored for them, and the report says
so): solve those again. Accepted rows are listed under `Accepted:` with their flags, including a row
whose stored value is kept because the solved value is within float noise of it. A stored value
whose cutoff excludes a proof is never kept as float noise; accepting its flag writes the solved
value, which may then be a tightening within float noise (judged by rule 6, not exempt), so check the
value. Names given to `--accept-flagged` that match no flagged row are listed.

**Unproven solves (time limit, ...).** Solvers often find the optimum long before they prove it,
so an instance that no solve proved can still be refined from the best solution its unproven solves
found. A solve counts if it passes rules 1-3, was tight (IntFeasTol ≤ 1e-9), recorded the model sense and
found a solution that was not read from a `gurobi_cl` log and violates nothing by more than 1e-9
(rule 3's looser bound for constraints and bounds is for proofs only). The best of those values v
is used (the lowest for a minimization model; everything below mirrors for maximization). A
feasible solution is not better than the optimum, so v's cutoff (v + 1e-7) does not cut the
optimum off. With stored value s:
- v below s beyond rule 4's rounding: flagged, solve again (s is not the optimum). If s has a `*`
  (best known, not proven), a better solution is no contradiction: s is kept, since its cutoff
  admits v;
- v within s's cutoff (v ≤ s + 1e-7 in double, or below s within its rounding): s is kept, since
  its cutoff already admits a solution;
- v above s + 1e-7 and v rounds to s at s's last digit (within half a unit, half to even, of the
  exact double): v is written **with a `*`** and listed under **Updated (best found, not
  proven)**. Two exceptions keep s: s does not look rounded to `build_list.py` (an integer such as
  12 is likely exact, so 12.3 found at a time limit does not replace it; the closing note lists
  such rows, since s's cutoff excludes v), or a `gurobi_cl` log proves a value that s's cutoff
  admits. Rounding to s is stricter than rule 4's one unit, and v's cutoff is safe either way.
  If v is above the optimum, it differs from s by less than half a unit of s's last digit, so it
  distorts measures such as the gap closed by no more than the stored rounding already did, and
  BestBdStop (bound ≥ v − 1e-7) fires a little later. That assumes s was rounded: where s was exact
  but looks rounded (misc01 stores 563.5), a time-limit solution such as 563.53 replaces the exact
  optimum with `563.53*`, whose cutoff is still safe. The `*` keeps it apart from proven values.
  Keep such instances on the list you solve: a later proof that beats the `*` value beyond its
  rounding is flagged by rule 4 as beating the best known value (`[can accept]`; accept it only
  after checking the proof, since a proof of the wrong model would look the same). The `*` stays
  after an accepted proof, as for any `*` row (the report's closing note lists them);
- v further above s: s is kept, and the report says that s's cutoff excludes v: either the solve
  has not reached the optimum or s is too strong (as for near-integer values like noswot's
  -41.00000885); only a proof decides. These rows are also listed in a note at the end of the
  report, without `-v`.

The best bounds of unproven tight solves (IntFeasTol ≤ 1e-9) are evidence too: a bound above the
cutoff that stays (s + 1e-7, or v + 1e-7 when v is written) means that cutoff excludes the optimum,
or the solves disagree, and the row is flagged, solve again. A bound within float noise of the
cutoff (four units in the last place of the stored value) does not count. Solves that disagree on
the model sense are flagged too. For a proven row, a bound beyond the cutoff of the value that
stays, or unproven solves of another model sense, are flagged, solve again, and an unproven
solution better than the proven value (beyond the tolerance within which proofs agree) is flagged
like rule 7 (can accept). Apart from that rule-7 case, none of these flags can be accepted.
In the report, these flags name the value they are about ("best found",
"bound") in place of "solved".

The merge changes only the value field of the rows it updates, written with `repr()` (the shortest
text that reads back as the same double; an integral value as an integer), keeps a trailing `*`, and
keeps every other byte: the UTF-8 BOM, the CRLF line endings, row order, the SET column. With
several solve files, pass them all. The summary counts rows updated, already exact, flagged,
cross-checked against the .solu file, not proven, missing (no solve yet), and not re-solved.

## MIPLIB 2017 .solu values

`data/miplib2017-v38.solu` lists MIPLIB 2017's optimal (`=opt=`), best known (`=best=`),
infeasible, unbounded and unknown instances. `build_list.py` and `merge_optima.py` read it by
default (`--solu FILE` for another file, `--no-solu` for none), for the listed original rows whose
name is in the file (never a `_presolved` row). **Its values are never written into
`data/ip_obj.csv`**: they are printed decimals with their own rounding (drayage-25-23: .solu
101282.647018, a Gurobi proof 101282.6470184326; neos-3761878-oglio: 422769.02254 vs 422769.0225447;
h80x6320d: 6382.099048245999 vs 6382.09904999), so written as is, a .solu value could put the cutoff
below the true optimum. The file is used in two ways only. A few rows are deliberate exceptions,
set by hand (issue #112):
- control20-5-10-5 was stored as Excel's 4.06206E+14 and now holds the .solu value
  406205618311810, a numerics instance where no solve was run (at this magnitude the 1e-7
  tolerance is below the spacing of doubles, 0.0625).
- unitcal_7 holds MIPLIB 2010's 19635558.2440195, which is 1.85e-7 above the Gurobi 14 value
  19635558.244019315, so the cutoff cannot exclude the optimum if MIPLIB 2010's digits are right.
- ger50-17-ptp-pop-3t (`5219.444*`) and ger50-17-trans-dfn-3t (`3968.4334*`) hold MIPLIB's best
  known values, whose solutions were checked to be integral and feasible against the .mps; Gurobi
  14.0.0's solves with FeasibilityTol=1e-9 reported false optima above them (5531.29 and 4110.03).

**Recording each line's case (`build_list.py`).** No line is dropped because of the .solu file. A
.solu value can sit on either side of the true optimum by more than its own printed rounding, so it
cannot show that a stored value is a safe cutoff: supportcase34 stores 83.99999986, .solu has
83.99999985999999, and saved Gurobi 10 runs prove 84; neos-4971100-bodrog stores -1.19209E-07 and
.solu has -1.192092895508e-07, while Gurobi 10 proves 0; haprp and graphdraw-domain are
similar. In each case the cutoff the stored value gives (stored + 1e-7, if they are minimization
models) is below Gurobi's optimum, so only a solve can fix it. The list records the case of each line:

| case | when | lines | on the list? |
| --- | --- | --- | --- |
| `solu_opt` | `=opt=` with more digits than the stored value, agreeing with it within rounding (rule 4 above) | 166 | kept |
| `solu_same` | `=opt=` equal to the stored value, no extra digits | 82 | kept |
| `solu_mismatch` | `=opt=` that disagrees beyond rounding | 3 | kept |
| `solu_best` | `=best=` (also `=inf=`, `=unbd=`, `=unkn=`) | 26 | kept |
| (none) | no entry: the older sets, and 2 miplib2017 rows | 79 | kept |

The 3 mismatches: binkar10_1 (stored 6742.199884, .solu 6741.38002393972), neos-3754480-nidda
(12941.73839 vs 12939.7540104743) and maxgasflow (-44565819.158 vs -44565819.31886). The list's
`solu_case`, `solu_value` and `solu_note` columns record the case of each line.

**Cross-checking the solves (`merge_optima.py`).** Every proven solve of a row with an `=opt=` entry
(`solu_opt`, `solu_same` or `solu_mismatch`) is compared with it, and flagged (rule 8, can be
accepted) if they differ by more than max(1e-7, one unit in the .solu value's last digit,
1e-12 · |value|). So drayage-25-23's proof is not flagged (it is within the .solu value's last digit),
and a solve that confirms a mismatched stored value is. The 3 mismatches are also listed at the end
of the report.

## Missing instances

`solve_optima.py` looks up every file before it starts and prints
`Files: found N (...), missing M (by set: ...)`. The missing ones are written to `<out>.missing.txt`
(instance, list path, where it looked) and skipped; `--require-all` stops instead. To see the
missing ones without solving, use step 2 (`build_list.py ... --missing-out FILE`) or
`solve_optima.py ... --dry-run`.

**Expected layout.** `<dir>/original/<set>/<name>.mps[.gz|.bz2]`, e.g.
`~/instances/original/miplib2017/misc04.mps.gz`. `--instance-dir` can be given several times; the
directories are searched in order, and in each one these layouts are tried, best first:

| layout | file | e.g. |
| --- | --- | --- |
| `exact` | `<dir>/original/<set>/<name>.mps*` | the list path |
| `other_set` | `<dir>/original/*/<name>.mps*` | the file is in another set folder |
| `flat` | `<dir>/<name>.mps*` | how the MIPLIB 2017 collection archive unpacks |
| `one_level` | `<dir>/*/<name>.mps*` | one folder of any name |

Only a file named exactly `<name>` is taken, and a file under a `presolved*` folder is skipped, so
an original line never resolves to a presolved model. The row records the file used, its
`instance_dir`, and the layout (`found_as`).

**Where to put the downloads.** Unpack each set to `~/instances/original/<set>/`: the MIPLIB 2017
collection to `~/instances/original/miplib2017/` (277 lines), and likewise `coral` (33),
`miplib2010` (20) and `miplib2003` (5). A set unpacked flat elsewhere also works if you pass that
folder as an `--instance-dir` (the `flat` layout). Where one set has an instance of the same name as
a line of another set, the `other_set` layout finds it.

**The repository's own instances.** `data/instances` (79 files: `original/miplib2`,
`original/miplib3`, `original/neos`) covers the miplib2 (10 lines), miplib3 (7) and neos (2) lines;
pass it as a second directory: `--instance-dir ~/instances --instance-dir data/instances` (24 list
lines are found there).

**A different layout, or not on disk?** For a name from `<out>.missing.txt`:

```bash
find ~/instances -name 'misc04.mps*' -print -quit
```

If this prints a path, the file is there in a layout the lookup does not try (deeper than two
folders): pass its folder as another `--instance-dir`. If it prints nothing, the file is not on disk.

## How the list was made

`python3 scripts/ip_obj/build_list.py` (no arguments) reproduces `rounded_instances.csv` from
`data/ip_obj.csv`, the instance lists, `results/saved/` and `data/miplib2017-v38.solu`.
`--no-solu` gives the same 356 lines without the `solu_*` columns filled in; `--include-presolved`
also lists the 356 `_presolved` rows.

**Which rows (reasons in the `reasons` column).** A numeric row of an original model is selected
if (counts are of the 356 lines on the list):

| reason | rule | lines |
| --- | --- | --- |
| `dec<=4` | non-integer with 1-4 decimals (the criterion in issue #112) | 221 |
| `dec5-6` | non-integer with 5 or 6 decimals and fewer than 13 significant digits: rounding at the last digit can be off by 5e-6 or 5e-7, more than the 1e-7 tolerance. Many fill exactly 11 characters, the width of Excel's "General" format (the file is an Excel export: BOM, CRLF), e.g. a1c1s1's 11503.44413. With 13 or more digits (e.g., 13796452423.08137) the value is full precision | 99 |
| `enotation` | E notation (e.g., bmocbd's -3.2041E+13), i.e., Excel cut it to 5-6 significant digits | 8 |
| `wide_int` | integer with 10 or more digits, which in 11 characters cannot show a fraction (neos-1225589 stores 1231065192; Gurobi 10 found 1231065191.85) | 20 |
| `near_int` | non-integer within 1e-4 of an integer, at most 11 digits: a solver's tolerance-level output (noswot stores -41.00000885; the optimum is -41, so the stored value is below the optimum) | 14 |

(A line can have two reasons.) Values with 7 or more decimals are otherwise kept: their rounding error
is at most 5e-8. Full-precision best known values such as n3700's `1218974.9999999998*` are not
listed. Integers, `?`, `Infeasible`, `Unbounded`, and empty values are not listed. Rows marked `*`
(best known, not proven optimal) that meet a rule are listed (26 lines), in the last tier.

**Paths.** `path` is relative to the instance root, as in `scripts/prepare_run.sh`
(`<instance_dir>/<path>.mps[.gz|.bz2]`). `verified` (257 of the 356 lines) means the path appears in
`data/batches/*.instances`, `data/batches/{original,presolved}/*.batch`, `data/experiments/*.test`,
`data/instances/`, `scripts/rerun28/pairs.csv` (since removed, issue #166), or the `filename` column of
`results/saved/*.csv` (run on rupert); where several set directories appear, the one matching the SET column is used.
`derived` (99 lines) means `original/<SET>/<name>`, not seen in the repository.

**Why the presolved rows are separate.** The stored values of X and X_presolved are equal for all
1,466 pairs in the file, but the presolved model does not always have the original's optimum. In the
saved Gurobi 10 runs of `vpc-preprocess.csv` (bound equal to the objective): the presolved models of
`ej`, `enlight8`, `enlight13`, `enlight15`, `enlight_hard`, `flugpl` and `h80x6320` have 0 rows and
0 columns and optimum 0 (Gurobi's presolve solved the whole model, and the written model does not
keep its objective value); `rocI-3-11` has -50403 for the original and -50303 for the presolved
model. So a `_presolved` row can only be redone from its own presolved model, which is left for the
Gurobi 14 presolve.

**Order (easiest first).** Each line uses the best signal available for it, in this order:
1. Saved no-cut branch-and-bound runs in `results/saved/` of the original model. Where there are
   none, the runs of its presolved model are used as a fallback (2 lines, mas074 and mas076; the
   `signal` column says so). All are Gurobi 10, one thread, presolve off (`bb_strategy=536`), default
   MIPGap 1e-4:
   - `vpc-preprocess.csv`: Gurobi 10.0.2, 1 run per model, time limit 7200 s, on the original model
     (ORIG) and on the presolved model (CLEANED);
   - `vpc-bb0bb.csv`, `vpc-bb0.csv`, `vpc-rounds.csv`, `vpc-sparse.csv`, `vpc-disjset.csv`: Gurobi 10.0.3,
     7 seeds, time limit 3600 s, presolved models (the no-cut "REF" runs);
   - `vpc-bb.csv`: Gurobi 10.0.1, 1 run, time limit 3600 s, presolved models.
   The signal is the median time over all saved runs of the model.
2. MIPLIB 2017 easy/hard/open tags: not in the repository, and the MIPLIB site could not be reached
   from the environment where the list was built, so no line uses them.
3. Size: nonzeros from the saved results or the MPS file (only with `--instance-dir`, step 2).
4. Otherwise no signal.

| tier | signal | lines | last line |
| --- | --- | --- | --- |
| T1 | saved median time < 10 s | 94 | 94 |
| T2 | saved median time 10-60 s | 36 | 130 |
| T3 | saved median time 60-600 s | 33 | 163 |
| T4 | saved median time ≥ 600 s | 17 | 180 |
| T5 | no saved time; nonzeros from the MPS file (empty until step 2) | 0 | |
| T6 | no signal (mostly MIPLIB 2017 instances outside the saved experiments) | 111 | 291 |
| T7 | median saved run hit the time limit (3600/7200 s); sorted by the smallest final gap | 39 | 330 |
| T8 | best known only (`*`); within it, the same order (all 26 are T6 now) | 26 | 356 |

T7 comes after T6 on purpose: Gurobi 10 did not solve those models in one to two hours, so they
are unlikely to finish in a few minutes, while a line with no signal might.

**Rough estimate** (one thread each; the saved times are Gurobi 10 with presolve off and gap 1e-4,
and closing the gap to exactly 0 with tight tolerances can take longer, so this is only a guess):
- under 1 minute: about 95-130 lines (94 have a saved time under 10 s, 130 under 60 s);
- under 10 minutes: about 160-200 lines (163 have a saved time under 600 s, plus some of the 111
  lines without a signal).
With `--time-limit 300` on 8 CPUs, the whole list takes at most 356 × 300 s / 8 ≈ 3.7 h, and in
practice less, since the first ~100 lines take seconds.

The list also carries `saved_grb10_obj`: a saved Gurobi 10 objective whose saved bound equals it, if
any, for comparison with the new value (it is not used by the merge). It comes from runs with
default tolerances, and some runs of the original model in `vpc-preprocess.csv` are off: they
report a better optimum than the presolved model's run and the stored value (neos-5078479-escaut
8975.59 vs 9682.338177, neos-1420205 30.000023 vs 40, supportcase25 0.0373 vs 0.0483), so read it
as a hint only.
