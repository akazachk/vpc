# V-Polyhedral Disjunctive Cuts
#### [Aleksandr M. Kazachkov](https://akazachk.github.io)
#### Based on joint work with Egon Balas

[![DOI](https://zenodo.org/badge/167045317.svg)](https://doi.org/10.5281/zenodo.14340371)

This project contains the code for one implementation of the *V-polyhedral disjunctive cut paradigm*. Some more details can be found in Chapter 4 of my [dissertation](https://akazachk.github.io/pubs/dissertation.pdf), [talk slides from the INFORMS Annual Meeting in 2018](https://akazachk.github.io/pubs/INFORMS2018.pdf), [poster at NemFest 2017](https://akazachk.github.io/pubs/Nemfest2017.pdf), or video at a [2021 GERAD seminar](https://youtu.be/TyWemNwPGq0?t=4).

## Documentation

If [`doxygen`](https://www.doxygen.nl/index.html) is installed, type `make doxygen` for documentation on classes and functions in the code. This documentation is still incomplete.

## Installation

1. Check that the [dependencies](#dependencies) are present in your system. You may need to install [`homebrew`](https://brew.sh) on a Mac in order to download the dependencies, and installation on Windows has never been tested.
2. Clone the code by typing (in your terminal) `git clone git@github.com:akazachk/vpc.git` if you have a GitHub account and your SSH key has been added to it, or `git clone git://github.com/akazachk/vpc.git` otherwise. This will create a directory `vpc` and download the project code there.
3. Save this location via `export VPC_DIR=$PWD/vpc` (modified as needed if you change the directory you are located in, or the name of the `vpc` folder). Check that this worked via the output of `echo $VPC_DIR`. It will help (but is not necessary) to add the full path to the `vpc` directory via a definition of `VPC_DIR` in your `.bashrc` or `.zprofile` preference files in your home directory.
4. Install [Cbc](https://github.com/coin-or/Cbc) by running [`setup/install_coin.sh`](setup/install_coin.sh). If there are any problems, please start an issue (in this project, [coinbrew](https://github.com/coin-or/coinbrew), or [Cbc](https://github.com/coin-or/Cbc)). This step can be customized (e.g., if Cbc is already installed), but it is crucial that the latest Cbc version is compiled with the macro `SAVE_NODE_INFO` defined. See also [known issues](#known-issues).
5. [Optional] Install Gurobi or CPLEX.
6. Choose the appropriate options in the [`Makefile`](Makefile) under `Variables user should set`: `PROJ_DIR`, for the location of the repository, and `COIN_OR`, for where Cbc is installed. If you wish to use Gurobi, set `USE_GUROBI=1` under `Options for solvers`, and set `GUROBI_DIR` appropriately. Similarly, set `USE_CPLEX=1` and `CPLEX_DIR` if you wish to use CPLEX. If you are not using Gurobi or CPLEX, make sure to set `USE_GUROBI=0` and `USE_CPLEX=0`, as appropriate.
7. There are two compilation modes: `debug` and `release`. These can be compiled with `make [debug or release]`, which creates the executable `vpc` in a new subdirectory `Debug` or `Release` of the main folder.
8. You can test the code with `make test_debug` or `make test_release`, depending on which version you compiled. Alternatively, run [`test/run_test.sh`](test/run_test.sh), which uses the `Debug` version (`-r` for `Release`) and passes any further options to `vpc`; `test/run_test.sh -e` is an end-to-end test of the experiment scripts below (add `-B 530` to use Cbc instead of Gurobi).

## Dependencies

1. *Operating system*: This code has been tested on Linux and Mac operating systems. It is assumed that the installer has some familiarity and comfort with running commands in the terminal. Root access may be needed to get the proper dependencies installed. If you do not have root access, contact your system adminstrator for support.

2. *Compiler*: You will need a compiler (typically `g++` on Linux and `clang` on Mac).
You may need to check compatibility with your version of `clang` or `g++` (for example, for the [inline variable features](https://github.com/akazachk/vpc/commit/0974799ec01e4a9135a58d48c03c5afa09756419#diff-b16b01e4c6bc7937a16cdc866415fcb3cc1c882a79dda4543dc626056a698f00) that this code uses from C++17, at least version 7 of `g++` is needed).
If using Gurobi, make sure that the same compiler is used when running [`install_coin.sh`](setup/install_coin.sh) and the one used to generate `libgurobi_c++.a`, which can be rebuilt in the Gurobi directory (located at, say, `${GUROBI_HOME}`), under `${GUROBI_HOME}/src/build`.

3. *Terminal*: Some of the scripts use `bash`, but can probably be adapted to other shells. Your `bash` version should be at least version 4. Recently, MacOS comes with `zsh` instead of `bash`, and most of the time this should be fine, but if needed, use [`homebrew`](https://brew.sh) to install `bash` (via `homebrew install bash`).

4. *Branch-and-bound code*: The VPC code relies on [Cbc](https://github.com/coin-or/Cbc), which is installed via the [`setup/install_coin.sh`](setup/install_coin.sh) script. The script requires you to have `wget`. See also some additional [Cbc comments](#cbc-comments) below.

5. *COIN-OR*: For Cbc, ensure that you have compiled with `SAVE_NODE_INFO` defined using `ADD_CXXFLAGS="-DSAVE_NODE_INFO"`. You may need `gfortran`, `pkg-conf`, `LAPACK`, and `BLAS`. It may also be necessary to use `--with-cplex=false` as an option in the `coinbrew` commands, if [Osi](https://github.com/coin-or/Osi)'s configure script detects the CPLEX library through `CPXgetstat` but the CPLEX include directory is not found (see https://github.com/coin-or/coinbrew/issues/49).

6. *Environment variables*: There shoud be an environment variable `VPC_DIR` pointing to the local repository location, or this variable can be defined in each of the scripts: [`setup/install_coin.sh`](setup/install_coin.sh), [`test/run_test.sh`](test/run_test.sh), and others.

7. *Git*: The [`Makefile`](Makefile) assumes that `git` is at least version 2, to use the `-C` option to get the version of `Cbc` and `Clp`.

8. *Other*: You will need `zlib1g-dev` and `libreadline-dev`.

9. *Optional*: There are some optional libraries, such as `libbz2-dev`, that are linked to in [`Makefile`](Makefile). If these are missing, _remove the corresponding linking in the Makefile_.

## Execution

To run the code, a basic call will look like:

```
${VPC_DIR}/[Debug or Release]/vpc -f filename -d num_disj_terms
```

The flag `-f` is used to specify the filename. Then `-d` takes an integer (the number of disjunctive terms to generate, though we also use this for the number of split disjunctions). Other options are described when calling the code with `--help` or `-h`.

## Advanced Execution

To run experiments on a set of instances, first write a job list with [`scripts/prepare_run.sh`](scripts/prepare_run.sh), then run it with [`scripts/run_experiments.sh`](scripts/run_experiments.sh).
`prepare_run.sh` needs the shell variable `VPC_DIR`, pointing to the root directory of the repository; both scripts print their options with `-h`.
```
export VPC_DIR=/path/to/vpc
scripts/prepare_run.sh [options] instance_list results_dir mode   # writes job_list_<mode>.txt
scripts/run_experiments.sh -n -c 0,2,4,6,8,10 job_list_<mode>.txt  # dry run
nohup scripts/run_experiments.sh -c 0,2,4,6,8,10 job_list_<mode>.txt > run.out 2>&1 &
```

The instance list has one instance per line, as a path relative to the instance directory (`-i`, default `~/instances`) without the extension, such as `presolved_gurobi/miplib2017/prod1_presolved`; see [`data/experiments`](data/experiments) for examples.
After a comma, a line may add `vpc` options for that instance only (for example `,--bb_timelimit=7200`); if these include `-d`, the instance gets one job with that number of disjunctive terms.
The mode sets the experiment: `preprocess` (presolve the instances and solve them), `bb0` (B&B without cuts), `bb` (B&B with VPCs from 2, 4, 8, 16, 32 and 64-term disjunctions), `bb0bb` (both, on the same seeds), and `disjset`, `gmic`, `rounds`, `sparse` and `test`.
Each job writes `vpc-<mode>.csv` and `log.out` to `results_dir/<date>/<mode>/NN_<instance>_d<d>/`.

By default, the B&B runs get the solution: `prepare_run.sh` adds `use_best_bound` (8192) to the B&B strategy (536, Gurobi, becomes 8728) and passes each instance's solution file `~/solutions/<collection>/<name>_gurobi.mst.gz` for the instance `<set>/<collection>/<name>` in the list, or the same name without `.gz` (`-s` changes the directory; this is where [`scripts/move_preprocessed.sh`](scripts/move_preprocessed.sh) puts them), so the solver gets it as a MIP start, with a cutoff and a bound stop at the stored optimum in [`data/ip_obj.csv`](data/ip_obj.csv). Use `-N` to run without solutions, and `-B 530` (or `532`) to use Cbc (or CPLEX) instead of Gurobi.
Other options: `-x "..."` adds `vpc` options to every job (for example `-x "--random_seed=7919 --bb_runs=20"`), `-C` saves each job's cuts in its folder, and `-p <earlier results_dir/date/mode>` makes each job load the cuts that the earlier run saved for the same instance and `d`.

`run_experiments.sh` runs the jobs with [GNU parallel](https://www.gnu.org/software/parallel/), one job per CPU given with `-c`, each pinned to its CPU with `taskset` (through [`scripts/pin_run.sh`](scripts/pin_run.sh)); `-c none -j N` turns the pinning off.
If the machine stops partway, run the same command again with `-r`: it skips the jobs that finished and reruns the others.
Without GNU parallel, it runs the jobs one at a time.
For timing comparisons, put every job on the same kind of core, alone on it: on a CPU with P-cores and E-cores, such as the i9-13900K (P-core threads usually CPUs 0-15, in sibling pairs; E-cores 16-31; check with `lscpu -e=CPU,CORE,MAXMHZ`), use one thread per P-core, such as `-c 0,2,4,6,8,10`, and avoid other heavy work on the machine while the jobs run.

[`scripts/check_files.sh`](scripts/check_files.sh) checks that the instances of a list exist, and [`scripts/move_preprocessed.sh`](scripts/move_preprocessed.sh) moves presolved instances and their solutions into place after a `preprocess` run.
If results are saved in `/path/to/results/*/vpc-{type}.csv`, where `*` is a set of folders, then you can call
```
scripts/merge.sh /path/to/results type
```
to merge (and sort) the results to `/path/to/results/vpc-{type}.csv`.
The [`merge.sh`](scripts/merge.sh) script also takes a third optional argument for where to save the output.

### Saving and reusing cuts

To generate cuts once and reuse them across experiments (for example, to compare different ways of passing the same cuts to the branch-and-bound solver), use
```
${VPC_DIR}/Release/vpc -f filename -d 8 --save_cuts=cuts_d8.txt.gz --bb_runs=0
${VPC_DIR}/Release/vpc -f filename --load_cuts=cuts_d8.txt.gz --bb_runs=7
```
The first call writes the VPCs from every round to the file after cut generation and before any branch-and-bound runs (the file is gzip-compressed if its name ends in `.gz`).
The second call reads the cuts instead of generating them; the number of disjunctive terms is taken from the file, and `VPC_GEN_TIME` is then only the time to load the cuts (the original generation time is stored in the file).
The file also stores the disjunction and PRLP statistics and the number of objectives tried and failures, so the output of a run with loaded cuts matches the run that generated them, except for the timing columns.
The file format is described in [`include/CutIO.hpp`](include/CutIO.hpp), and `make unit_test_cutio` runs a unit test of reading and writing.

### Tests

Unit tests use [Catch2](https://github.com/catchorg/Catch2) v2 (the single header [`include/test/catch.hpp`](include/test/catch.hpp)).
Every file `src/test/Test*.cpp` is built, together with the project's objects (not `main.cpp`), into one binary, `<Debug|Release>/vpc_unit_test`, which
```
make unit_test_release COIN_OR_HOME=/path/to/coin-or USE_GUROBI=0
```
builds and runs (`make unit_test` uses the default debug configuration, which links against `${COIN_OR}/buildg`; add `CBC=/path/to/coin-or/build` to use a release COIN-OR build instead).
Pass Catch options with `UNIT_TEST_ARGS`, e.g., `UNIT_TEST_ARGS="[smoke]"`.
The tests read instances from `data/instances/original/miplib2` (under the repository root, or under `${VPC_DIR}` if that is set) and fail when an instance is missing.

[`include/test/CutValidity.hpp`](include/test/CutValidity.hpp) has an LP-based check, used by the tests (it is not part of the `vpc` binary), that cuts are valid for every term of a disjunction:
`checkCutsOnDisjunction(solver, disj, cuts)` builds each term's LP as the cut generator does (root bound changes, then the term's bound changes and inequalities), minimizes each cut's left-hand side over it, and reports every (cut, term) pair whose minimum is below the right-hand side minus `1e-6 * max(1, |rhs|, max |coefficient|)`.
Terms whose LP is proven infeasible are skipped; an LP that stops without proof (iteration, time or objective limit, numerical trouble) is reported as an error, and so is a check in which no term is feasible (unless `allow_vacuous` is set).
It checks cuts against each term's LP relaxation, so it does not apply to cuts strengthened using integrality, and it does not look at nodes pruned by bound.
`checkCutsOnSolution(cuts, sol, errors)` checks that no cut removes a known solution.
Cuts saved with `--save_cuts` can be checked after reading them with `readCutsFromFile` (the cut file does not store the disjunction).
`UNIT_TEST_ARGS="[cut_validity]"` runs these tests (VPCs on bm23 and p0033 with 8 terms).

[`test/identity_smoke.sh`](test/identity_smoke.sh) checks that a build gives the same cuts and branch-and-bound results with default settings on a fixed set of (instance, depth) pairs:
```
test/identity_smoke.sh baseline   # on the base build: run every pair 10 times and classify it as stable or unstable
test/identity_smoke.sh compare    # on the new build: run every pair and compare with the baseline
```
A pair is stable when all baseline runs save the same cuts (`--save_cuts`, ignoring `GEN_TIME`).
For stable pairs, `compare` requires the same cut file and the same parameters (except paths), exit reason, bounds, and branch-and-bound objective, bound, node, and iteration columns of the log (read by header name; time columns are ignored).
A column that already varied between the baseline runs of a pair is not compared for that pair (`compare` prints how many), and a column that is in only one of the two logs is reported, not failed.
Unstable pairs are only reported, with a count of runs that give a cut file not seen in the baseline.
`compare` fails when a stable pair differs, a run fails, or a pair is missing from the baseline.
`baseline` needs at least 2 runs per pair and does not overwrite an existing baseline without `--force`.
The baseline is saved in [`test/identity_baseline`](test/identity_baseline); it depends on the machine and the COIN-OR build (recorded in `summary.txt`), so on another machine first run `baseline` with a build of the base commit and `-B` pointing to a new directory. Run `test/identity_smoke.sh -h` for the options (binary, number of runs, parallel jobs, a subset of pairs).

### Farkas certificates and monoidal strengthening

[`include/strengthen.hpp`](include/strengthen.hpp) and [`include/verify.hpp`](include/verify.hpp) (ported from [akazachk/strengthening](https://github.com/akazachk/strengthening)) are library code; the `vpc` run does not call them.
`getCertificatesForCuts(v, status, cuts, disj, solver)` computes, for every cut and every feasible term of the disjunction, the multipliers on the term's rows and column bounds that prove the cut valid for that term (the row order is in [`include/CutCertificate.hpp`](include/CutCertificate.hpp); the changes common to all terms come first).
By default the multipliers are the dual solution of the term's LP minimizing the cut; with `make USE_EIGEN=1 EIGEN_DIR=/path/to/eigen3` they are computed from the optimal basis with [Eigen](https://eigen.tuxfamily.org), as in akazachk/strengthening (after switching `USE_EIGEN`, rebuild `src/cut/strengthen.cpp`).
Infeasible terms get no certificate.
`getCutFromCertificate`, `getRhsFromCertificate`, and `checkCut` rebuild and check a cut from its certificate, and `strengthenCuts(cuts, v, disj, solver)` applies monoidal strengthening to the coefficients on integer variables (disjunctions given by bound changes only).
`UNIT_TEST_ARGS="[strengthen]"` runs the tests (VPCs on bm23 and p0033 with 8 terms).

## Details

There are many parameters that can be set from the command line. Run with `-h` or `--help` option to see these parameters. There are several more that are not currently able to be set from the command line, as they are assumed to generally be "constants"; a description of these can be found in [`VPCParameters.hpp`](include/VPCParameters.hpp).

The key parts of the code are the classes [`Disjunction`](include/common/Disjunction.hpp) (an abstract class), [`CglVPC`](include/CglVPC.hpp), and [`PRLP`](include/PRLP.hpp). The user must specify a disjunction to `CglVPC` and a set of parameters (given as the struct `VPCParameters`). The disjunction should inherit from `Disjunction` and provide a set of disjunctive terms (the vector `terms`) and their number (`num_terms`); see for example the [`SplitDisjunction`](include/SplitDisjunction.hpp) class. Each term is a `DisjunctiveTerm` defined in [`Disjunction.hpp`](include/common/Disjunction.hpp) and contains the following members: 
1. `CoinWarmStart* basis`, the optimal basis for that term
2. `obj`, the objective for that term (used in `CglVPC` for ensuring the term is correctly reconstructed)
3. `changed_var`, `changed_bound`, `changed_value`, `ineqs` vectors, which state which bounds need to be changed or inequalities to be added to define the disjunction.

In addition, a `Disjunction` has a few optional members:
1. `name`, a name for the disjunction
2. the set of bounds changed or inequalities added at the root node that apply to all disjunctive terms
3. `integer_sol` and `integer_obj`, an integer-feasible solution and its objective value
4. `timer`, a way to do timing via `VPCTimeStats`

Before running `generateCuts` from `CglVPC`, ensure that the cut limit is properly set (especially when cuts are done in rounds or multiple disjunctions are used per round, the user must decide how to set the cut limit before each call to `generateCuts`).

## Known Issues

1. When installing COIN-OR projects, you may receive an error of type `BADCERT_NOT_TRUSTED`, which happens for example on HiPerGator at the University of Florida. One (very unsafe) work around is adding the option `git config http.sslVerify false` (you may need to add it globally, with `git config --global http.sslVerify false`).
2. On HiPerGator, the installation of Cbc will also fail if lapack is requested, but the lapack module is not loaded. The lapack module may not work with the latest gcc version, so you may need to first invoke `module load gcc/8.2.0` then `module load lapack`; consult `module spider lapack` for updated compatibility. Afterwards, add the lapack library to your path via `export LIBRARY_PATH=$LIBRARY_PATH:$HPC_LAPACK_LIB`. At that point, rerun the COIN-OR installation script.

## Cbc Comments

The project was previously extensively tested with Cbc version 2.9 (up to revision 2376 in the subversion history), though this backwards compatibility is no longer actively maintained. Performance in the main/trunk and 2.10 versions has been more unstable. Specifically, Cbc version 2.10 will probably *not* work. See the related issue [#12](https://github.com/akazachk/vpc/issues/12). In particular, as of 2020/03/27, we need to compile the development branch of Cbc with `SAVE_NODE_INFO` defined (using `ADD_CXXFLAGS="-DSAVE_NODE_INFO"`) to enable access to the `parentNode` code in `CbcModel`. In addition, if the Cbc commit is before [0f6ffed](https://github.com/coin-or/Cbc/commit/0f6ffed4c26daaf75edac2f87b70f3cc40cb12fd), we need to comment out the line `currentNode_ = NULL` in `CbcModel.cpp` around [line CbcModel.cpp:15392](https://github.com/coin-or/Cbc/blob/53f34cfea21360091608b02a041a962b2be7d6bc/src/CbcModel.cpp#L15390-L15391).

## Future

There are many things left to be implemented in the future:
1. Cuts that do not cut off the LP optimum (this capability will be controlled by the parameter `PRLP_beta`).
2. Objective functions based on intermediate nodes of the partial branch-and-bound tree, to cut off points other than the LP optimum.
3. Dynamic disjunctions, in which cutting and branching are alternated.
4. Strengthening cuts -- see the related [MIP 2021 talk](https://www.youtube.com/watch?v=axqaOED4CXQ).
5. Reduced dependence on Cbc; e.g., introduce compatibility with [HiGHS](https://highs.dev) and/or [SCIP](https://scipopt.org).

### How to cite

To cite the contents of this repository, please cite both the paper and this repo, using their respective DOIs.

Below is a BibTex entry for citing the paper.

```
@article{BalKaz26_vpc-mpa,
    author    = {Balas, Egon and Kazachkov, Aleksandr M.},
    title     = {{$\mathcal{V}$}-Polyhedral Disjunctive Cuts},
    journal   = {Math. Program.},
    fjournal  = {Mathematical Programming},
    volume    = {215},
    number    = {1-2},
    pages     = {507--537},
    month     = 1,
    year      = {2026},
    doi       = {10.1007/s10107-025-02227-y},
    url       = {https://doi.org/10.1007/s10107-025-02227-y},
}
```

Below is a BibTex entry for citing the latest release of the code.

```
@misc{BalKaz26_vpc-github,
  author    = {Balas, Egon and Kazachkov, Aleksandr M.},
  title     = {Code for ``{$\mathcal{V}$}-Polyhedral Disjunctive Cuts''},
  year      = {2024},
  doi       = {10.5281/zenodo.14340371},
  url       = {https://github.com/akazachk/vpc},
}
```

## Contact Information
[Aleksandr M. Kazachkov](https://akazachk.github.io),
[akazachk AT discreteopt DOT com](https://akazachk.github.io/email)