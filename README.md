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
8. You can test the code with `make test_debug` or `make test_release`, depending on which version you compiled. Alternatively, run [`test/run_test.sh`](test/run_test.sh), which assumes the `Debug` version has been compiled.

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

To run experiments with a set of instances, you can either use (1) [`scripts/run_experiments.sh`](scripts/run_experiments.sh), which will by default put output in the `results` folder, or (2) set up a batch of runs using [`scripts/prepare_batch.sh`](scripts/prepare_batch.sh), which will save a list of commands to a file `job_list_$MODE.txt`, where `$MODE` is the last argument into the `prepare_batch.sh` script.
You will either need to export the shell variable `VPC_DIR`, pointing to the root directory of the repository, or enter it when prompted by the script.

The `run_experiments.sh` script takes four arguments:
1. the full path to an instance (in .mps or .lp format, possibly compressed with `gzip` or `bz2`) or a set of instances given in a file with extension `.instances` or `.batch`, with a specific format detailed below
2. the path to a directory where you wish to save results
3. the type of experiments to run; options are: "preprocess" (presolve instances), "bb0" (run each instance 7 times without cuts to gather baseline statistics), or "bb" (run each instance with VPCs from 2, 4, 8, 16, 32, and 64 term disjunctions)
4. [optional] extra arguments you wish to pass, in quotation marks, which will overwrite any defaults, and specifically it will not loop over various b&b tree depths, so the `-d` option needs to be set manually in this case

For example, you can call 
```
scripts/run_experiments.sh data/instances/original/miplib2/bm23.mps.gz results bb "-d 32 -t 120"
```
to run instance `bm23.mps`, send output to `results`, use up to a 32-term disjunction, and enforce a timelimit of 120 seconds (as opposed to the default of an hour).

If the first argument to [`run_experiments.sh`](scripts/run_experiments.sh) is not an instance, it needs to be a file with extension `.instances` or `.batch`.
The former is for a set of instances that should be run one-by-one, and the latter is for sets of instances that should be run in parallel.
For `.instances` files, the lines must either be full paths and end with .mps/.lp, such as `${VPC_DIR}/data/instances/original/miplib2/bm23.mps`, or be _relative_ paths to instances *without* the extension, relative to the directory `data/instances`, such as `original/miplib2/bm23` (the extension *must* be left out from each line in this case).
For `.batch` files, a new batch is indicated by a line that ends with a forward slash, e.g., `batchname/`.
Under each batch, instances should be indicated with relative paths just as in `.instances` files.
For examples, see [`scripts/test.instances`](scripts/test.instances) and [`scripts/test.batch`](scripts/test.batch).

If you run experiments in batch mode, or generally save results in `/path/to/results/*/vpc-{type}.csv`, where `*` is a set of folders, then you can call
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