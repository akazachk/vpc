#!/usr/bin/env python3
"""Gurobi presolve-and-solve sweep over an instance tree (issue #177).

Driven by gurobi_presolve_solve.sh, which runs the jobs with GNU parallel, pins each to one CPU with
taskset (pin_run.sh) and logs the clock of that CPU (clock_log.sh). Subcommands:

  jobs      print one shell command per job still to do (phase presolve or solve), one per line
  presolve  presolve one instance once and write <presolved_dir>/<set>/<name>_presolved.mps.gz
  solve     solve one model (original or presolved) with one seed; write one CSV row and the best solution
  finalize  merge the rows into gurobi.csv and presolve.csv, add the clock summaries, and copy the best
            solution of each model to <sol_dir>/<set>/<name>_gurobi.mst.gz or <name>_presolved_gurobi.mst.gz

Layout (all relative to --out_dir unless noted):
  rows/presolve/<set>/<name>.csv                       one row per presolve
  rows/solve/<set>/<name>__<version>__s<k>.csv         one row per solve (version = original or presolved)
  logs/presolve/<set>/<name>.log, logs/solve/<set>/<name>__<version>__s<k>.log    Gurobi logs
  mst/<set>/<name>__<version>__s<k>.mst.gz             best solution of each solve
  clock/<set>/<name>__<version>__s<k>.csv (+ _summary.csv)   clock samples of the job's CPU (clock_log.sh)
  gurobi.csv, presolve.csv, solutions.csv, not_optimal.csv   written by finalize

Seeds: seed index k = 1..num_seeds gets Gurobi Seed = base_seed * k, as vpc does for its B&B runs
(BBHelper.cpp: random_seed = initial_random_seed * (run_ind + 1), with RANDOM_SEED default 628).

Resuming: a job whose row exists is skipped, except a presolve or solve that ended in an error (Python or
Gurobi exception), a solve that was interrupted or ran out of memory, and a presolve or solve that hit a
time limit smaller than the current one (so calling again with a larger
--timelimit reruns only those); a solve's old row, log, solution and clock files are moved to superseded/
first. --force redoes everything.
"""

import argparse
import csv
import datetime
import gzip
import hashlib
import math
import os
import platform
import shlex
import shutil
import socket
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_SETS = ['coral', 'miplib2', 'miplib3', 'miplib2003', 'miplib2010', 'miplib2017', 'neos']
MODEL_EXTS = ['.mps', '.lp', '.rew', '.rlp', '.ilp', '.opb']
COMPRESS_EXTS = ['.gz', '.bz2', '.7z', '.zip', '.xz']
VERSIONS = ['original', 'presolved']

PRESOLVE_COLUMNS = [
    'instance', 'set', 'status', 'error', 'timelimit', 'presolve_time', 'work',
    'orig_rows', 'orig_cols', 'orig_nonzeros', 'orig_int_vars', 'orig_sense',
    'pres_rows', 'pres_cols', 'pres_nonzeros', 'pres_int_vars', 'pres_bin_vars', 'pres_sense', 'pres_objcon',
    'log_removed',
    'orig_file', 'orig_md5', 'pres_file', 'pres_md5',
    'params', 'seed',
    'gurobi_version', 'gurobipy_version', 'python_version', 'host', 'cpu_model', 'cpu', 'core_id',
    'cpu_max_mhz', 'governor', 'epp', 'scaling_driver', 'no_turbo', 'affinity', 'kernel', 'vpc_commit',
    'start_epoch', 'end_epoch',
]

SOLVE_COLUMNS = [
    'instance', 'set', 'version', 'seed_index', 'seed', 'status', 'error',
    'timelimit', 'runtime', 'work', 'nodes', 'simplex_iters', 'sense',
    'root_lp', 'root_lp_time', 'root_passes',
    'root_end', 'root_end_time', 'root_end_bound', 'root_end_lp',
    'root_end_incumbent', 'root_end_incumbent_time',
    'first_sol', 'first_sol_time', 'best_sol', 'best_sol_time', 'final_bound', 'final_gap',
    'sol_count', 'num_incumbents', 'mst_file',
    'params',
    'gurobi_version', 'gurobipy_version', 'python_version', 'host', 'cpu_model', 'cpu', 'cpu_end', 'core_id',
    'cpu_max_mhz', 'governor', 'epp', 'scaling_driver', 'no_turbo', 'affinity', 'kernel', 'vpc_commit',
    'start_epoch', 'end_epoch',
    'instance_file', 'instance_bytes', 'log_file',
]

# Solves with these statuses did not finish properly and are rerun on resume
RERUN_STATUSES = {'ERROR', 'INTERRUPTED', 'MEM_LIMIT'}

CLOCK_COLUMNS = ['clock_samples', 'clock_min_mhz', 'clock_mean_mhz', 'clock_max_mhz', 'clock_twmean_mhz',
                 'clock_slow_mhz', 'clock_frac_slow', 'clock_file',
                 'max_core_temp_c', 'max_pkg_temp_c', 'core_throttle_delta', 'pkg_throttle_delta', 'mean_pkg_watts']


MACHINE_FIELDS = ['core_temp_mC', 'pkg_temp_mC', 'core_throttle_count', 'pkg_throttle_count', 'pkg_energy_uj']


class _MachineWindow:
    """Machine-log statistics of one solve on one CPU, fed the samples from the last one before the solve
    started to the first one after it ended: max core/package temperature (C) over the samples taken while
    it ran, growth of the throttle counters, and mean package power (W) from the energy counter."""

    def __init__(self, start, end):
        self.start, self.end = start, end
        self.inside = 0
        self.max_temp = [None, None]
        self.first_thr = [None, None]
        self.last_thr = [None, None]
        self.n_thr = [0, 0]
        self.joules = self.secs = 0.0
        self.prev_energy = None  # (time, energy) of the previous sample with an energy value

    def add(self, t, vals):
        if self.start <= t <= self.end:
            self.inside += 1
            for k in (0, 1):
                v = vals[k]
                if v is not None and (self.max_temp[k] is None or v > self.max_temp[k]):
                    self.max_temp[k] = v
        for k in (0, 1):
            v = vals[2 + k]
            if v is not None:
                if self.first_thr[k] is None:
                    self.first_thr[k] = v
                self.last_thr[k] = v
                self.n_thr[k] += 1
        e = vals[4]
        if e is not None and self.prev_energy is not None and e >= self.prev_energy[1] and t > self.prev_energy[0]:
            self.joules += (e - self.prev_energy[1]) / 1e6  # a negative step is a wrap-around: skipped
            self.secs += t - self.prev_energy[0]
        self.prev_energy = (t, e) if e is not None else None

    def result(self):
        if self.inside == 0:
            return {}  # no sample while the solve ran (e.g., the machine log was not running then)
        out = {}
        for k, col in ((0, 'max_core_temp_c'), (1, 'max_pkg_temp_c')):
            if self.max_temp[k] is not None:
                out[col] = self.max_temp[k] / 1000
        for k, col in ((0, 'core_throttle_delta'), (1, 'pkg_throttle_delta')):
            if self.n_thr[k] >= 2:  # one reading gives no growth (unknown, not 0)
                out[col] = int(self.last_thr[k] - self.first_thr[k])
        if self.secs > 0:
            out['mean_pkg_watts'] = round(self.joules / self.secs, 1)
        return out


def machine_stats(paths, queries):
    """Statistics of each solve from machine_clock_log.sh's CSVs of one host, read once as a stream.

    paths: the host's machine logs, oldest first (each in time order); queries: {key: (cpu, start, end)}.
    Returns {key: stats dict} (see _MachineWindow). Memory does not grow with the length of the logs."""
    by_cpu = {}
    for key, (cpu, start, end) in queries.items():
        by_cpu.setdefault(str(cpu), []).append((start, end, key))
    for q in by_cpu.values():
        q.sort(key=lambda x: x[0])
    nxt = {c: 0 for c in by_cpu}  # next query (by start) of each CPU not yet opened
    active = {c: [] for c in by_cpu}  # open windows: (key, _MachineWindow)
    prev = {}  # last sample of each CPU: (t, vals)
    results = {}

    def num(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return None
    for path in paths:
        try:
            f = open(path, newline='')
        except OSError:
            continue
        with f:
            rd = csv.reader(f)
            head = next(rd, None)
            if not head or 'epoch' not in head or 'cpu' not in head:
                continue
            ie, ic = head.index('epoch'), head.index('cpu')
            idx = [head.index(k) if k in head else None for k in MACHINE_FIELDS]
            for r in rd:
                try:
                    c = r[ic]
                    t = float(r[ie])
                except (IndexError, ValueError):
                    continue
                if c not in by_cpu:
                    continue
                vals = tuple(num(r[i]) if i is not None and i < len(r) else None for i in idx)
                qs, i = by_cpu[c], nxt[c]
                while i < len(qs) and qs[i][0] <= t:  # solves that started by now: open their windows
                    w = _MachineWindow(qs[i][0], qs[i][1])
                    if c in prev:
                        w.add(*prev[c])  # the last sample before the start
                    active[c].append((qs[i][2], w))
                    i += 1
                nxt[c] = i
                still = []
                for key, w in active[c]:
                    w.add(t, vals)
                    if t > w.end:  # first sample after the end closes the window
                        results[key] = w.result()
                    else:
                        still.append((key, w))
                active[c] = still
                prev[c] = (t, vals)
    for c in active:
        for key, w in active[c]:
            results[key] = w.result()
    return results


def clock_stats(path, slow_mhz):
    """Time-weighted mean MHz and the fraction of time below slow_mhz, from clock_log.sh's raw samples.

    Each sample counts for the time until the next one (the last one for the median gap)."""
    pts = []
    try:
        with open(path, newline='') as f:
            for r in csv.DictReader(f):
                if r.get('khz'):
                    pts.append((float(r['epoch']), float(r['khz']) / 1000))
    except (OSError, ValueError):
        return {}
    if not pts:
        return {}
    gaps = [b[0] - a[0] for a, b in zip(pts, pts[1:])]
    last_gap = sorted(gaps)[len(gaps) // 2] if gaps else 1.0
    weights = gaps + [last_gap]
    total = sum(weights)
    if total <= 0:
        return {}
    tw = sum(w * mhz for w, (_, mhz) in zip(weights, pts)) / total
    slow = sum(w for w, (_, mhz) in zip(weights, pts) if mhz < slow_mhz) / total
    return {'clock_twmean_mhz': round(tw, 1), 'clock_slow_mhz': slow_mhz, 'clock_frac_slow': round(slow, 4)}


# ---------------------------------------------------------------- helpers

def instance_name(filename):
    """Name of an instance file without its model and compression extensions (e.g., air04.mps.gz -> air04)."""
    name = os.path.basename(filename)
    for ext in COMPRESS_EXTS:
        if name.endswith(ext):
            name = name[:-len(ext)]
            break
    for ext in MODEL_EXTS:
        if name.endswith(ext):
            return name[:-len(ext)]
    return None


def find_instances(inst_dir, sets):
    """{(set, name): path} for the model files directly under inst_dir/<set>/ (several files for one name: error)."""
    found = {}
    for s in sets:
        d = os.path.join(inst_dir, s)
        if not os.path.isdir(d):
            print(f'gurobi_presolve_solve.py: no folder {d}; skipping set {s}', file=sys.stderr)
            continue
        for f in sorted(os.listdir(d)):
            path = os.path.join(d, f)
            name = instance_name(f)
            if name is None or not os.path.isfile(path):
                continue
            if (s, name) in found:
                sys.exit(f'gurobi_presolve_solve.py: two files for instance {s}/{name}: '
                         f'{found[(s, name)]} and {path}')
            found[(s, name)] = path
    return found


def presolved_path(pres_dir, s, name):
    return os.path.join(pres_dir, s, name + '_presolved.mps.gz')


def solution_path(sol_dir, s, name, version):
    stub = name + ('_presolved' if version == 'presolved' else '')
    return os.path.join(sol_dir, s, stub + '_gurobi.mst.gz')


def job_stub(name, version, k):
    return f'{name}__{version}__s{k}'


def read_row(path):
    try:
        with open(path, newline='') as f:
            rows = list(csv.DictReader(f))
        return rows[0] if rows else None
    except OSError:
        return None


def write_row(path, columns, row):
    """Write one CSV row with header atomically (temporary file, then rename)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction='ignore')
        w.writeheader()
        w.writerow({c: fmt(row.get(c, '')) for c in columns})
    os.replace(tmp, path)


def fmt(v):
    if v is None:
        return ''
    if isinstance(v, float):
        if math.isinf(v) or math.isnan(v):
            return str(v)
        return repr(v)  # full precision
    return v


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_text(path, default=''):
    try:
        with open(path) as f:
            return f.read().strip()
    except OSError:
        return default


def current_cpu():
    """The logical CPU this process is running on now (field 39 of /proc/self/stat), or ''."""
    stat = read_text('/proc/self/stat')
    try:
        return int(stat[stat.rindex(')') + 2:].split()[36])
    except (ValueError, IndexError):
        return ''


def cpu_model():
    """CPU model name, as vpc's main.cpp reads it ("model name" in /proc/cpuinfo)."""
    for line in read_text('/proc/cpuinfo').splitlines():
        if line.startswith('model name'):
            return line.split(':', 1)[1].strip()
    return platform.processor()


def hardware(cpu):
    """Host and CPU facts for the row of a job running on logical CPU cpu."""
    sysd = f'/sys/devices/system/cpu/cpu{cpu}'
    max_khz = read_text(f'{sysd}/cpufreq/cpuinfo_max_freq')
    try:
        affinity = sorted(os.sched_getaffinity(0))
        affinity = ' '.join(str(c) for c in affinity) if len(affinity) <= 8 else f'{len(affinity)} CPUs'
    except AttributeError:
        affinity = ''
    return {
        'host': socket.gethostname(),
        'cpu_model': cpu_model(),
        'cpu': cpu,
        'core_id': read_text(f'{sysd}/topology/core_id'),
        'cpu_max_mhz': int(max_khz) // 1000 if max_khz.isdigit() else '',
        'governor': read_text(f'{sysd}/cpufreq/scaling_governor'),
        'epp': read_text(f'{sysd}/cpufreq/energy_performance_preference'),
        'scaling_driver': read_text(f'{sysd}/cpufreq/scaling_driver'),
        'no_turbo': read_text('/sys/devices/system/cpu/intel_pstate/no_turbo'),
        'affinity': affinity,
        'kernel': platform.release(),
        'python_version': platform.python_version(),
        'vpc_commit': os.environ.get('VPC_COMMIT', ''),
    }


def gurobi_versions(gp):
    return {
        'gurobi_version': '.'.join(str(x) for x in gp.gurobi.version()),
        'gurobipy_version': getattr(gp, '__version__', ''),
    }


def set_params(model, args, seed, logfile):
    """Parameters of every presolve and solve: MIPGap, IntegralityFocus, TimeLimit, Threads, Seed."""
    model.setParam('LogToConsole', 0)
    model.setParam('LogFile', logfile)
    params = {
        'MIPGap': args.mipgap,
        'IntegralityFocus': args.integrality_focus,
        'TimeLimit': args.timelimit,
        'Threads': args.threads,
        'Seed': seed,
    }
    for k, v in params.items():
        model.setParam(k, v)
    return ' '.join(f'{k}={v}' for k, v in params.items())


def int_vars(model):
    return model.NumIntVars


def sense_name(model):
    return 'max' if model.ModelSense < 0 else 'min'


# ---------------------------------------------------------------- presolve

class PresolveTimeLimit(Exception):
    pass


def presolve_removed(logfile, start):
    """From the part of a Gurobi log written after byte start: 'all' if it says presolve removed all rows and
    columns, (rows, cols) from its last "Presolve removed R rows and C columns" line, or None if neither."""
    import re
    try:
        with open(logfile, 'rb') as f:
            f.seek(start)
            text = f.read().decode('utf-8', 'replace')
    except OSError:
        return None
    if 'Presolve: All rows and columns removed' in text:
        return 'all'
    found = re.findall(r'Presolve removed (\d+) rows and (\d+) columns', text)
    return (int(found[-1][0]), int(found[-1][1])) if found else None


def cmd_presolve(args):
    import gurobipy as gp
    row = {'instance': args.name, 'set': args.set, 'orig_file': args.instance, 'seed': args.seed,
           'start_epoch': time.time()}
    cpu = current_cpu()
    row.update(hardware(cpu))
    row.update(gurobi_versions(gp))
    dest = presolved_path(args.presolved_dir, args.set, args.name)
    try:
        row['orig_md5'] = md5(args.instance)
        os.makedirs(os.path.dirname(args.logfile), exist_ok=True)
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 1)
        env.setParam('LogToConsole', 0)
        env.setParam('LogFile', args.logfile)
        env.start()
        m = gp.read(args.instance, env)
        row['params'] = set_params(m, args, args.seed, args.logfile)
        row.update(orig_rows=m.NumConstrs, orig_cols=m.NumVars, orig_nonzeros=m.NumNZs,
                   orig_int_vars=int_vars(m), orig_sense=sense_name(m))
        try:
            log_start = os.path.getsize(args.logfile)
        except OSError:
            log_start = 0
        t0 = time.perf_counter()
        p = m.presolve()
        row['presolve_time'] = time.perf_counter() - t0
        row['timelimit'] = args.timelimit
        if row['presolve_time'] >= 0.99 * args.timelimit:
            # Gurobi 14 returns an empty model when presolve stops at the time limit: not a presolved model
            raise PresolveTimeLimit(f'presolve stopped at the time limit ({row["presolve_time"]:.1f} s)')
        try:
            row['work'] = m.Work
        except (gp.GurobiError, AttributeError):
            pass
        if p.NumVars == 0:
            # Gurobi 14 also returns an empty model when presolve stops early, so an empty model counts only
            # if this presolve's log says that every row and column was removed
            removed = presolve_removed(args.logfile, log_start)
            row['log_removed'] = '' if removed is None else ('all' if removed == 'all' else f'{removed[0]} rows {removed[1]} cols')
            if removed is not None and removed != 'all' and removed != (m.NumConstrs, m.NumVars):
                raise PresolveTimeLimit(f'empty presolved model, but the log says presolve removed only '
                                        f'{removed[0]} of {m.NumConstrs} rows and {removed[1]} of {m.NumVars} columns')
            if removed is None and m.NumVars > 0:
                raise PresolveTimeLimit('empty presolved model, but the log does not say that presolve removed '
                                        'every row and column')
        p.ModelName = args.name + '_presolved'
        row.update(pres_rows=p.NumConstrs, pres_cols=p.NumVars, pres_nonzeros=p.NumNZs,
                   pres_int_vars=int_vars(p), pres_bin_vars=p.NumBinVars, pres_sense=sense_name(p),
                   pres_objcon=p.ObjCon)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        tmp = os.path.join(os.path.dirname(dest), '.tmp_' + os.path.basename(dest))  # keeps the .mps.gz ending
        p.write(tmp)
        os.replace(tmp, dest)
        row['pres_file'] = dest
        row['pres_md5'] = md5(dest)
        row['status'] = 'empty' if p.NumVars == 0 else 'ok'
    except Exception as e:  # noqa: BLE001 (any Gurobi or file error goes in the row)
        row['error'] = f'{type(e).__name__}: {e}'.replace('\n', ' ')
        # Gurobi cannot build a presolved model when presolve finds the instance infeasible or unbounded;
        # that is an answer, not a failure, so it is not redone on resume
        if isinstance(e, PresolveTimeLimit):
            row['status'] = 'time_limit'
        else:
            row['status'] = 'no_model' if 'Unable to create presolved model' in str(e) else 'error'
    row['end_epoch'] = time.time()
    write_row(args.row, PRESOLVE_COLUMNS, row)
    print(f'presolve {args.set}/{args.name}: {row["status"]} {row.get("error", "")}')
    return 0 if row['status'] not in ('error', 'time_limit') else 1


# ---------------------------------------------------------------- solve

class RootTracker:
    """Callback state: root LP value, end-of-root bound/LP/incumbent, first and best incumbents."""

    def __init__(self, model):
        self.minimize = model.ModelSense > 0
        self.vars = model.getVars()
        self.obj = model.getAttr('Obj', self.vars)
        self.objcon = model.ObjCon
        try:
            import numpy
            self.np = numpy
            self.obj_np = numpy.array(self.obj, dtype=float)
        except ImportError:
            self.np = None
        self.root_done = False
        self.root_lp = None
        self.root_lp_time = None
        self.root_passes = 0
        self.root_end_time = None
        self.root_end_bound = None
        self.root_end_lp = None
        self.root_inc = None  # (value, time) of the incumbent at the root
        self.first = None  # (value, time)
        self.best = None
        self.num_incumbents = 0

    def better(self, a, b):
        return a < b if self.minimize else a > b

    def relaxation_value(self, model):
        x = model.cbGetNodeRel(self.vars)
        if self.np is not None:
            return self.objcon + float(self.np.dot(self.obj_np, self.np.asarray(x, dtype=float)))
        return self.objcon + math.fsum(c * v for c, v in zip(self.obj, x))

    def __call__(self, model, where):
        from gurobipy import GRB
        if where == GRB.Callback.MIPSOL:
            val = model.cbGet(GRB.Callback.MIPSOL_OBJ)
            t = model.cbGet(GRB.Callback.RUNTIME)
            if self.best is None or self.better(val, self.best[0]):
                self.num_incumbents += 1
                if self.first is None:
                    self.first = (val, t)
                self.best = (val, t)
                if not self.root_done and model.cbGet(GRB.Callback.MIPSOL_NODCNT) == 0:
                    self.root_inc = (val, t)
            return
        if self.root_done:
            return
        if where == GRB.Callback.MIP:
            if model.cbGet(GRB.Callback.MIP_NODCNT) > 0:
                self.root_done = True
                return
            self.root_end_bound = model.cbGet(GRB.Callback.MIP_OBJBND)
            self.root_end_time = model.cbGet(GRB.Callback.RUNTIME)
        elif where == GRB.Callback.MIPNODE:
            if model.cbGet(GRB.Callback.MIPNODE_NODCNT) > 0:
                self.root_done = True
                return
            self.root_passes += 1
            t = model.cbGet(GRB.Callback.RUNTIME)
            self.root_end_time = t
            self.root_end_bound = model.cbGet(GRB.Callback.MIPNODE_OBJBND)
            if model.cbGet(GRB.Callback.MIPNODE_STATUS) == GRB.OPTIMAL:
                val = self.relaxation_value(model)
                if self.root_lp is None:
                    self.root_lp = val
                    self.root_lp_time = t
                self.root_end_lp = val


def status_name(gp, code):
    for k in dir(gp.GRB.Status):
        if not k.startswith('_') and getattr(gp.GRB.Status, k) == code:
            return k
    return str(code)


def cmd_solve(args):
    import gurobipy as gp
    row = {'instance': args.name, 'set': args.set, 'version': args.version, 'seed_index': args.seed_index,
           'seed': args.seed, 'timelimit': args.timelimit, 'instance_file': args.instance,
           'log_file': args.logfile, 'start_epoch': time.time()}
    cpu = current_cpu()
    row.update(hardware(cpu))
    row.update(gurobi_versions(gp))
    try:
        row['instance_bytes'] = os.path.getsize(args.instance)
        os.makedirs(os.path.dirname(args.logfile), exist_ok=True)
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 1)
        env.setParam('LogToConsole', 0)
        env.setParam('LogFile', args.logfile)
        env.start()
        m = gp.read(args.instance, env)
        row['params'] = set_params(m, args, args.seed, args.logfile)
        row['sense'] = sense_name(m)
        tr = RootTracker(m)
        m.optimize(tr)
        row['status'] = status_name(gp, m.Status)
        row['runtime'] = m.Runtime
        row['work'] = m.Work
        row['nodes'] = m.NodeCount
        row['simplex_iters'] = m.IterCount
        row['sol_count'] = m.SolCount
        row['num_incumbents'] = tr.num_incumbents
        row['root_passes'] = tr.root_passes
        row['root_lp'] = tr.root_lp
        row['root_lp_time'] = tr.root_lp_time
        try:
            row['final_bound'] = m.ObjBound
        except (gp.GurobiError, AttributeError):  # an LP (e.g., empty presolved model): bound = optimum
            if m.Status == gp.GRB.OPTIMAL:
                row['final_bound'] = m.ObjVal
        if m.SolCount > 0:
            row['best_sol'] = m.ObjVal
            try:
                row['final_gap'] = m.MIPGap
            except (gp.GurobiError, AttributeError):  # e.g., a presolved model with no integer variables left
                row['final_gap'] = 0.0 if m.Status == gp.GRB.OPTIMAL else ''
            if tr.first:
                row['first_sol'], row['first_sol_time'] = tr.first
                row['best_sol_time'] = tr.best[1]
            else:
                # No MIPSOL callback ran: the model has no integer variables (an LP, e.g., an emptied presolved
                # model), so the one solution is the final one, found at the end of the solve
                row['first_sol'], row['first_sol_time'] = m.ObjVal, m.Runtime
                row['best_sol_time'] = m.Runtime
                row['num_incumbents'] = 1
        # End of root: from the callbacks if B&B went past the root; otherwise the solve ended at the root
        if tr.root_done:
            row['root_end'] = 'callback'
            row['root_end_time'] = tr.root_end_time
            row['root_end_bound'] = tr.root_end_bound
            row['root_end_lp'] = tr.root_end_lp
            if tr.root_inc:
                row['root_end_incumbent'], row['root_end_incumbent_time'] = tr.root_inc
        else:
            row['root_end'] = 'solve_end' if m.Status == gp.GRB.OPTIMAL else 'solve_end_' + row['status'].lower()
            row['root_end_time'] = m.Runtime
            row['root_end_bound'] = row.get('final_bound', '')
            row['root_end_lp'] = tr.root_end_lp
            if m.SolCount > 0:
                row['root_end_incumbent'] = m.ObjVal
                row['root_end_incumbent_time'] = row['best_sol_time']
        # Gurobi's .mst lists only integer and SOS variables: with none (empty or pure LP model) it would be a
        # bare header, so it is not kept
        if m.SolCount > 0 and m.IsMIP:
            os.makedirs(os.path.dirname(args.mst), exist_ok=True)
            tmp = os.path.join(os.path.dirname(args.mst), '.tmp_' + os.path.basename(args.mst))
            m.write(tmp)
            if mst_has_values(tmp):
                os.replace(tmp, args.mst)
                row['mst_file'] = args.mst
            else:
                os.remove(tmp)
    except Exception as e:  # noqa: BLE001 (any Gurobi or file error goes in the row)
        row['status'] = 'ERROR'
        row['error'] = f'{type(e).__name__}: {e}'.replace('\n', ' ')
    row['cpu_end'] = current_cpu()
    row['end_epoch'] = time.time()
    write_row(args.row, SOLVE_COLUMNS, row)
    print(f'solve {args.set}/{args.name} {args.version} s{args.seed_index}: {row["status"]} '
          f'{row.get("runtime", "")} {row.get("error", "")}')
    return 0 if row['status'] != 'ERROR' else 1


# ---------------------------------------------------------------- jobs

def common_flags(args):
    return ['--mipgap', str(args.mipgap), '--integrality_focus', str(args.integrality_focus),
            '--threads', str(args.threads), '--timelimit', str(args.timelimit)]


def supersede(out_dir, paths):
    """Move a job's old files to out_dir/superseded/<stamp>/, keeping their relative paths."""
    stamp = datetime.datetime.now().strftime('%Y%m%d-%H%M%S')
    for p in paths:
        if os.path.exists(p):
            dest = os.path.join(out_dir, 'superseded', stamp, os.path.relpath(p, out_dir))
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            shutil.move(p, dest)


def cmd_jobs(args):
    me = [sys.executable, os.path.abspath(__file__)]
    clock = os.path.join(SCRIPT_DIR, 'clock_log.sh')
    instances = find_instances(args.inst_dir, args.sets)
    if args.list:
        wanted = set()
        with open(args.list) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    # <set>/<name>; vpc's lists (e.g., original/<set>/<name>, presolved_gurobi/<set>/<name>_presolved)
                    # also work: the last two parts are taken and _presolved is dropped
                    parts = line.split(',')[0].strip().split('/')
                    if len(parts) < 2:
                        sys.exit(f'{args.list}: line {line!r} is not <set>/<name>')
                    s, n = parts[-2], instance_name(parts[-1]) or parts[-1]
                    if n.endswith('_presolved'):
                        n = n[:-len('_presolved')]
                    wanted.add((s, n))
        instances = {k: v for k, v in instances.items() if k in wanted}
        unmatched = sorted(wanted - set(instances))
        if unmatched:
            shown = ' '.join(f'{s}/{n}' for s, n in unmatched[:30]) + (' ...' if len(unmatched) > 30 else '')
            print(f'gurobi_presolve_solve.py jobs ({args.phase}): WARNING: {len(unmatched)} of {len(wanted)} '
                  f'lines of {args.list} match no instance in {args.inst_dir} (sets {",".join(args.sets)}): '
                  f'{shown}', file=sys.stderr)
    out = args.out_dir
    n_todo = n_skip = n_missing = 0
    lines = []
    for (s, name), path in sorted(instances.items()):
        if args.phase == 'presolve':
            row_path = os.path.join(out, 'rows', 'presolve', s, name + '.csv')
            old = None if args.force else read_row(row_path)
            if old is not None and old.get('status') != 'error':
                try:
                    old_tl = float(old.get('timelimit') or 'nan')
                except ValueError:
                    old_tl = float('nan')
                # a presolve that hit the time limit runs again with a larger one (old rows have no timelimit)
                if not (old.get('status') == 'time_limit' and not old_tl >= args.timelimit):
                    n_skip += 1
                    continue
            cmd = me + ['presolve', '--instance', path, '--set', s, '--name', name,
                        '--presolved_dir', args.presolved_dir, '--seed', '0',
                        '--row', row_path,
                        '--logfile', os.path.join(out, 'logs', 'presolve', s, name + '.log')] + common_flags(args)
            lines.append(shlex.join(cmd))
            n_todo += 1
            continue
        for version in VERSIONS:
            if version == 'original':
                model_file = path
            else:
                model_file = presolved_path(args.presolved_dir, s, name)
                prow = read_row(os.path.join(out, 'rows', 'presolve', s, name + '.csv'))
                if prow is None or prow.get('status') not in ('ok', 'empty') or not os.path.isfile(model_file):
                    n_missing += args.num_seeds
                    continue
            for k in range(1, args.num_seeds + 1):
                stub = job_stub(name, version, k)
                row_path = os.path.join(out, 'rows', 'solve', s, stub + '.csv')
                log = os.path.join(out, 'logs', 'solve', s, stub + '.log')
                mst = os.path.join(out, 'mst', s, stub + '.mst.gz')
                clk = os.path.join(out, 'clock', s, stub + '.csv')
                old = None if args.force else read_row(row_path)
                if old is not None:
                    try:
                        old_tl = float(old.get('timelimit') or 'nan')
                    except ValueError:
                        old_tl = float('nan')
                    if old.get('status') not in RERUN_STATUSES and not (old.get('status') == 'TIME_LIMIT' and old_tl < args.timelimit):
                        n_skip += 1
                        continue
                if not args.dry_run:
                    supersede(out, [row_path, log, mst, clk, clk[:-4] + '_summary.csv'])
                    os.makedirs(os.path.dirname(clk), exist_ok=True)
                seed = args.base_seed * k
                cmd = [clock, clk] + me + [
                    'solve', '--instance', model_file, '--set', s, '--name', name, '--version', version,
                    '--seed_index', str(k), '--seed', str(seed), '--row', row_path, '--logfile', log,
                    '--mst', mst] + common_flags(args)
                lines.append(shlex.join(cmd))
                n_todo += 1
    # Interleave so that long instances do not all land at the end: order by seed index, then instance
    if args.phase == 'solve':
        lines.sort(key=lambda c: (int(c.split('--seed_index ')[1].split()[0]), c))
    for line in lines:
        print(line)
    print(f'gurobi_presolve_solve.py jobs ({args.phase}): {len(instances)} instances, {n_todo} jobs to run, '
          f'{n_skip} done already' + (f', {n_missing} presolved solves skipped (no presolved model)'
                                       if n_missing else ''), file=sys.stderr)
    return 0


# ---------------------------------------------------------------- finalize

def mst_objective(model_file, mst_file, timelimit=600):
    """Objective of the solution in mst_file for the model in model_file, or None if it cannot be evaluated.

    Gurobi writes only the integer variables to a .mst file, so the integer variables are fixed to their
    values and the remaining LP is solved; 'infeasible' if that LP is infeasible."""
    import gurobipy as gp
    vals = {}
    with gzip.open(mst_file, 'rt') if mst_file.endswith('.gz') else open(mst_file) as f:
        for line in f:
            parts = line.split('#', 1)[0].split()
            if len(parts) >= 2:
                vals[parts[0]] = float(parts[1])
    with gp.Env(params={'OutputFlag': 0}) as env:
        m = gp.read(model_file, env)
        for v in m.getVars():
            if v.VType in (gp.GRB.SEMICONT, gp.GRB.SEMIINT):
                return None  # cannot be fixed from the .mst values alone
            if v.VType != gp.GRB.CONTINUOUS:
                if v.VarName not in vals:
                    return None
                x = round(vals[v.VarName])
                v.LB = v.UB = x
                v.VType = gp.GRB.CONTINUOUS
        m.Params.Threads = 1
        m.Params.TimeLimit = timelimit
        m.optimize()
        if m.Status == gp.GRB.OPTIMAL:
            return m.ObjVal, m.ModelSense
        if m.Status in (gp.GRB.INFEASIBLE, gp.GRB.INF_OR_UNBD):
            return 'infeasible', m.ModelSense
        return None


def collect(folder, columns):
    rows = []
    for root, _, files in os.walk(folder):
        for f in files:
            if f.endswith('.csv'):
                r = read_row(os.path.join(root, f))
                if r is not None:
                    rows.append(r)
    return rows


def write_table(path, columns, rows):
    tmp = path + '.tmp'
    with open(tmp, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, '') for c in columns})
    os.replace(tmp, path)


def mst_has_values(path):
    """True if the .mst(.gz) file has at least one variable line (not only comments)."""
    with gzip.open(path, 'rt') if path.endswith('.gz') else open(path) as f:
        return any(line.split('#', 1)[0].strip() for line in f)


def no_values(info, dest, sol_dir, sol_set, stamp, dry_run):
    """No solution values to save; a header-only file left at dest by an earlier version moves to the backup."""
    info['action'] = 'no_values'
    if os.path.isfile(dest) and not mst_has_values(dest):
        backup = unique_path(os.path.join(sol_dir, f'backup_{stamp}', sol_set, os.path.basename(dest)))
        info['backup'] = backup
        info['action'] = 'no_values_moved_empty_old' if not dry_run else 'would_no_values_moved_empty_old'
        if not dry_run:
            os.makedirs(os.path.dirname(backup), exist_ok=True)
            shutil.move(dest, backup)


def unique_path(path):
    """path, or path with .1, .2, ... added before .mst.gz if that name is taken (never overwrite a backup)."""
    if not os.path.exists(path):
        return path
    base, ext = (path[:-len('.mst.gz')], '.mst.gz') if path.endswith('.mst.gz') else os.path.splitext(path)
    k = 1
    while os.path.exists(f'{base}.{k}{ext}'):
        k += 1
    return f'{base}.{k}{ext}'


def cmd_finalize(args):
    out = args.out_dir
    pres = collect(os.path.join(out, 'rows', 'presolve'), PRESOLVE_COLUMNS)
    pres.sort(key=lambda r: (r['set'], r['instance']))
    write_table(os.path.join(out, 'presolve.csv'), PRESOLVE_COLUMNS, pres)

    rows = collect(os.path.join(out, 'rows', 'solve'), SOLVE_COLUMNS)
    rows.sort(key=lambda r: (r['set'], r['instance'], r['version'], int(r['seed_index'])))
    logs = {}  # host -> machine logs, oldest first
    clock_dir = os.path.join(out, 'clock')
    if os.path.isdir(clock_dir):
        for f in sorted(os.listdir(clock_dir)):
            if f.startswith('machine_') and f.endswith('.csv'):  # machine_<host>_<YYYYmmdd-HHMMSS>.csv, one per call
                logs.setdefault(f[len('machine_'):-len('.csv')].rsplit('_', 1)[0], []).append(os.path.join(clock_dir, f))
    for host, paths in logs.items():
        queries = {}
        for n, r in enumerate(rows):
            if r.get('host', '').split('.')[0] == host and r.get('start_epoch') and r.get('end_epoch') and r.get('cpu') != '':
                queries[n] = (r['cpu'], float(r['start_epoch']), float(r['end_epoch']))
        for n, st in machine_stats(paths, queries).items():
            rows[n].update(st)
    for r in rows:
        clk = os.path.join(out, 'clock', r['set'], job_stub(r['instance'], r['version'], r['seed_index']) + '_summary.csv')
        c = read_row(clk)
        if c:
            r.update(clock_samples=c.get('samples', ''), clock_min_mhz=c.get('min_mhz', ''),
                     clock_mean_mhz=c.get('mean_mhz', ''), clock_max_mhz=c.get('max_mhz', ''),
                     clock_file=clk[:-len('_summary.csv')] + '.csv')
            r.update(clock_stats(r['clock_file'], args.slow_mhz))
    write_table(os.path.join(out, 'gurobi.csv'), SOLVE_COLUMNS + CLOCK_COLUMNS, rows)
    tl = [r for r in rows if r['status'] != 'OPTIMAL']
    write_table(os.path.join(out, 'not_optimal.csv'),
                ['set', 'instance', 'version', 'seed_index', 'status', 'timelimit', 'runtime', 'error'], tl)

    # Best solution of each model over its seeds -> sol_dir
    stamp = datetime.date.today().isoformat()
    groups = {}
    for r in rows:
        if r.get('best_sol') not in (None, '') and r['status'] != 'ERROR':  # an ERROR row may have no .mst
            groups.setdefault((r['set'], r['instance'], r['version']), []).append(r)
    sol_rows = []
    for (s, name, version), rs in sorted(groups.items()):
        maximize = rs[0]['sense'] == 'max'
        rs.sort(key=lambda r: ((-1 if maximize else 1) * float(r['best_sol']), int(r['seed_index'])))
        best = rs[0]
        dest = solution_path(args.sol_dir, s, name, version)
        info = {'set': s, 'instance': name, 'version': version, 'seed_index': best['seed_index'],
                'objective': best['best_sol'], 'any_optimal': any(r['status'] == 'OPTIMAL' for r in rs),
                'dest': dest, 'action': '', 'old_objective': '', 'backup': ''}
        if not best.get('mst_file'):  # no integer variables (e.g., empty presolved model): no .mst written
            no_values(info, dest, args.sol_dir, s, stamp, args.dry_run)
            sol_rows.append(info)
            continue
        if not os.path.isfile(best['mst_file']):
            info['action'] = 'missing_mst'
            sol_rows.append(info)
            continue
        if not mst_has_values(best['mst_file']):  # e.g., from an empty presolved model: nothing to keep
            no_values(info, dest, args.sol_dir, s, stamp, args.dry_run)
            sol_rows.append(info)
            continue
        if os.path.exists(dest):
            if md5(dest) == md5(best['mst_file']):
                info['action'] = 'unchanged'
                sol_rows.append(info)
                continue
            # An old solution of the original model stays if no seed proved optimality and the old one is no worse
            if version == 'original' and not info['any_optimal'] and not args.dry_run:
                try:
                    old = mst_objective(best['instance_file'], dest)
                except Exception as e:  # noqa: BLE001
                    old = None
                    info['old_objective'] = f'unreadable: {e}'.replace('\n', ' ')
                if old is not None:
                    old_val, sense = old
                    info['old_objective'] = old_val
                    new_val = float(best['best_sol'])
                    tol = 1e-9 * max(1.0, abs(new_val))
                    if old_val != 'infeasible' and ((old_val <= new_val + tol) if sense > 0 else (old_val >= new_val - tol)):
                        info['action'] = 'kept_old'
                        sol_rows.append(info)
                        continue
            backup = unique_path(os.path.join(args.sol_dir, f'backup_{stamp}', s, os.path.basename(dest)))
            info['backup'] = backup
            if not args.dry_run:
                os.makedirs(os.path.dirname(backup), exist_ok=True)
                shutil.move(dest, backup)  # backup is a name not yet taken (unique_path)
            info['action'] = 'replaced'
        else:
            info['action'] = 'new'
        if args.dry_run:
            info['action'] = 'would_' + info['action']
        else:
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            shutil.copyfile(best['mst_file'], dest + '.tmp')
            os.replace(dest + '.tmp', dest)
        sol_rows.append(info)
    write_table(os.path.join(out, 'solutions.csv'),
                ['set', 'instance', 'version', 'seed_index', 'objective', 'any_optimal', 'action',
                 'old_objective', 'dest', 'backup'], sol_rows)
    counts = {}
    for r in sol_rows:
        counts[r['action']] = counts.get(r['action'], 0) + 1
    print(f'finalize: {len(pres)} presolve rows, {len(rows)} solve rows ({len(tl)} not optimal), '
          f'solutions: {counts}')
    return 0


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)

    def add_solver(p):
        p.add_argument('--mipgap', type=float, default=0.0)
        p.add_argument('--integrality_focus', type=int, default=1)
        p.add_argument('--threads', type=int, default=1)
        p.add_argument('--timelimit', type=float, default=3600.0)

    p = sub.add_parser('jobs')
    p.add_argument('--phase', choices=['presolve', 'solve'], required=True)
    p.add_argument('--inst_dir', required=True)
    p.add_argument('--presolved_dir', required=True)
    p.add_argument('--out_dir', required=True)
    p.add_argument('--sets', type=lambda x: x.split(','), default=DEFAULT_SETS)
    p.add_argument('--list', help='only these instances: lines <set>/<name> (or vpc lists such as data/experiments/original.test)')
    p.add_argument('--num_seeds', type=int, default=7)
    p.add_argument('--base_seed', type=int, default=628)
    p.add_argument('--force', action='store_true')
    p.add_argument('--dry_run', action='store_true', help='move no old files')
    add_solver(p)

    p = sub.add_parser('presolve')
    for a in ('--instance', '--set', '--name', '--presolved_dir', '--row', '--logfile'):
        p.add_argument(a, required=True)
    p.add_argument('--seed', type=int, default=0)
    add_solver(p)

    p = sub.add_parser('solve')
    for a in ('--instance', '--set', '--name', '--row', '--logfile', '--mst'):
        p.add_argument(a, required=True)
    p.add_argument('--version', choices=VERSIONS, required=True)
    p.add_argument('--seed_index', type=int, required=True)
    p.add_argument('--seed', type=int, required=True)
    add_solver(p)

    p = sub.add_parser('finalize')
    p.add_argument('--out_dir', required=True)
    p.add_argument('--sol_dir', required=True)
    p.add_argument('--dry_run', action='store_true', help='report what would be copied, copy nothing')
    p.add_argument('--slow_mhz', type=float, default=5000.0,
                   help='clock_frac_slow = fraction of a solve\'s time below this clock (default %(default)s MHz)')

    args = ap.parse_args()
    return {'jobs': cmd_jobs, 'presolve': cmd_presolve, 'solve': cmd_solve, 'finalize': cmd_finalize}[args.cmd](args)


if __name__ == '__main__':
    sys.exit(main())
