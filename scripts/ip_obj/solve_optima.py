#!/usr/bin/env python3
"""Solve the instances in scripts/ip_obj/rounded_instances.csv to gap 0 with Gurobi and append one
row per instance to an output CSV (issue #112). See scripts/ip_obj/README.md.

Usage:
  python3 scripts/ip_obj/solve_optima.py [--list LIST] [--instance-dir DIR ...] [--out FILE]
      [--time-limit 300] [--threads 1] [--jobs N --cpus 0,2,4,...] [--start K] [--max-lines M]
      [--mem-limit-gb G] [--backend auto|gurobipy|gurobi_cl] [--param Name=Value ...]
      [--retry STATUS,...] [--sol-dir ~/solutions | --no-mip-start] [--require-all] [--dry-run]

Files: every list path is looked up before the workers start, in each --instance-dir in order
(default ~/instances), in the expected layout <dir>/original/<set>/<name>.mps* and then in simpler
layouts, such as the flat <dir>/<name>.mps.gz of the MIPLIB 2017 collection archive (see
instance_paths.py). The count found / missing (by set folder) is
printed, the missing ones are written to <out>.missing.txt and skipped (no row is written, so a
later run with another --instance-dir picks them up), and --require-all exits instead. A file is
only ever taken under its own name and in a folder of its own variant, so a presolved model never
stands in for its original; the file used, its root and its variant are recorded (file,
instance_dir, file_variant, found_as).

MIP starts: for an original model, <sol-dir>/<set>/<name>_gurobi.mst.gz (<set> from the list path,
or from the folder the model was found in) and then
<sol-dir>/<name>_gurobi.mst.gz (or .mst) is loaded after the model is read and before optimize()
(gurobipy: model.read(); gurobi_cl: InputFile=). A presolved model gets no start, and a
<name>_presolved_gurobi.mst.gz file is never used. The file is recorded in "mip_start", and what
Gurobi's log says about it in "mip_start_result": "accepted obj=X" (it, or a solution completed
from it, became an incumbent; X has the log's 6 digits), "rejected" (no incumbent from it, e.g. an
infeasible start), "not read: ..." or "unknown". A start only gives Gurobi an incumbent: the
tolerances and the proof of optimality (gap 0) are the same, and merge_optima.py checks the
violations of the final solution as before. --no-mip-start loads none.

Parameters of every solve: MIPGap=0, MIPGapAbs=0, TimeLimit, Threads, and by default
IntegralityFocus=1 and IntFeasTol=1e-9 (so that the objective is not shifted by integer variables
that are fractional within the tolerance), plus SoftMemLimit with --mem-limit-gb. --param
Name=Value overrides any of them. The parameters used are recorded in the "params" column.
FeasibilityTol is left at Gurobi's default (1e-6): with FeasibilityTol=1e-9, Gurobi 14.0.0 reported
wrong optima at gap 0 with no warning (issue #131; ger50-17-ptp-pop-3t "optimal" at 7303.94, or
5531.29 with IntFeasTol=1e-9 too, while MIPLIB's 5219.444 is exactly feasible). The violations of
the final solution are still recorded, and merge_optima.py requires them to be at most 1e-9.

Output columns: instance, path, objective (%.17g), best_bound (%.17g), status (Gurobi status name),
mip_gap, runtime, node_count, gurobi_version, timestamp, threads, time_limit, cpus, hostname, backend,
file, note, then (added after the first version; merge_optima.py flags rows without them)
max_vio, constr_vio, bound_vio, int_vio (the solution's largest violations), obj_bound_c,
model_sense (1 min, -1 max; for gurobi_cl read from the MPS file's OBJSENSE), is_mip, params, instance_dir, file_variant, found_as, mip_start,
mip_start_result.

Resume: an instance already in the output CSV is skipped (unless its status is listed in --retry).
Each row is appended and flushed (and fsync'ed) as soon as its solve ends, under a lock, so a kill
loses at most the solves that are running. A solve that ends INTERRUPTED is not written, so it runs
again on the next call. An output CSV written with other columns (an older version of this script)
is upgraded in place to the current columns (a copy is kept as <out>.v1.bak), and its instances
are solved again, since its rows lack the violations and tolerances that merge_optima.py needs.
Rows with status MISSING_FILE (written by the first version) are always tried again.

Stopping: Ctrl-C, or SIGTERM / SIGHUP to this (parent) process, interrupts the running solves,
stops the workers, and exits; `kill -- -<PGID>` stops the whole process group at once. (SIGHUP is
left alone when it is ignored, e.g. under nohup.)

Parallel: --jobs N runs N worker processes; with --cpus, worker k is pinned (os.sched_setaffinity)
to its own --threads CPUs from the list (worker 1 gets the first --threads CPUs, and so on), and the
Gurobi solve (gurobipy in the worker, or the gurobi_cl child process) inherits that affinity.

Backend: gurobipy if it imports (default "auto"), otherwise the gurobi_cl command line tool, which
writes a JSON result file (ResultFile=<tmp>.json) that is parsed for the status, objective, bound,
gap, runtime, node count and violations; if no JSON file is written, the log is parsed instead (the
log shows only about 13 significant digits, which the note column says).

Before starting the workers, the script checks the license by solving a model with 2001 variables:
it stops with a message if no license is found, or if the license is size-limited (the pip
gurobipy's own license, which cannot solve models over 2000 variables or constraints). Use
--allow-size-limited to go on anyway.
"""
import argparse
import csv
import datetime
import glob
import json
import math
import multiprocessing as mp
import os
import re
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from instance_paths import file_variant, find_instance, set_folder  # noqa: E402
from solu import mps_sense  # noqa: E402

BASE_COLS = ['instance', 'path', 'objective', 'best_bound', 'status', 'mip_gap', 'runtime',
             'node_count', 'gurobi_version', 'timestamp', 'threads', 'time_limit', 'cpus',
             'hostname', 'backend', 'file', 'note']
NEW_COLS = ['max_vio', 'constr_vio', 'bound_vio', 'int_vio', 'obj_bound_c', 'model_sense', 'is_mip',
            'params', 'instance_dir', 'file_variant', 'found_as', 'mip_start', 'mip_start_result']
OUT_COLS = BASE_COLS + NEW_COLS

# Gurobi optimization status codes (same in every version since 9; 17 MEM_LIMIT since 12)
STATUS_NAMES = {1: 'LOADED', 2: 'OPTIMAL', 3: 'INFEASIBLE', 4: 'INF_OR_UNBD', 5: 'UNBOUNDED',
                6: 'CUTOFF', 7: 'ITERATION_LIMIT', 8: 'NODE_LIMIT', 9: 'TIME_LIMIT',
                10: 'SOLUTION_LIMIT', 11: 'INTERRUPTED', 12: 'NUMERIC', 13: 'SUBOPTIMAL',
                14: 'INPROGRESS', 15: 'USER_OBJ_LIMIT', 16: 'WORK_LIMIT', 17: 'MEM_LIMIT'}

# statuses that are not written, so that the instance is solved again on the next call
NOT_WRITTEN = {'INTERRUPTED'}

# default tolerances (overridable with --param)
# FeasibilityTol stays at Gurobi's default: 1e-9 gave wrong optima at gap 0 on Gurobi 14.0.0 (issue #131)
DEFAULT_PARAMS = [('IntegralityFocus', 1), ('IntFeasTol', 1e-9)]

SIZE_LIMIT_ERRNO = 10010  # GRB_ERROR_SIZE_LIMIT_EXCEEDED


def fmt(x):
    if x is None:
        return ''
    if isinstance(x, float):
        if math.isnan(x):
            return ''
        return '%.17g' % x
    return str(x)


def fmt_field(key, x):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return ''
    if key in ('runtime',) and isinstance(x, (int, float)):
        return '%.3f' % x
    if key == 'mip_gap' and isinstance(x, (int, float)):
        return '%.6g' % x
    if key in ('node_count', 'model_sense', 'is_mip') and isinstance(x, (int, float)):
        return '%d' % x
    if key in ('max_vio', 'constr_vio', 'bound_vio', 'int_vio') and isinstance(x, (int, float)):
        return '%.6g' % x
    if key == 'time_limit' and isinstance(x, float):
        return '%g' % x
    return fmt(x)


def parse_param(s):
    if '=' not in s:
        raise argparse.ArgumentTypeError('expected Name=Value, got %r' % s)
    k, v = s.split('=', 1)
    v = v.strip()
    for conv in (int, float):
        try:
            return k.strip(), conv(v)
        except ValueError:
            pass
    return k.strip(), v


def solve_params(args):
    """Ordered list of (name, value) for every solve; later entries override earlier ones."""
    params = [('MIPGap', 0.0), ('MIPGapAbs', 0.0), ('TimeLimit', float(args.time_limit)),
              ('Threads', args.threads)] + list(DEFAULT_PARAMS)
    if args.mem_limit_gb:
        params.append(('SoftMemLimit', float(args.mem_limit_gb)))
    params += list(args.param)
    out = {}
    for k, v in params:
        # Gurobi parameter names are case-insensitive: one entry per name, the last one wins
        for old in [o for o in out if o.lower() == k.lower()]:
            del out[old]
        out[k] = v
    return list(out.items())


def params_text(params):
    return ';'.join('%s=%s' % (k, ('%g' % v) if isinstance(v, float) else v) for k, v in params)


# ---------------------------------------------------------------------------------------------
# Backends. Each returns a dict with the OUT_COLS fields it knows.

def _attr(model, name):
    try:
        x = getattr(model, name)
    except Exception:  # noqa: BLE001 -- attribute not available for this model or status
        return None
    return x


def solve_gurobipy(f, args, mst=None):
    import gurobipy as gp
    tmp = None
    log = log_path(args, f) if args.log_dir else None
    if mst and not log:
        # a log is needed to see what Gurobi made of the MIP start
        tmp = tempfile.mkdtemp(prefix='solve_optima_')
        log = os.path.join(tmp, 'gurobi.log')
    log_off = os.path.getsize(log) if log and os.path.exists(log) else 0  # Gurobi appends
    env = gp.Env(empty=True)
    env.setParam('OutputFlag', 1 if log else 0)
    env.setParam('LogToConsole', 0)
    env.start()
    try:
        model = gp.read(f, env)
        try:
            for k, v in args.solve_params:
                model.setParam(k, v)
            if log:
                model.setParam('LogFile', log)
            start_note = ''
            if mst:
                try:
                    model.read(mst)
                except gp.GurobiError as e:
                    start_note = 'not read: %s' % e
            model.optimize()
            code = model.Status
            status = STATUS_NAMES.get(code, str(code))
            is_mip = _attr(model, 'IsMIP')
            res = {'status': status, 'runtime': _attr(model, 'Runtime'), 'is_mip': is_mip,
                   'model_sense': _attr(model, 'ModelSense')}
            if mst:
                res['mip_start_result'] = start_note or mip_start_result(read_log(log, log_off))
            if (_attr(model, 'SolCount') or 0) > 0:
                res['objective'] = _attr(model, 'ObjVal')
                res['constr_vio'] = _attr(model, 'ConstrVio')
                res['bound_vio'] = _attr(model, 'BoundVio')
                res['int_vio'] = _attr(model, 'IntVio') if is_mip else 0.0
                mv = _attr(model, 'MaxVio')
                if mv is None:
                    vals = [res[k] for k in ('constr_vio', 'bound_vio', 'int_vio') if res.get(k) is not None]
                    mv = max(vals) if vals else None
                res['max_vio'] = mv
            if is_mip:
                res['best_bound'] = _attr(model, 'ObjBound')
                res['obj_bound_c'] = _attr(model, 'ObjBoundC')
                res['mip_gap'] = _attr(model, 'MIPGap')
                res['node_count'] = _attr(model, 'NodeCount')
            else:
                res['note'] = 'model has no integer variables'
                if status == 'OPTIMAL' and res.get('objective') is not None:
                    res['best_bound'] = res['objective']  # an LP solved to optimality
                    res['mip_gap'] = 0.0
            return res
        finally:
            model.dispose()
    finally:
        env.dispose()
        if tmp:
            shutil.rmtree(tmp, ignore_errors=True)


def read_log(path, offset=0):
    try:
        with open(path, errors='replace') as fh:
            fh.seek(offset)
            return fh.read()
    except OSError:
        return ''


LOG_START_LOADED = re.compile(r'Loaded user MIP start with objective\s+(\S+)')
LOG_START_PRODUCED = re.compile(r'User MIP start produced solution with objective\s+(\S+)')
LOG_START_REJECTED = re.compile(r'User MIP start did not produce a new incumbent')


def mip_start_result(text):
    """What Gurobi's log says about the user MIP start: 'accepted obj=X' (the start, or a solution
    Gurobi completed from a partial start, became an incumbent; X as the log prints it, about 6
    digits), 'rejected' (it did not give an incumbent, e.g. infeasible), or 'unknown'."""
    m = LOG_START_LOADED.search(text)
    if m:
        return 'accepted obj=%s' % m.group(1)
    found = LOG_START_PRODUCED.findall(text)
    if found:
        return 'accepted obj=%s' % found[-1]
    if LOG_START_REJECTED.search(text):
        return 'rejected'
    return 'unknown'


def gurobipy_version():
    import gurobipy as gp
    return '.'.join(str(x) for x in gp.gurobi.version())


def gurobi_cl_version(exe):
    try:
        out = subprocess.run([exe, '--version'], capture_output=True, text=True, timeout=60).stdout
    except (OSError, subprocess.SubprocessError):
        return ''
    m = re.search(r'version\s+(\d+\.\d+\.\d+)', out)
    return m.group(1) if m else out.strip().splitlines()[0] if out.strip() else ''


# first match per line wins, so the longer phrases come first
LOG_STATUS = [
    (re.compile(r'^Optimal solution found'), 'OPTIMAL'),
    (re.compile(r'^Time limit reached'), 'TIME_LIMIT'),
    (re.compile(r'^Model is infeasible or unbounded'), 'INF_OR_UNBD'),
    (re.compile(r'^Infeasible or unbounded model'), 'INF_OR_UNBD'),
    (re.compile(r'^Model is infeasible'), 'INFEASIBLE'),
    (re.compile(r'^Infeasible model'), 'INFEASIBLE'),
    (re.compile(r'^Model is unbounded'), 'UNBOUNDED'),
    (re.compile(r'^Unbounded model'), 'UNBOUNDED'),
    (re.compile(r'^Solve interrupted'), 'INTERRUPTED'),
    (re.compile(r'^Memory limit reached'), 'MEM_LIMIT'),
    (re.compile(r'^Solution limit reached'), 'SOLUTION_LIMIT'),
    (re.compile(r'^Node limit reached'), 'NODE_LIMIT'),
    (re.compile(r'^Work limit reached'), 'WORK_LIMIT'),
    (re.compile(r'^Numerical trouble'), 'NUMERIC'),
]
LOG_BEST = re.compile(r'Best objective\s+([-+0-9.eE]+|-),\s+best bound\s+([-+0-9.eE]+|-),\s+gap\s+([-+0-9.eE]+|-)%?')
LOG_TIME = re.compile(r'Explored\s+(\d+)\s+nodes.*?in\s+([0-9.]+)\s+seconds')


def parse_gurobi_cl_log(text):
    res = {}
    for line in text.splitlines():
        for rx, st in LOG_STATUS:
            if rx.search(line):
                res['status'] = st
                break
        m = LOG_BEST.search(line)
        if m:
            for key, val in (('objective', m.group(1)), ('best_bound', m.group(2))):
                try:
                    res[key] = float(val)
                except ValueError:
                    pass
            try:
                res['mip_gap'] = float(m.group(3)) / 100.0
            except ValueError:
                pass
        m = LOG_TIME.search(line)
        if m:
            res['node_count'] = float(m.group(1))
            res['runtime'] = float(m.group(2))
    return res


def parse_gurobi_json(path):
    with open(path) as f:
        js = json.load(f)
    info = js.get('SolutionInfo', {})
    res = {}
    if 'Status' in info:
        res['status'] = STATUS_NAMES.get(int(info['Status']), str(info['Status']))
    for key, jkey in (('objective', 'ObjVal'), ('best_bound', 'ObjBound'), ('mip_gap', 'MIPGap'),
                      ('runtime', 'Runtime'), ('node_count', 'NodeCount'), ('max_vio', 'MaxVio'),
                      ('constr_vio', 'ConstrVio'), ('bound_vio', 'BoundVio'), ('int_vio', 'IntVio'),
                      ('obj_bound_c', 'ObjBoundC')):
        if jkey in info:
            try:
                res[key] = float(info[jkey])
            except (TypeError, ValueError):
                pass
    if res.get('max_vio') is None:
        vals = [res[k] for k in ('constr_vio', 'bound_vio', 'int_vio') if res.get(k) is not None]
        if vals:
            res['max_vio'] = max(vals)
    if int(info.get('SolCount', 1) or 0) == 0:
        for k in ('objective', 'max_vio', 'constr_vio', 'bound_vio', 'int_vio'):
            res.pop(k, None)
    return res


def run_child(cmd, **kw):
    """subprocess.run that kills the child if this process is interrupted or stopped."""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **kw)
    try:
        out, err = p.communicate()
    except BaseException:
        p.kill()
        p.wait()
        raise
    return p.returncode, out, err


def solve_gurobi_cl(f, args, mst=None):
    tmp = tempfile.mkdtemp(prefix='solve_optima_')
    try:
        js = os.path.join(tmp, 'result.json')
        log = log_path(args, f) if args.log_dir else os.path.join(tmp, 'gurobi.log')
        log_off = os.path.getsize(log) if os.path.exists(log) else 0  # Gurobi appends
        cmd = [args.gurobi_cl] + ['%s=%s' % (k, v) for k, v in args.solve_params]
        if mst:
            cmd.append('InputFile=' + mst)
        cmd += ['ResultFile=' + js, 'LogFile=' + log, 'LogToConsole=0', f]
        rc, out, err = run_child(cmd)
        text = read_log(log, log_off) if os.path.exists(log) else ''
        text = text or (out or '')
        res = {}
        if os.path.exists(js):
            try:
                res = parse_gurobi_json(js)
            except (ValueError, OSError) as e:
                res = {'note': 'could not parse JSON result: %s' % e}
        if 'status' not in res:
            res.update(parse_gurobi_cl_log(text))
            res['note'] = (res.get('note', '') + ' no JSON result; values from the log (about 13 digits)').strip()
        if 'status' not in res:
            res['status'] = 'ERROR'
            tail = ' | '.join((err or text).strip().splitlines()[-3:])
            res['note'] = 'gurobi_cl exit code %d: %s' % (rc, tail)
        if mst:
            res['mip_start_result'] = mip_start_result(text)
        return res
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def log_path(args, f):
    base = os.path.basename(f)
    for ext in ('.mps.gz', '.mps.bz2', '.mps'):
        if base.endswith(ext):
            base = base[:-len(ext)]
    return os.path.join(args.log_dir, base + '.log')


def find_mip_start(sol_dir, name, rel, f=None):
    """MIP start file for an original model: <sol_dir>/<set>/<name>_gurobi.mst.gz (set from the list
    path, then from the folder the model file was found in, if that is original/<set>/), then
    <sol_dir>/<name>_gurobi.mst.gz (each also as plain .mst). A presolved model gets none: its
    variables differ from the original's, and <name>_presolved_gurobi.mst.gz is never taken."""
    if not sol_dir or name.endswith('_presolved'):
        return None
    parts = rel.strip('/').split('/')
    sets = [parts[1]] if len(parts) >= 3 else []
    if f:
        d = os.path.dirname(os.path.abspath(f))
        if os.path.basename(os.path.dirname(d)) == 'original' and os.path.basename(d) not in sets:
            sets.append(os.path.basename(d))
    dirs = [os.path.join(sol_dir, x) for x in sets] + [sol_dir]
    for d in dirs:
        for ext in ('.mst.gz', '.mst'):
            p = os.path.join(d, name + '_gurobi' + ext)
            if os.path.isfile(p):
                return p
    return None


# ---------------------------------------------------------------------------------------------
# License check

SIZE_MSG = ('*** ERROR: the Gurobi license is size-limited (%s). This is the license that comes with '
            'the pip gurobipy package when it does not find your license file. Point it at your '
            'license with  export GRB_LICENSE_FILE=/path/to/gurobi.lic  (see scripts/ip_obj/README.md), '
            'or pass --allow-size-limited to go on anyway.')


def check_license_gurobipy(args):
    import gurobipy as gp
    try:
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 0)
        env.start()
    except gp.GurobiError as e:
        sys.exit('*** ERROR: Gurobi could not start (license?): %s' % e)
    try:
        m = gp.Model(env=env)
        m.addVars(2001)
        m.optimize()
        m.dispose()
    except gp.GurobiError as e:
        if getattr(e, 'errno', None) == SIZE_LIMIT_ERRNO and not args.allow_size_limited:
            sys.exit(SIZE_MSG % e)
        if getattr(e, 'errno', None) != SIZE_LIMIT_ERRNO:
            sys.exit('*** ERROR: Gurobi could not solve a test model (license?): %s' % e)
        print('Warning: size-limited license; models over 2000 variables or constraints will fail.', flush=True)
    finally:
        env.dispose()


def check_license_gurobi_cl(args):
    tmp = tempfile.mkdtemp(prefix='solve_optima_check_')
    try:
        lp = os.path.join(tmp, 'check.lp')
        with open(lp, 'w') as fh:
            fh.write('Minimize\n obj: ' + ' + '.join('x%d' % i for i in range(2001)) + '\nEnd\n')
        log = os.path.join(tmp, 'check.log')
        try:
            rc, out, err = run_child([args.gurobi_cl, 'LogFile=' + log, 'LogToConsole=0', lp])
        except OSError as e:
            sys.exit('*** ERROR: could not run %s: %s' % (args.gurobi_cl, e))
        text = (out or '') + (err or '')
        if os.path.exists(log):
            with open(log, errors='replace') as fh:
                text += fh.read()
        if 'size-limited' in text:
            if not args.allow_size_limited:
                sys.exit(SIZE_MSG % 'gurobi_cl: Model too large for size-limited license')
            print('Warning: size-limited license.', flush=True)
        elif rc != 0 or 'Optimal' not in text:
            tail = ' | '.join(text.strip().splitlines()[-3:])
            sys.exit('*** ERROR: gurobi_cl could not solve a test model (license?): exit code %d: %s' % (rc, tail))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------------------------------------

def append_row(out, lock, row):
    with lock:
        new = not os.path.exists(out) or os.path.getsize(out) == 0
        with open(out, 'a', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=OUT_COLS, lineterminator='\n')
            if new:
                w.writeheader()
            w.writerow({k: fmt_field(k, row.get(k)) for k in OUT_COLS})
            fh.flush()
            os.fsync(fh.fileno())


def run_one(item, args, version, cpus):
    name, rel, f, root, kind, note, mst = item
    row = {'instance': name, 'path': rel, 'gurobi_version': version, 'threads': args.threads,
           'time_limit': args.time_limit, 'cpus': ' '.join(str(c) for c in cpus) if cpus else '',
           'hostname': socket.gethostname(), 'backend': args.backend,
           'params': params_text(args.solve_params), 'file': os.path.relpath(f, root),
           'instance_dir': root, 'file_variant': file_variant(f), 'found_as': kind,
           'mip_start': mst or '', 'note': note}
    t0 = time.time()
    try:
        res = solve_gurobipy(f, args, mst) if args.backend == 'gurobipy' else solve_gurobi_cl(f, args, mst)
    except KeyboardInterrupt:
        raise
    except Exception as e:  # noqa: BLE001 -- record any solver error and go on
        res = {'status': 'ERROR', 'note': '%s: %s' % (type(e).__name__, e), 'runtime': time.time() - t0}
    res_note = res.pop('note', '')
    if res.get('model_sense') is None:
        # gurobi_cl's JSON result has no model sense: read OBJSENSE from the MPS file
        res['model_sense'] = mps_sense(f)
    row.update(res)
    row['note'] = '; '.join(x for x in (note, res_note) if x)
    row['timestamp'] = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
    return row


def worker(wid, queue, lock, args, version, cpus, stop_ev, ready):
    # SIGTERM/SIGHUP sent to the whole group (kill -- -PGID) end the worker at once (default action).
    # The parent stops a run by setting stop_ev, which the worker checks before each instance, and by
    # sending SIGINT to the workers marked ready, which Gurobi turns into an INTERRUPTED solve. A
    # worker that is still starting gets no SIGINT (Python's start-up could swallow it) and sees stop_ev.
    try:
        ready[wid - 1] = 1
        if cpus:
            os.sched_setaffinity(0, set(cpus))
        while True:
            if stop_ev.is_set():
                return
            item = queue.get()
            if item is None or stop_ev.is_set():
                return
            row = run_one(item, args, version, cpus)
            if row['status'] in NOT_WRITTEN:
                print('[worker %d] %s: %s, not written; stopping' % (wid, item[0], row['status']), flush=True)
                return
            append_row(args.out, lock, row)
            report(wid, cpus, item, row)
    except KeyboardInterrupt:
        return


def report(wid, cpus, item, row):
    try:
        print('[worker %d%s] %s: %s obj=%s bound=%s vio=%s %.1fs' % (
            wid, ' cpu ' + ','.join(map(str, cpus)) if cpus else '', item[0], row['status'],
            fmt(row.get('objective')), fmt(row.get('best_bound')), fmt_field('max_vio', row.get('max_vio')),
            float(row.get('runtime') or 0)), flush=True)
    except OSError:  # e.g., stdout piped into a program that exited; the row is already written
        pass


def upgrade_output(out, fieldnames):
    """Rewrite an output CSV of an older version with the current header (old rows keep blank new
    columns); keeps a copy of the old file as <out>.v1.bak."""
    bak = out + '.v1.bak'
    shutil.copy2(out, bak)
    with open(out, newline='') as fh:
        rows = list(csv.DictReader(fh))
    tmp = out + '.tmp'
    with open(tmp, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=OUT_COLS, lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, '') or '' for k in OUT_COLS})
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, out)
    print('Upgraded %s to the current columns (old file kept as %s). Its %d old rows lack violations '
          'and tolerances, so those instances are solved again.' % (out, bak, len(rows)), flush=True)


def read_done(out, retry, dry_run=False):
    """Instances whose last row in the output CSV counts as done: written by this version (params
    recorded), and with a status that is neither MISSING_FILE (from the first version) nor in retry."""
    last = {}
    if os.path.exists(out) and os.path.getsize(out) > 0:
        with open(out, newline='') as fh:
            fields = csv.DictReader(fh).fieldnames or []
        if fields != OUT_COLS:
            if fields == OUT_COLS[:len(fields)] and fields[:len(BASE_COLS)] == BASE_COLS:
                if dry_run:
                    print('(dry run) %s has the older columns; a real run upgrades it and solves its '
                          'instances again.' % out, flush=True)
                else:
                    upgrade_output(out, fields)
            else:
                sys.exit('*** ERROR: %s does not have the columns this script writes; give another --out.' % out)
        with open(out, newline='') as fh:
            for r in csv.DictReader(fh):
                if r.get('instance'):
                    last[r['instance']] = r
    return {k for k, r in last.items()
            if r.get('params') and r.get('status') not in retry and r.get('status') != 'MISSING_FILE'}


class StopRun(Exception):
    def __init__(self, signum):
        super().__init__(signum)
        self.signum = signum


# SIGTERM/SIGHUP: installed before the workers start. While they are being started the handler only
# records the signal (the start loop checks it, so no worker is left half-started); once all are
# started it raises StopRun.
_STOP = {'signum': None, 'raise': False}


def _on_stop_signal(signum, frame):
    _STOP['signum'] = signum
    if _STOP['raise']:
        raise StopRun(signum)


def stop_workers(procs, send_sigint, stop_ev, ready, grace=30.0):
    """Tell the workers to stop (stop_ev), interrupt the running solves (SIGINT to the workers that are
    ready), wait up to grace seconds, then terminate/kill."""
    stop_ev.set()
    if send_sigint:
        for k, p in enumerate(procs):
            if ready[k] and p.is_alive():
                try:
                    os.kill(p.pid, signal.SIGINT)
                except ProcessLookupError:
                    pass
    deadline = time.time() + grace
    for p in procs:
        p.join(timeout=max(0.0, deadline - time.time()))
    for p in procs:
        if p.is_alive():
            p.terminate()
    for p in procs:
        p.join(timeout=5)
        if p.is_alive():
            p.kill()
            p.join()


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description='Solve instances to gap 0 with Gurobi (issue #112).')
    ap.add_argument('--list', default=os.path.join(here, 'rounded_instances.csv'),
                    help='list file with columns instance,path (default: %(default)s)')
    ap.add_argument('--instance-dir', action='append', default=[],
                    help='root of an instance tree, <dir>/<path>.mps[.gz|.bz2]; repeat to search several '
                         'roots in order (default: ~/instances)')
    ap.add_argument('--out', default='ip_obj_solves.csv', help='output CSV, appended to (default: %(default)s)')
    ap.add_argument('--time-limit', type=float, default=300.0, help='seconds per instance (default: %(default)s)')
    ap.add_argument('--threads', type=int, default=1, help='Gurobi threads per solve (default: %(default)s)')
    ap.add_argument('--jobs', type=int, default=1, help='solves at a time (default: %(default)s)')
    ap.add_argument('--cpus', default='', help='comma-separated CPUs to pin to, e.g. 0,2,4,6,8,10,12,14; '
                    'worker k gets CPUs [(k-1)*threads, k*threads) of this list; empty: no pinning')
    ap.add_argument('--mem-limit-gb', type=float, default=0.0,
                    help='Gurobi SoftMemLimit per solve, in GB (default: none); a solve that reaches it '
                         'ends with status MEM_LIMIT')
    ap.add_argument('--start', type=int, default=1, help='first list line to consider, 1-based (default: 1)')
    ap.add_argument('--max-lines', type=int, default=0, help='consider at most this many list lines from --start (0: all)')
    ap.add_argument('--only', default='', help='comma-separated instance names to consider (default: all)')
    ap.add_argument('--retry', default='', help='comma-separated statuses to solve again, e.g. TIME_LIMIT,ERROR,MISSING_FILE')
    ap.add_argument('--backend', choices=['auto', 'gurobipy', 'gurobi_cl'], default='auto')
    ap.add_argument('--gurobi-cl', default='gurobi_cl', help='gurobi_cl executable (default: on PATH, or $GUROBI_HOME/bin)')
    ap.add_argument('--param', type=parse_param, action='append', default=[],
                    help='Gurobi parameter Name=Value (repeatable), e.g. --param NumericFocus=1; '
                         'overrides the defaults, e.g. --param IntFeasTol=1e-5')
    ap.add_argument('--sol-dir', default='~/solutions',
                    help='MIP starts: for an original model, <dir>/<set>/<name>_gurobi.mst.gz or '
                         '<dir>/<name>_gurobi.mst.gz is loaded if it exists (default: %(default)s)')
    ap.add_argument('--no-mip-start', action='store_true', help='load no MIP start')
    ap.add_argument('--require-all', action='store_true',
                    help='exit if any selected instance file is missing (default: skip the missing ones)')
    ap.add_argument('--allow-size-limited', action='store_true',
                    help='go on even if the license is size-limited (only models up to 2000 rows/columns)')
    ap.add_argument('--log-dir', default='', help='if given, write one Gurobi log per instance there')
    ap.add_argument('--dry-run', action='store_true', help='print what would run and exit')
    args = ap.parse_args()
    args.instance_dir = [os.path.abspath(os.path.expanduser(d)) for d in (args.instance_dir or ['~/instances'])]
    for d in args.instance_dir:
        if not os.path.isdir(d):
            print('Warning: --instance-dir %s is not a directory.' % d, flush=True)
    args.out = os.path.abspath(args.out)
    args.sol_dir = '' if args.no_mip_start else os.path.abspath(os.path.expanduser(args.sol_dir))
    args.solve_params = solve_params(args)
    if args.log_dir:
        args.log_dir = os.path.abspath(args.log_dir)
        os.makedirs(args.log_dir, exist_ok=True)

    # backend
    if args.backend in ('auto', 'gurobipy'):
        try:
            version = gurobipy_version()
            args.backend = 'gurobipy'
        except ImportError as e:
            if args.backend == 'gurobipy':
                sys.exit('*** ERROR: cannot import gurobipy: %s' % e)
            args.backend = 'gurobi_cl'
    if args.backend == 'gurobi_cl':
        exe = shutil.which(args.gurobi_cl)
        if exe is None and os.environ.get('GUROBI_HOME'):
            cand = os.path.join(os.environ['GUROBI_HOME'], 'bin', 'gurobi_cl')
            exe = cand if os.path.exists(cand) else None
        if exe is None and not args.dry_run:
            sys.exit('*** ERROR: gurobipy does not import and gurobi_cl was not found (set GUROBI_HOME '
                     'or PATH, or install gurobipy; see scripts/ip_obj/README.md).')
        args.gurobi_cl = exe or args.gurobi_cl
        version = gurobi_cl_version(exe) if exe else ''

    # CPUs
    cpus = [int(c) for c in args.cpus.split(',') if c.strip()] if args.cpus else []
    if args.threads < 1 or args.jobs < 1:
        sys.exit('*** ERROR: --threads and --jobs must be at least 1.')
    if cpus:
        if not hasattr(os, 'sched_setaffinity'):
            sys.exit('*** ERROR: CPU pinning needs Linux (os.sched_setaffinity); leave out --cpus.')
        avail = os.sched_getaffinity(0)
        bad = [c for c in cpus if c not in avail]
        if bad:
            sys.exit('*** ERROR: CPUs %s are not available to this process (available: %s).' % (bad, sorted(avail)))
        if len(set(cpus)) != len(cpus):
            sys.exit('*** ERROR: --cpus lists a CPU twice.')
        if args.jobs * args.threads > len(cpus):
            sys.exit('*** ERROR: --jobs %d x --threads %d needs %d CPUs, but --cpus lists %d.' % (
                args.jobs, args.threads, args.jobs * args.threads, len(cpus)))
    groups = [cpus[k * args.threads:(k + 1) * args.threads] for k in range(args.jobs)] if cpus else [[]] * args.jobs

    # work list
    with open(args.list, newline='') as fh:
        items = [(r['instance'], r['path']) for r in csv.DictReader(fh) if r.get('instance')]
    items = items[max(args.start, 1) - 1:]
    if args.max_lines > 0:
        items = items[:args.max_lines]
    if args.only:
        only = set(s.strip() for s in args.only.split(','))
        items = [it for it in items if it[0] in only]
    retry = set(s.strip() for s in args.retry.split(',') if s.strip())
    done = read_done(args.out, retry, args.dry_run)
    todo_names = [it for it in items if it[0] not in done]

    # find every file before starting
    todo, missing = [], []
    for name, rel in todo_names:
        f, root, kind, note = find_instance(args.instance_dir, rel)
        if f is None:
            missing.append((name, rel, note))
        else:
            todo.append((name, rel, f, root, kind, note, find_mip_start(args.sol_dir, name, rel, f)))
    by_kind = {}
    for it in todo:
        by_kind[it[4]] = by_kind.get(it[4], 0) + 1
    by_set = {}
    for name, rel, note in missing:
        by_set[set_folder(rel)] = by_set.get(set_folder(rel), 0) + 1
    miss_file = args.out + '.missing.txt'
    print('Gurobi %s via %s; %d lines selected, %d already in %s, %d to look up; %d job(s) x %d thread(s); '
          'CPUs: %s\nParameters: %s\nInstance dirs: %s' % (
              version or '?', args.backend, len(items), len(items) - len(todo_names), args.out,
              len(todo_names), args.jobs, args.threads,
              ' | '.join(','.join(map(str, g)) for g in groups) if cpus else 'not pinned',
              params_text(args.solve_params), ' '.join(args.instance_dir)), flush=True)
    print('Files: found %d (%s), missing %d%s' % (
        len(todo), ', '.join('%s %d' % (k, by_kind[k]) for k in sorted(by_kind)) or '-', len(missing),
        (' (by set: %s)' % ', '.join('%s %d' % (k, by_set[k]) for k in sorted(by_set))) if missing else ''),
        flush=True)
    n_start = sum(1 for it in todo if it[6])
    print('MIP starts: %s' % ('off (--no-mip-start)' if not args.sol_dir else
                              '%d of %d found in %s%s' % (n_start, len(todo), args.sol_dir,
                                                          '' if os.path.isdir(args.sol_dir) else ' (no such directory)')),
          flush=True)
    if missing and not args.dry_run:
        with open(miss_file, 'w') as fh:
            for name, rel, note in missing:
                fh.write('%s\t%s\t%s\n' % (name, rel, note))
        print('Missing instances written to %s; they are skipped, and a later run picks them up.' % miss_file,
              flush=True)
    elif not missing and not args.dry_run and os.path.exists(miss_file):
        os.remove(miss_file)  # from an earlier run; nothing is missing now
    if missing and args.require_all:
        sys.exit('*** ERROR: %d instance file(s) missing (--require-all); see %s.' % (
            len(missing), miss_file if not args.dry_run else 'the list below'))
    if args.dry_run:
        for name, rel, f, root, kind, note, mst in todo:
            print('  %s  %s  %s%s' % (name, f, note, ('  start ' + mst) if mst else ''))
        for name, rel, note in missing:
            print('  %s  MISSING  %s' % (name, note))
        return
    if not todo:
        return

    # license check, so that a missing or size-limited license does not fill the CSV with ERROR rows
    if args.backend == 'gurobipy':
        check_license_gurobipy(args)
    else:
        check_license_gurobi_cl(args)

    ctx = mp.get_context('spawn')
    queue = ctx.Queue()
    lock = ctx.Lock()
    for it in todo:
        queue.put(it)
    for _ in range(args.jobs):
        queue.put(None)
    stop_ev = ctx.Event()
    ready = ctx.RawArray('b', args.jobs)
    procs = [ctx.Process(target=worker, args=(k + 1, queue, lock, args, version, groups[k], stop_ev, ready),
                         daemon=False)
             for k in range(args.jobs)]
    signal.signal(signal.SIGTERM, _on_stop_signal)
    if signal.getsignal(signal.SIGHUP) is not signal.SIG_IGN:  # keep nohup's protection
        signal.signal(signal.SIGHUP, _on_stop_signal)
    started = []
    try:
        for p in procs:
            if _STOP['signum'] is not None:
                break
            p.start()
            started.append(p)
        _STOP['raise'] = True
        if _STOP['signum'] is not None:
            raise StopRun(_STOP['signum'])
        for p in started:
            p.join()
    except (KeyboardInterrupt, StopRun) as e:
        procs = started
        for s in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT):
            signal.signal(s, signal.SIG_IGN)
        stop = isinstance(e, StopRun)
        name = signal.Signals(e.signum).name if stop else 'SIGINT'
        print('%s received; stopping the workers (running solves are not written).' % name, flush=True)
        # On Ctrl-C the whole process group already got SIGINT; on SIGTERM/SIGHUP to the parent only,
        # pass SIGINT on to the workers, so Gurobi stops each solve with status INTERRUPTED.
        stop_workers(procs, stop, stop_ev, ready)
        sys.exit(128 + (e.signum if stop else signal.SIGINT))
    bad = [p.exitcode for p in procs if p.exitcode]
    if bad:
        sys.exit('*** ERROR: %d worker(s) exited with an error: %s' % (len(bad), bad))


if __name__ == '__main__':
    main()
