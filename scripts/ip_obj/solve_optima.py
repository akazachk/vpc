#!/usr/bin/env python3
"""Solve the instances in scripts/ip_obj/rounded_instances.csv to gap 0 with Gurobi and append one
row per instance to an output CSV (issue #112). See scripts/ip_obj/README.md.

Usage:
  python3 scripts/ip_obj/solve_optima.py [--list LIST] [--instance-dir ~/instances] [--out FILE]
      [--time-limit 300] [--threads 1] [--jobs N --cpus 0,2,4,...] [--start K] [--max-lines M]
      [--backend auto|gurobipy|gurobi_cl] [--param Name=Value ...] [--retry STATUS,...] [--dry-run]

Each instance is solved with MIPGap=0 and MIPGapAbs=0 (plus the time limit and threads given).
Output columns: instance, path, objective (%.17g), best_bound (%.17g), status (Gurobi status name),
mip_gap, runtime, node_count, gurobi_version, timestamp, threads, time_limit, cpus, hostname, backend,
file, note.

Resume: an instance already in the output CSV is skipped (unless its status is listed in --retry).
Each row is appended and flushed (and fsync'ed) as soon as its solve ends, under a lock, so a kill
loses at most the solves that are running. A solve that ends INTERRUPTED (e.g., Ctrl-C) is not
written, so it runs again on the next call.

Parallel: --jobs N runs N worker processes; with --cpus, worker k is pinned (os.sched_setaffinity)
to its own --threads CPUs from the list (worker 1 gets the first --threads CPUs, and so on), and the
Gurobi solve (gurobipy in the worker, or the gurobi_cl child process) inherits that affinity.

Backend: gurobipy if it imports (default "auto"), otherwise the gurobi_cl command line tool, which
writes a JSON result file (ResultFile=<tmp>.json) that is parsed for the status, objective, bound,
gap, runtime and node count; if no JSON file is written, the log is parsed instead (the log shows
only about 13 significant digits, which the note column says).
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
import socket
import subprocess
import sys
import tempfile
import time

OUT_COLS = ['instance', 'path', 'objective', 'best_bound', 'status', 'mip_gap', 'runtime',
            'node_count', 'gurobi_version', 'timestamp', 'threads', 'time_limit', 'cpus',
            'hostname', 'backend', 'file', 'note']

# Gurobi optimization status codes (same in every version since 9; 17 MEM_LIMIT since 12)
STATUS_NAMES = {1: 'LOADED', 2: 'OPTIMAL', 3: 'INFEASIBLE', 4: 'INF_OR_UNBD', 5: 'UNBOUNDED',
                6: 'CUTOFF', 7: 'ITERATION_LIMIT', 8: 'NODE_LIMIT', 9: 'TIME_LIMIT',
                10: 'SOLUTION_LIMIT', 11: 'INTERRUPTED', 12: 'NUMERIC', 13: 'SUBOPTIMAL',
                14: 'INPROGRESS', 15: 'USER_OBJ_LIMIT', 16: 'WORK_LIMIT', 17: 'MEM_LIMIT'}

# statuses that are not written, so that the instance is solved again on the next call
NOT_WRITTEN = {'INTERRUPTED'}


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
    if key == 'node_count' and isinstance(x, (int, float)):
        return '%d' % x
    if key == 'time_limit' and isinstance(x, float):
        return '%g' % x
    return fmt(x)


def find_file(inst_dir, rel):
    """<inst_dir>/<rel>.mps[.gz|.bz2], else a unique file with that name in another set directory."""
    for ext in ('.mps', '.mps.gz', '.mps.bz2'):
        f = os.path.join(inst_dir, rel + ext)
        if os.path.isfile(f):
            return f, ''
    prefix, name = rel.split('/', 1)[0], rel.rsplit('/', 1)[-1]
    hits = []
    for ext in ('.mps', '.mps.gz', '.mps.bz2'):
        hits += glob.glob(os.path.join(inst_dir, prefix, '*', name + ext))
    hits = sorted(set(hits))
    if len(hits) == 1:
        return hits[0], 'path not found; used ' + os.path.relpath(hits[0], inst_dir)
    if len(hits) > 1:
        return None, 'path not found; several candidates: ' + ' '.join(os.path.relpath(h, inst_dir) for h in hits)
    return None, 'file not found: %s/%s.mps[.gz|.bz2]' % (inst_dir, rel)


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


# ---------------------------------------------------------------------------------------------
# Backends. Each returns a dict with the OUT_COLS fields it knows.

def solve_gurobipy(f, args):
    import gurobipy as gp
    from gurobipy import GRB
    env = gp.Env(empty=True)
    env.setParam('OutputFlag', 1 if args.log_dir else 0)
    env.setParam('LogToConsole', 0)
    env.start()
    try:
        model = gp.read(f, env)
        try:
            model.setParam('MIPGap', 0.0)
            model.setParam('MIPGapAbs', 0.0)
            model.setParam('TimeLimit', args.time_limit)
            model.setParam('Threads', args.threads)
            for k, v in args.param:
                model.setParam(k, v)
            if args.log_dir:
                model.setParam('LogFile', log_path(args, f))
            model.optimize()
            code = model.Status
            status = STATUS_NAMES.get(code, str(code))
            res = {'status': status, 'runtime': model.Runtime}
            if model.SolCount > 0:
                res['objective'] = model.ObjVal
            try:
                res['best_bound'] = model.ObjBound
            except (gp.GurobiError, AttributeError):
                pass
            try:
                res['mip_gap'] = model.MIPGap
            except (gp.GurobiError, AttributeError):
                pass
            try:
                res['node_count'] = model.NodeCount
            except (gp.GurobiError, AttributeError):
                pass
            if not model.IsMIP:
                res['note'] = 'model has no integer variables'
            return res
        finally:
            model.dispose()
    finally:
        env.dispose()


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


LOG_STATUS = [
    (re.compile(r'^Optimal solution found'), 'OPTIMAL'),
    (re.compile(r'^Time limit reached'), 'TIME_LIMIT'),
    (re.compile(r'^Model is infeasible or unbounded'), 'INF_OR_UNBD'),
    (re.compile(r'^Model is infeasible'), 'INFEASIBLE'),
    (re.compile(r'^Model is unbounded'), 'UNBOUNDED'),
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
                      ('runtime', 'Runtime'), ('node_count', 'NodeCount')):
        if jkey in info:
            try:
                res[key] = float(info[jkey])
            except (TypeError, ValueError):
                pass
    if int(info.get('SolCount', 1) or 0) == 0:
        res.pop('objective', None)
    return res


def solve_gurobi_cl(f, args):
    tmp = tempfile.mkdtemp(prefix='solve_optima_')
    try:
        js = os.path.join(tmp, 'result.json')
        log = log_path(args, f) if args.log_dir else os.path.join(tmp, 'gurobi.log')
        cmd = [args.gurobi_cl, 'MIPGap=0', 'MIPGapAbs=0', 'TimeLimit=%s' % args.time_limit,
               'Threads=%d' % args.threads, 'ResultFile=' + js, 'LogFile=' + log, 'LogToConsole=0']
        cmd += ['%s=%s' % (k, v) for k, v in args.param]
        cmd.append(f)
        p = subprocess.run(cmd, capture_output=True, text=True)
        text = ''
        if os.path.exists(log):
            with open(log, errors='replace') as fh:
                text = fh.read()
        text = text or (p.stdout or '')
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
            tail = ' | '.join((p.stderr or text).strip().splitlines()[-3:])
            res['note'] = 'gurobi_cl exit code %d: %s' % (p.returncode, tail)
        return res
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def log_path(args, f):
    base = os.path.basename(f)
    for ext in ('.mps.gz', '.mps.bz2', '.mps'):
        if base.endswith(ext):
            base = base[:-len(ext)]
    return os.path.join(args.log_dir, base + '.log')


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
    name, rel = item
    row = {'instance': name, 'path': rel, 'gurobi_version': version, 'threads': args.threads,
           'time_limit': args.time_limit, 'cpus': ' '.join(str(c) for c in cpus) if cpus else '',
           'hostname': socket.gethostname(), 'backend': args.backend}
    f, note = find_file(args.instance_dir, rel)
    if f is None:
        row.update({'status': 'MISSING_FILE', 'note': note})
    else:
        row['file'] = os.path.relpath(f, args.instance_dir)
        t0 = time.time()
        try:
            res = solve_gurobipy(f, args) if args.backend == 'gurobipy' else solve_gurobi_cl(f, args)
        except KeyboardInterrupt:
            raise
        except Exception as e:  # noqa: BLE001 -- record any solver error and go on
            res = {'status': 'ERROR', 'note': '%s: %s' % (type(e).__name__, e), 'runtime': time.time() - t0}
        row.update(res)
        if note:
            row['note'] = (note + '; ' + row.get('note', '')).strip('; ')
    row['timestamp'] = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
    return row


def worker(wid, queue, lock, args, version, cpus):
    if cpus:
        os.sched_setaffinity(0, set(cpus))
    try:
        while True:
            item = queue.get()
            if item is None:
                return
            row = run_one(item, args, version, cpus)
            if row['status'] in NOT_WRITTEN:
                # Ctrl-C reaches Gurobi too, which then stops with INTERRUPTED: stop this worker
                print('[worker %d] %s: %s, not written; stopping' % (wid, item[0], row['status']), flush=True)
                return
            append_row(args.out, lock, row)
            report(wid, cpus, item, row)
    except KeyboardInterrupt:
        return


def report(wid, cpus, item, row):
    try:
        _report(wid, cpus, item, row)
    except OSError:  # e.g., stdout piped into a program that exited; the row is already written
        pass


def _report(wid, cpus, item, row):
    print('[worker %d%s] %s: %s obj=%s bound=%s %.1fs' % (
        wid, ' cpu ' + ','.join(map(str, cpus)) if cpus else '', item[0], row['status'],
        fmt(row.get('objective')), fmt(row.get('best_bound')), float(row.get('runtime') or 0)),
        flush=True)


def read_done(out, retry):
    done = {}
    if os.path.exists(out) and os.path.getsize(out) > 0:
        with open(out, newline='') as fh:
            for r in csv.DictReader(fh):
                if r.get('instance'):
                    done[r['instance']] = r.get('status', '')  # last row wins
    return {k for k, st in done.items() if st not in retry}


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description='Solve instances to gap 0 with Gurobi (issue #112).')
    ap.add_argument('--list', default=os.path.join(here, 'rounded_instances.csv'),
                    help='list file with columns instance,path (default: %(default)s)')
    ap.add_argument('--instance-dir', default=os.path.expanduser('~/instances'),
                    help='root of the instance tree; <dir>/<path>.mps[.gz|.bz2] (default: %(default)s)')
    ap.add_argument('--out', default='ip_obj_solves.csv', help='output CSV, appended to (default: %(default)s)')
    ap.add_argument('--time-limit', type=float, default=300.0, help='seconds per instance (default: %(default)s)')
    ap.add_argument('--threads', type=int, default=1, help='Gurobi threads per solve (default: %(default)s)')
    ap.add_argument('--jobs', type=int, default=1, help='solves at a time (default: %(default)s)')
    ap.add_argument('--cpus', default='', help='comma-separated CPUs to pin to, e.g. 0,2,4,6,8,10,12,14; '
                    'worker k gets CPUs [(k-1)*threads, k*threads) of this list; empty: no pinning')
    ap.add_argument('--start', type=int, default=1, help='first list line to consider, 1-based (default: 1)')
    ap.add_argument('--max-lines', type=int, default=0, help='consider at most this many list lines from --start (0: all)')
    ap.add_argument('--only', default='', help='comma-separated instance names to consider (default: all)')
    ap.add_argument('--retry', default='', help='comma-separated statuses to solve again, e.g. TIME_LIMIT,ERROR,MISSING_FILE')
    ap.add_argument('--backend', choices=['auto', 'gurobipy', 'gurobi_cl'], default='auto')
    ap.add_argument('--gurobi-cl', default='gurobi_cl', help='gurobi_cl executable (default: on PATH, or $GUROBI_HOME/bin)')
    ap.add_argument('--param', type=parse_param, action='append', default=[],
                    help='extra Gurobi parameter Name=Value (repeatable), e.g. --param NumericFocus=1')
    ap.add_argument('--log-dir', default='', help='if given, write one Gurobi log per instance there')
    ap.add_argument('--dry-run', action='store_true', help='print what would run and exit')
    args = ap.parse_args()
    args.instance_dir = os.path.abspath(os.path.expanduser(args.instance_dir))
    args.out = os.path.abspath(args.out)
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
    done = read_done(args.out, retry)
    todo = [it for it in items if it[0] not in done]
    print('Gurobi %s via %s; %d lines selected, %d already in %s, %d to solve; %d job(s) x %d thread(s); '
          'time limit %g s; CPUs: %s' % (version or '?', args.backend, len(items), len(items) - len(todo),
                                       args.out, len(todo), args.jobs, args.threads, args.time_limit,
                                       ' | '.join(','.join(map(str, g)) for g in groups) if cpus else 'not pinned'),
          flush=True)
    if args.dry_run:
        for name, rel in todo:
            f, note = find_file(args.instance_dir, rel)
            print('  %s  %s  %s' % (name, f or '-', note))
        return
    if not todo:
        return

    ctx = mp.get_context('spawn')
    queue = ctx.Queue()
    lock = ctx.Lock()
    for it in todo:
        queue.put(it)
    for _ in range(args.jobs):
        queue.put(None)
    procs = [ctx.Process(target=worker, args=(k + 1, queue, lock, args, version, groups[k]), daemon=False)
             for k in range(args.jobs)]
    for p in procs:
        p.start()
    try:
        for p in procs:
            p.join()
    except KeyboardInterrupt:
        print('Interrupted; stopping the workers (running solves are not written).', flush=True)
        for p in procs:
            p.join(timeout=30)
            if p.is_alive():
                p.terminate()
        sys.exit(130)
    bad = [p.exitcode for p in procs if p.exitcode]
    if bad:
        sys.exit('*** ERROR: %d worker(s) exited with an error: %s' % (len(bad), bad))


if __name__ == '__main__':
    main()
