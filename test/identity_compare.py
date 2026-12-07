#!/usr/bin/env python3
"""Classify and compare the runs of test/identity_smoke.sh (python3 standard library only).

  identity_compare.py summarize --runs DIR --repeats N PAIR...
  identity_compare.py baseline  --runs DIR --repeats N --baseline DIR --options STR PAIR...
  identity_compare.py compare   --runs DIR --repeats N --baseline DIR PAIR...

PAIR is <instance>_d<depth>; run k of a pair is in <runs>/<pair>/run<k>/.

Cut files are compared after masking the value of GEN_TIME (the only timing value in a cut file).
Log columns are read by header name (the log has a row of section names and a row of column names);
a column is identified by "<section>/<name>", because some names appear in more than one section.
compared_column() lists the columns compared on stable pairs. A compared column whose value already varied
between the baseline runs of a pair is not compared for that pair; compare prints how many such columns
each pair has. A compared column that is in only one of the two logs (e.g., added by the new build) is
reported, not failed. compare fails when a stable pair differs, a run fails, or a pair is not in the baseline.
"""

import argparse
import csv
import datetime
import hashlib
import json
import os
import re
import sys

CUTS_FILE = "cuts.txt"
LOG_FILE = "log.csv"
EXIT_FILE = "exit_code"

GEN_TIME_RE = re.compile(rb"(GEN_TIME )\S+")


# PARAM INFO columns that hold paths (they change with the output directory or the machine)
PATH_PARAMS = {"filename", "logfile", "optfile", "solfile", "tmpfolder"}


def compared_column(section, name):
    """True for the log columns that must match on a stable pair.

    The parameters (PARAM INFO, except the paths), the exit reason, everything in BOUND INFO (LP, disjunctive,
    and post-cut bounds and cut counts), the node columns of BB INFO, and the objective, bound, node,
    iteration, root-pass, and root-iteration columns of FULL BB INFO; never a measured time.
    The log has no separate branch-and-bound status column.
    A column that already varied between the baseline runs is not compared (compare says how many).
    """
    upper = name.upper()
    if section == "PARAM INFO":  # includes the time limits, which are parameters, not measured times
        lower = name.lower()
        return not (lower in PATH_PARAMS or lower.endswith(("file", "folder", "dir", "path")))
    if "TIME" in upper:
        return False
    if section == "WRAP UP INFO":
        return name == "ExitReason"
    if section == "BOUND INFO":
        return True
    if section == "BB INFO":
        return "NODES" in upper
    if section == "FULL BB INFO":
        return any(k in upper for k in ("OBJ", "BOUND", "NODES", "ITERS", "ROOT_PASSES"))
    return False


def cut_digest(path):
    """sha256 of the cut file with the value of GEN_TIME masked; None if the file is missing."""
    try:
        with open(path, "rb") as f:
            data = f.read()
    except OSError:
        return None
    return hashlib.sha256(GEN_TIME_RE.sub(rb"\1*", data)).hexdigest()


def read_log(path):
    """Return ({section/name: value} of the last data row, extra info), or (None, error message)."""
    try:
        with open(path, newline="") as f:
            rows = list(csv.reader(f))
    except OSError as e:
        return None, "cannot read log: %s" % e
    if len(rows) < 3:
        return None, "log has no data row"
    sections, names, data = rows[0], rows[1], rows[-1]
    values = {}
    section = ""
    for i, name in enumerate(names):
        if i < len(sections) and sections[i]:
            section = sections[i]
        if not name:
            continue
        key = section + "/" + name
        values[key] = data[i] if i < len(data) else ""
    return values, None


def read_run(run_dir):
    """Everything compared about one run."""
    run = {"dir": run_dir, "errors": []}
    try:
        with open(os.path.join(run_dir, EXIT_FILE)) as f:
            run["exit_code"] = int(f.read().strip())
    except (OSError, ValueError):
        run["exit_code"] = None
        run["errors"].append("no exit code (run did not finish)")
    if run["exit_code"] not in (None, 0):
        run["errors"].append("exit code %s" % run["exit_code"])
    run["cuts"] = cut_digest(os.path.join(run_dir, CUTS_FILE))
    if run["cuts"] is None:
        run["errors"].append("no cut file")
    values, err = read_log(os.path.join(run_dir, LOG_FILE))
    if values is None:
        run["errors"].append(err)
        values = {}
    run["all_values"] = values
    run["values"] = {k: v for k, v in values.items() if compared_column(*k.split("/", 1))}
    return run


def read_pair(runs_dir, pair, repeats):
    return [read_run(os.path.join(runs_dir, pair, "run%d" % k)) for k in range(1, repeats + 1)]


def pair_parts(pair):
    inst, depth = pair.rsplit("_d", 1)
    return inst, int(depth)


def short(digest):
    return digest[:12] if digest else "-"


def cmd_summarize(args):
    print("\n%-14s %4s  %-10s %-14s %-28s %s" % ("pair", "runs", "exit", "cut files", "ExitReason", "BEST REF+V NODES"))
    status = 0
    for pair in args.pairs:
        runs = read_pair(args.runs, pair, args.repeats)
        exits = ",".join(str(r["exit_code"]) for r in runs)
        digests = sorted(set(r["cuts"] for r in runs if r["cuts"]))
        reasons = sorted(set(r["values"].get("WRAP UP INFO/ExitReason", "?") for r in runs))
        nodes = sorted(set(r["values"].get("FULL BB INFO/BEST REF+V NODES", "?") for r in runs))
        if any(r["errors"] for r in runs):
            status = 1
        print("%-14s %4d  %-10s %-14s %-28s %s" % (pair, len(runs), exits, "%d distinct" % len(digests),
                                                ";".join(reasons), ";".join(nodes)))
    return status


def cmd_baseline(args):
    os.makedirs(args.baseline, exist_ok=True)
    reference = {
        "created": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "repeats": args.repeats,
        "options": args.options,
        "pairs": {},
    }
    lines = []
    counts = {"stable": 0, "unstable": 0, "error": 0}
    versions = None
    for pair in args.pairs:
        inst, depth = pair_parts(pair)
        runs = read_pair(args.runs, pair, args.repeats)
        errors = sorted(set("run%d: %s" % (k + 1, e) for k, r in enumerate(runs) for e in r["errors"]))
        digests = [r["cuts"] for r in runs]
        distinct = sorted(set(d for d in digests if d))
        if errors:
            status = "error"
        elif len(distinct) == 1:
            status = "stable"
        else:
            status = "unstable"
        counts[status] += 1
        # Log columns that already differ between the baseline runs are not compared later
        keys = sorted(set().union(*(r["values"].keys() for r in runs)))
        varying = [k for k in keys if len(set(r["values"].get(k) for r in runs)) > 1]
        first = runs[0]
        if versions is None and first["all_values"]:
            v = first["all_values"]
            versions = {k: v.get("VERSION INFO/" + k, "") for k in ("vpc_version", "cbc_version", "clp_version", "cpu_model")}
        reference["pairs"][pair] = {
            "instance": inst,
            "depth": depth,
            "status": status,
            "errors": errors,
            "cut_digests": {d: digests.count(d) for d in distinct},
            "values": {k: v for k, v in first["values"].items() if k not in varying},
            "varying_columns": varying,
        }
        lines.append((pair, inst, depth, status, len(runs), len(distinct),
                      distinct[0] if status == "stable" else "", len(varying),
                      first["values"].get("WRAP UP INFO/ExitReason", ""),
                      "; ".join(errors)))
    reference["versions"] = versions or {}

    with open(os.path.join(args.baseline, "reference.json"), "w") as f:
        json.dump(reference, f, indent=1, sort_keys=True)
        f.write("\n")
    with open(os.path.join(args.baseline, "classification.tsv"), "w") as f:
        f.write("pair\tinstance\tdepth\tstatus\truns\tdistinct_cut_files\tcut_sha256\tvarying_log_columns\texit_reason\terrors\n")
        for line in lines:
            f.write("\t".join(str(x) for x in line) + "\n")

    summary = []
    summary.append("Identity smoke baseline (test/identity_smoke.sh baseline)")
    summary.append("Created: %s" % reference["created"])
    for k, v in sorted(reference["versions"].items()):
        summary.append("%s: %s" % (k, v))
    summary.append("Options: -d <depth> %s" % args.options)
    summary.append("Runs per pair: %d" % args.repeats)
    summary.append("Pairs: %d stable, %d unstable, %d with errors" % (counts["stable"], counts["unstable"], counts["error"]))
    summary.append("")
    summary.append("%-14s %-9s %s" % ("pair", "status", "cut files (runs each) / varying log columns / errors"))
    for (pair, inst, depth, status, nruns, ndistinct, digest, nvarying, reason, errs) in lines:
        dist = reference["pairs"][pair]["cut_digests"]
        detail = ", ".join("%s (%d)" % (short(d), c) for d, c in sorted(dist.items(), key=lambda x: -x[1]))
        extra = ""
        if nvarying:
            extra += "; %d log columns vary (not compared)" % nvarying
        if errs:
            extra += "; " + errs
        summary.append("%-14s %-9s %s%s" % (pair, status, detail, extra))
    text = "\n".join(summary) + "\n"
    with open(os.path.join(args.baseline, "summary.txt"), "w") as f:
        f.write(text)
    print()
    print(text)
    print("Saved %s/{classification.tsv,reference.json,summary.txt}" % args.baseline)
    return 1 if counts["error"] else 0


def cmd_compare(args):
    with open(os.path.join(args.baseline, "reference.json")) as f:
        reference = json.load(f)
    report = []
    failed = []
    new_cut_files = 0
    for pair in args.pairs:
        ref = reference["pairs"].get(pair)
        runs = read_pair(args.runs, pair, args.repeats)
        if ref is None:
            report.append("%-14s FAIL: not in the baseline" % pair)
            failed.append(pair)
            continue
        for k, run in enumerate(runs, start=1):
            label = pair if args.repeats == 1 else "%s run%d" % (pair, k)
            problems = list(run["errors"])
            if ref["status"] != "stable":
                if run["cuts"] in ref["cut_digests"]:
                    known = "matches a baseline cut file"
                else:
                    known = "NEW cut file"
                    new_cut_files += 1
                report.append("%-14s %s (baseline: %s, not compared): cuts %s, %s%s" % (
                    label, "ERROR" if problems else "reported", ref["status"], short(run["cuts"]), known,
                    ("; " + "; ".join(problems)) if problems else ""))
                if problems:
                    failed.append(label)
                continue
            (base_digest,) = ref["cut_digests"].keys()
            if run["cuts"] is not None and run["cuts"] != base_digest:
                problems.append("cut file differs (%s, baseline %s)" % (short(run["cuts"]), short(base_digest)))
            notes = []
            # Columns that exist on only one side (e.g., a column added by the new build) are reported, not failed
            only_base = sorted(k for k in ref["values"] if k not in run["values"])
            only_new = sorted(k for k in run["values"]
                              if k not in ref["values"] and k not in ref["varying_columns"])
            for key, base_val in sorted(ref["values"].items()):
                new_val = run["values"].get(key)
                if new_val is not None and new_val != base_val:
                    problems.append("%s: %s (baseline %s)" % (key, new_val, base_val))
            if ref["varying_columns"]:
                notes.append("%d columns not compared (varied in baseline)" % len(ref["varying_columns"]))
            if only_base:
                notes.append("not in new log: %s" % ", ".join(only_base))
            if only_new:
                notes.append("not in baseline: %s" % ", ".join(only_new))
            note = (" [" + "; ".join(notes) + "]") if notes else ""
            if problems:
                failed.append(label)
                report.append("%-14s DIFFERS: %s%s" % (label, "; ".join(problems), note))
            else:
                report.append("%-14s same%s" % (label, note))
    n_stable = sum(1 for p in args.pairs if reference["pairs"].get(p, {}).get("status") == "stable")
    report.append("")
    report.append("%d of %d pairs are stable in the baseline; %d runs differ or failed; "
                  "%d runs of unstable pairs gave a cut file not seen in the baseline." % (
                      n_stable, len(args.pairs), len(failed), new_cut_files))
    report.append("RESULT: %s" % ("FAIL" if failed else "PASS"))
    text = "\n".join(report) + "\n"
    with open(os.path.join(args.runs, "compare_report.txt"), "w") as f:
        f.write(text)
    print()
    print(text)
    return 1 if failed else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mode", choices=["summarize", "baseline", "compare"])
    parser.add_argument("--runs", required=True)
    parser.add_argument("--repeats", type=int, required=True)
    parser.add_argument("--baseline")
    parser.add_argument("--options", default="")
    parser.add_argument("pairs", nargs="+")
    args = parser.parse_args()
    if args.mode != "summarize" and not args.baseline:
        parser.error("--baseline is needed")
    return {"summarize": cmd_summarize, "baseline": cmd_baseline, "compare": cmd_compare}[args.mode](args)


if __name__ == "__main__":
    sys.exit(main())
