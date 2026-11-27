"""Run lotus3 on the simulated datasets: every run of bench.conf's [runs] on every dataset, and the runs of
[ablations] on the datasets [runs] ablation_datasets names (default: each scenario's first noisy replicate).

    python3 benchmarks/run_lotus.py               # every run that is due, one after another on all threads
    python3 benchmarks/run_lotus.py --check       # what is due (exit status 3 if anything)
    python3 benchmarks/run_lotus.py --chunk 3/8   # array task 3 of 8: its share of the runs
    python3 benchmarks/run_lotus.py --only 'gut_r1/vsearch,soil_*/dada2'

A run is lotus3 -i <dataset>/reads -m <dataset>/map.txt -o <results_dir>/<dataset>/<run> -t <threads>
[-c [lotus3] config] [lotus3] options <the run's options>, its temporary files on the node's scratch (-tmp). Its log
is <results_dir>/<dataset>/<run>.log, its time and memory <run>.run.json. A run is done when lotus3 exits 0 and
leaves a non-empty OTU.fna and OTU.txt; otherwise <run>.failed says why, and the next call tries it again. A run is
killed after [resources] run_timeout_h hours (default 24), and inside a SLURM job before the job's time runs out.
One run failing never stops the others.
"""
import argparse
import fnmatch
import json
import os
import shlex
import subprocess
import sys
import time

import common

RUN_VERSION = 1  # raise when a change here alters what lotus3 is asked to do
DEFAULT_RUNS = [("vsearch", "-CL vsearch"), ("uparse", "-CL uparse"), ("swarm", "-CL swarm"),
                ("unoise", "-CL unoise"), ("dada2", "-CL dada2")]


def lotus3_version(conf):
    binary = conf.lotus3()
    try:
        out = subprocess.run(["perl", binary, "-v"], capture_output=True, text=True, timeout=120).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        out = ""
    return out or f"unknown ({common.file_id(binary)})"


def datasets(conf):
    """The simulated datasets that are done -> [(name, folder, its stamp's key digest)]."""
    base = conf.datasets_dir()
    stamps = common.Stamps(base)
    out = []
    if not os.path.isdir(base):
        return out
    for name in sorted(os.listdir(base)):
        folder = os.path.join(base, name)
        stamp = stamps.get(name)
        if stamp and os.path.isfile(os.path.join(folder, "dataset.json")):
            out.append((name, folder, common.digest(stamp["key"])))
    return out


def runs_of(conf, dataset):
    """The runs a dataset gets -> [(run name, options)]."""
    runs = [(k, v) for k, v in conf.items("runs") if k != "ablation_datasets"] or DEFAULT_RUNS
    patterns = conf.get("runs", "ablation_datasets", "*_r1").split(",")
    if any(fnmatch.fnmatch(dataset, p.strip()) for p in patterns):
        runs += conf.items("ablations")
    return [(k, v) for k, v in runs if v]


def plan(conf, version, only=None, chunk=None):
    """Every (dataset, run) of the matrix -> [dict(dataset, folder, run, options, key, out)]."""
    out = []
    common_opts = conf.get("lotus3", "options", "-buildPhylo 0")
    for name, folder, ds_key in datasets(conf):
        for run, options in runs_of(conf, name):
            label = f"{name}/{run}"
            if not common.selected(label, only) or not common.in_chunk(label, chunk):
                continue
            key = dict(version=RUN_VERSION, lotus3=version, binary=conf.lotus3(), config=conf.get("lotus3", "config"),
                       options=common_opts, run_options=options, dataset=ds_key)
            out.append(dict(dataset=name, folder=folder, run=run, options=options, common=common_opts, key=key,
                            label=label, out=os.path.join(conf.results_dir(), name, run)))
    return out


def run_one(conf, job, threads, timeout_h):
    results = conf.results_dir()
    parent = os.path.dirname(job["out"])
    os.makedirs(parent, exist_ok=True)
    base = os.path.join(parent, job["run"])
    for suffix in (".log", ".failed", ".run.json"):
        if os.path.exists(base + suffix):
            os.remove(base + suffix)
    if os.path.isdir(job["out"]):  # an earlier try's output: lotus3 wants a new folder
        common.remove_tree(job["out"], results)
    scratch = conf.scratch_dir()
    tmp = os.path.join(scratch, f"lotus3_bench_{job['dataset']}_{job['run']}_{os.getpid()}")
    argv = ["perl", conf.lotus3(), "-i", os.path.join(job["folder"], "reads"), "-m",
            os.path.join(job["folder"], "map.txt"), "-o", job["out"], "-t", str(threads), "-tmp", tmp]
    if conf.get("lotus3", "config"):
        argv += ["-c", conf.get("lotus3", "config")]
    argv += shlex.split(job["common"]) + shlex.split(job["options"])
    timeout = timeout_h * 3600
    left = common.slurm_seconds_left()
    if left is not None:
        if left < 1800:
            return dict(rc=-1, why=f"the job has {left // 60} minutes left: not started")
        timeout = min(timeout, left - 900)
    common.say(f"run {job['label']}: {' '.join(argv)}")
    res = common.timed_run(argv, base + ".log", timeout_s=timeout)
    if os.path.isdir(tmp):
        common.remove_tree(tmp, scratch)
    res.update(dataset=job["dataset"], run=job["run"], threads=threads, host=os.uname().nodename,
               argv=argv, finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    outputs = [os.path.join(job["out"], f) for f in ("OTU.fna", "OTU.txt")]
    if res["timed_out"]:
        res["why"] = f"killed after {timeout / 3600:.1f} h"
    elif res["rc"] != 0:
        res["why"] = f"lotus3 exited {res['rc']} (log: {base}.log)"
    elif not all(os.path.isfile(f) and os.path.getsize(f) > 0 for f in outputs):
        res["why"] = "lotus3 left no OTU.fna or OTU.txt"
    with open(base + ".run.json", "w") as fh:
        json.dump(res, fh, indent=1)
    if res.get("why"):
        with open(base + ".failed", "w") as fh:
            fh.write(res["why"] + "\n")
    return res


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_common_options(parser)
    args = parser.parse_args()
    conf = common.conf_from(args)
    version = lotus3_version(conf)
    stamps = common.Stamps(conf.results_dir())
    jobs = plan(conf, version, args.only, args.chunk)
    if not jobs:
        common.say("run_lotus: no dataset is simulated yet (simulate.py), or --only/--chunk names none")
    due = []
    for job in jobs:
        done, why = stamps.check(job["label"], job["key"])
        if args.force or not done:
            due.append(job)
            common.say(f"due {job['label']}: {'forced' if args.force else why}")
    if args.check:
        return common.CHECK_DUE if due else 0
    threads = conf.threads(args.threads)
    timeout_h = conf.getfloat("resources", "run_timeout_h", 24.0)
    failed = []
    for job in due:
        res = run_one(conf, job, threads, timeout_h)
        if res.get("why"):
            common.say(f"FAILED {job['label']}: {res['why']}")
            failed.append(job["label"])
        else:
            stamps.mark(job["label"], job["key"], wall_s=res["wall_s"], max_rss_mb=res["max_rss_mb"])
            common.say(f"done {job['label']}: {res['wall_s']} s, {res['max_rss_mb']} MB")
    common.say(f"run_lotus summary: {len(due) - len(failed)} of {len(due)} runs done"
               + (f"; FAILED {', '.join(failed)}" if failed else ""))
    return 1 if failed and len(failed) == len(due) else 0


if __name__ == "__main__":
    sys.exit(main())
