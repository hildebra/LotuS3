"""Shared by the benchmark's scripts: the configuration (bench.conf), its folders, the tools, sequence helpers, timed
runs, and the stamps that decide what a rerun redoes.

A step's stamp (a small JSON file in a .stamps/ folder beside its output) holds its key: what the output depends on,
written as version numbers, settings and file names and sizes. A step whose stamp holds the key it would write now is
done; any other is due. A change to a script redoes nothing by itself: a change that alters a step's output raises
that step's version constant (design.DESIGN_VERSION, run_lotus.RUN_VERSION, evaluate.SCORE_VERSION).

    python3 benchmarks/common.py get SECTION KEY [DEFAULT]   # a value of bench.conf (paths made whole), for run.sh

Standard library only (Python 3.8 or later), so that it runs on any cluster node.
"""
import configparser
import fnmatch
import glob
import gzip
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
DEFAULT_CONF = os.path.join(HERE, "bench.conf")
CONF_VARIABLE = "LOTUS_BENCH_CONF"
SCRATCH_VARIABLE = "LOTUS_BENCH_SCRATCH"  # run.sh sets it to a SLURM job's local disk
# values that are paths (relative ones taken from the configuration file's folder)
PATH_KEYS = {("paths", k) for k in ("db_dir", "data_dir", "results_dir", "eval_dir", "scratch_dir")} | {
    ("databases", "gtdb"), ("databases", "eukore"), ("lotus3", "binary"), ("lotus3", "config"),
    ("tools", "art"), ("tools", "vsearch"), ("tools", "micromamba"), ("tools", "env_prefix"),
    ("tools", "simulate_metagenomes"), ("tools", "sdm"),
    ("slurm", "logs"), ("slurm", "lock")}
CHECK_DUE = 3  # exit status of --check when something is due


def say(*parts):
    print(time.strftime("%H:%M:%S"), *parts, flush=True)


class Config:
    """bench.conf: --conf, else $LOTUS_BENCH_CONF, else benchmarks/bench.conf. A missing file is an empty one (every
    value its default), so that the tests and --help run without it."""

    def __init__(self, path=None):
        self.path = os.path.abspath(path or os.environ.get(CONF_VARIABLE) or DEFAULT_CONF)
        self.parser = configparser.ConfigParser(interpolation=None, inline_comment_prefixes=None)
        self.parser.optionxform = str  # keys keep their case (run names)
        if os.path.isfile(self.path):
            self.parser.read(self.path)
        self.folder = os.path.dirname(self.path)

    def get(self, section, key, default=""):
        value = self.parser.get(section, key, fallback="").strip()
        if not value:
            return default
        if (section, key) in PATH_KEYS:
            value = os.path.expanduser(os.path.expandvars(value))
            if not os.path.isabs(value):
                value = os.path.normpath(os.path.join(self.folder, value))
        return value

    def getint(self, section, key, default):
        value = self.get(section, key)
        return int(float(value)) if value else default

    def getfloat(self, section, key, default):
        value = self.get(section, key)
        return float(value) if value else default

    def items(self, section):
        """[(key, value)] of a section in file order (empty values kept), or [] where there is none."""
        if not self.parser.has_section(section):
            return []
        return [(k, v.strip()) for k, v in self.parser.items(section)]

    def need(self, section, key, what):
        value = self.get(section, key)
        if not value:
            raise SystemExit(f"{self.path}: set [{section}] {key} ({what})")
        return value

    # the folders -------------------------------------------------------------------------------------------------
    def db_dir(self):
        return self.need("paths", "db_dir", "the folder downloads go into")

    def data_dir(self):
        return self.need("paths", "data_dir", "the folder the simulated datasets go into")

    def datasets_dir(self):
        return os.path.join(self.data_dir(), "datasets")

    def results_dir(self):
        return self.get("paths", "results_dir") or os.path.join(self.data_dir(), "lotus3_results")

    def eval_dir(self):
        return self.get("paths", "eval_dir") or os.path.join(self.data_dir(), "evaluation")

    def scratch_dir(self):
        """Temporary files: a SLURM job's local disk (run.sh), else [paths] scratch_dir, else $TMPDIR, else
        <data_dir>/tmp."""
        return (os.environ.get(SCRATCH_VARIABLE) or self.get("paths", "scratch_dir") or os.environ.get("TMPDIR")
                or os.path.join(self.data_dir(), "tmp"))

    def threads(self, given=None):
        if given:
            return given
        for value in (os.environ.get("SLURM_CPUS_PER_TASK"), self.get("resources", "threads")):
            if value:
                return max(1, int(value))
        return max(1, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1)

    # the tools ---------------------------------------------------------------------------------------------------
    def env_prefix(self):
        """The micromamba environment's folder ([tools] env_prefix, else <root>/envs/<[tools] env>), or ""."""
        prefix = self.get("tools", "env_prefix")
        if prefix:
            return prefix
        env = self.get("tools", "env", "lotus3-bench")
        roots = [os.environ.get("MAMBA_ROOT_PREFIX", ""), os.environ.get("CONDA_PREFIX", ""),
                 os.path.expanduser("~/micromamba"), os.path.expanduser("~/miniforge3"),
                 os.path.expanduser("~/mambaforge"), os.path.expanduser("~/miniconda3")]
        for root in roots:
            if root and os.path.basename(root.rstrip("/")) == env and os.path.isdir(os.path.join(root, "bin")):
                return root  # the active environment itself
            if root and os.path.isdir(os.path.join(root, "envs", env)):
                return os.path.join(root, "envs", env)
        return ""

    def tool(self, name, required=True):
        """A tool's path: [tools] <name>, else the environment's bin/, else the PATH. name: art or vsearch."""
        executable = {"art": "art_illumina"}.get(name, name)
        path = self.get("tools", name)
        if not path:
            prefix = self.env_prefix()
            candidate = os.path.join(prefix, "bin", executable) if prefix else ""
            path = candidate if candidate and os.access(candidate, os.X_OK) else shutil.which(executable) or ""
        if required and not (path and os.access(path, os.X_OK)):
            raise SystemExit(f"{executable} not found: set [tools] {name} in {self.path}, or let download.py create "
                             f"the environment ([tools] env)")
        return path

    def lotus3(self):
        return self.get("lotus3", "binary") or os.path.join(REPO, "lotus3")

    def eukore(self):
        """The Eukore package: [databases] eukore, else the one package download.py unpacked into <db_dir>/eukore/,
        else ""."""
        package = self.get("databases", "eukore")
        if package or not self.get("paths", "db_dir"):
            return package
        root = os.path.join(self.get("paths", "db_dir"), "eukore")
        found = sorted(os.path.dirname(p) for p in glob.glob(os.path.join(root, "*", "manifest.json")))
        found += [root] if os.path.isfile(os.path.join(root, "manifest.json")) else []
        return found[-1] if found else ""


def conf_from(args):
    return Config(getattr(args, "conf", None))


def add_common_options(parser):
    parser.add_argument("--conf", help=f"the configuration (default ${CONF_VARIABLE}, else benchmarks/bench.conf)")
    parser.add_argument("--check", action="store_true",
                        help=f"say what is due and do nothing; exit status {CHECK_DUE} where anything is")
    parser.add_argument("--only", help="comma-separated names (datasets, runs or items) to do alone")
    parser.add_argument("--force", action="store_true", help="redo what --only names (or everything) even if done")
    parser.add_argument("--threads", type=int, help="threads (default: the SLURM job's cores, [resources] threads)")
    parser.add_argument("--chunk", help="I/N: this array task's share of the work (task I of N)")


def selected(name, only):
    """Whether --only (comma-separated names or glob patterns) takes this name; no --only takes all."""
    if not only:
        return True
    return any(fnmatch.fnmatch(name, pattern.strip()) for pattern in only.split(",") if pattern.strip())


def in_chunk(name, chunk):
    """Whether a work item belongs to array task I of N (by a digest of its name, so tasks never share an item)."""
    if not chunk:
        return True
    index, total = (int(x) for x in chunk.split("/"))
    if not 1 <= index <= total:
        raise SystemExit(f"--chunk {chunk}: I must be between 1 and N")
    return int(hashlib.md5(name.encode()).hexdigest(), 16) % total == index - 1


# stamps ------------------------------------------------------------------------------------------------------------
class Stamps:
    """The stamps of one folder: <folder>/.stamps/<name>.json, each holding the key its step was done with."""

    def __init__(self, folder):
        self.folder = os.path.join(folder, ".stamps")

    def path(self, name):
        return os.path.join(self.folder, name.replace("/", "__") + ".json")

    def get(self, name):
        try:
            with open(self.path(name)) as fh:
                return json.load(fh)
        except (OSError, ValueError):
            return None

    def check(self, name, key):
        """-> (done, why not)."""
        old = self.get(name)
        if old is None:
            return False, "not done"
        if old.get("key") == key:
            return True, ""
        changed = [k for k in sorted(set(key) | set(old.get("key", {}))) if key.get(k) != old["key"].get(k)]
        return False, "changed: " + ", ".join(f"{k}: {old['key'].get(k)} -> {key.get(k)}" for k in changed[:4])

    def mark(self, name, key, **extra):
        os.makedirs(self.folder, exist_ok=True)
        tmp = self.path(name) + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(dict(key=key, time=time.strftime("%Y-%m-%d %H:%M:%S"), **extra), fh, indent=1, sort_keys=True)
        os.replace(tmp, self.path(name))

    def drop(self, name):
        try:
            os.remove(self.path(name))
        except OSError:
            pass


def digest(value):
    """A short digest of a JSON-able value (a key inside another key)."""
    return hashlib.md5(json.dumps(value, sort_keys=True).encode()).hexdigest()[:12]


def file_id(path):
    """A file's name and size, as stamps record their inputs (not their digest: a check takes a second)."""
    try:
        return f"{os.path.basename(path)}:{os.path.getsize(path)}"
    except OSError:
        return f"{os.path.basename(path)}:missing"


# sequences ---------------------------------------------------------------------------------------------------------
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
         "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT", "I": "ACGT"}
_COMPLEMENT = str.maketrans("ACGTUNRYSWKMBDHVacgtunryswkmbdhv", "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb")


def revcomp(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def open_text(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode, compresslevel=4) if "w" in mode else gzip.open(path, mode)
    return open(path, mode.replace("t", ""))


def read_fasta(path, wanted=None, name_of=None):
    """Yield (name, sequence) of a FASTA file (gzipped or not); name: the header's first word, or name_of(header).
    wanted: a set of names, the others skipped without joining their lines."""
    name, keep, parts = None, False, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    yield name, "".join(parts).upper()
                header = line[1:].rstrip("\n")
                name = name_of(header) if name_of else header.split(None, 1)[0] if header.strip() else ""
                keep = wanted is None or name in wanted
                parts = []
            elif keep:
                parts.append(line.strip())
    if keep and name is not None:
        yield name, "".join(parts).upper()


def write_fasta(path, records, width=0):
    with open_text(path, "wt") as fh:
        for name, seq in records:
            if width:
                fh.write(f">{name}\n" + "".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width)))
            else:
                fh.write(f">{name}\n{seq}\n")


def iter_tsv(path, columns=None):
    """Yield the rows of a table with a header line as dicts (lines starting with # before the header skipped);
    columns: only these keys (a large table read without holding it)."""
    with open_text(path) as fh:
        header = None
        for line in fh:
            if header is None:
                if line.startswith("#") and not line.startswith("#SampleID"):
                    continue
                header = line.rstrip("\n").split("\t")
                keep = [(i, h) for i, h in enumerate(header) if columns is None or h in columns]
                continue
            if line.strip():
                f = line.rstrip("\n").split("\t")
                yield {h: f[i] if i < len(f) else "" for i, h in keep}


def read_tsv(path):
    """A table with a header line -> [row dicts]."""
    return list(iter_tsv(path))


def write_tsv(path, rows, columns=None):
    """[row dicts] -> a table; columns: their order (default: the first row's keys)."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    columns = columns or (list(rows[0].keys()) if rows else [])
    tmp = path + ".tmp"
    with open_text(tmp + (".gz" if path.endswith(".gz") else ""), "wt") as fh:
        fh.write("\t".join(columns) + "\n")
        for row in rows:
            fh.write("\t".join(fmt(row.get(c, "")) for c in columns) + "\n")
    os.replace(tmp + (".gz" if path.endswith(".gz") else ""), path)


def fmt(value):
    if isinstance(value, float):
        return f"{value:.4g}" if abs(value) < 1e6 else f"{value:.0f}"
    return str(value)


# runs --------------------------------------------------------------------------------------------------------------
def slurm_seconds_left():
    """Seconds this SLURM job has left (squeue's %L), or None outside a job or where it cannot tell."""
    job = os.environ.get("SLURM_JOB_ID")
    if not job or not shutil.which("squeue"):
        return None
    try:
        text = subprocess.run(["squeue", "-h", "-j", job, "-o", "%L"], capture_output=True, text=True,
                              timeout=60).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None
    if not text or text in ("UNLIMITED", "NOT_SET", "INVALID"):
        return None
    days, _, clock = text.rpartition("-")
    parts = [int(x) for x in clock.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0)
    return (int(days) if days else 0) * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def timed_run(argv, log_path, cwd=None, timeout_s=None, env=None):
    """Run a command, its output into log_path; kill its whole process group after timeout_s. -> {rc, wall_s, cpu_s,
    max_rss_mb, timed_out}; max_rss_mb is the largest process of the command and the children it waited for."""
    os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)
    timed_out = []
    start = time.time()
    with open(log_path, "ab") as log:
        log.write(("$ " + " ".join(argv) + "\n").encode())
        log.flush()
        proc = subprocess.Popen(argv, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
                                env=env)

        def kill():
            timed_out.append(True)
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                time.sleep(20)
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass

        timer = threading.Timer(timeout_s, kill) if timeout_s else None
        if timer:
            timer.daemon = True
            timer.start()
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = status  # reaped here: Popen must not wait for it again
        if timer:
            timer.cancel()
    rc = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    rss_kb = usage.ru_maxrss / (1024 if sys.platform == "darwin" else 1)
    return dict(rc=rc, wall_s=round(time.time() - start, 1), cpu_s=round(usage.ru_utime + usage.ru_stime, 1),
                max_rss_mb=round(rss_kb / 1024, 1), timed_out=bool(timed_out))


def remove_tree(path, inside):
    """Remove a folder, but only one inside `inside` (a results or scratch folder the benchmark owns)."""
    real, root = os.path.realpath(path), os.path.realpath(inside)
    if not real.startswith(root + os.sep):
        raise SystemExit(f"refusing to remove {path}: not inside {inside}")
    shutil.rmtree(real, ignore_errors=True)


def main(argv):
    if len(argv) >= 3 and argv[0] == "get":
        print(Config().get(argv[1], argv[2], argv[3] if len(argv) > 3 else ""))
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
