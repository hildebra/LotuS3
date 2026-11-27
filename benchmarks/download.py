"""The benchmark's downloads, for a node that reaches the internet (run.sh download: SLURM's download partition). The
later steps run offline on compute nodes.

    python3 benchmarks/download.py            # every item that is due
    python3 benchmarks/download.py --check    # what is due (exit status 3 if anything)
    python3 benchmarks/download.py --only gtdb

Items:
  gtdb    GTDB's bac120 and ar53 metadata and every genome's 16S (ssu_all) of [databases] gtdb_release, into
          <db_dir>/gtdb/r<R>/ (MD5-checked against the release's MD5SUM.txt). With [databases] gtdb set: only checked.
  eukore  the Eukore package (protists and fungi; needed where a scenario has eukaryotes): [databases] eukore checked;
          else the archives of [databases] eukore_urls fetched and unpacked into <db_dir>/eukore/.
  env     the micromamba environment of envs/lotus3-bench.yaml (vsearch, ART), unless the tools the design needs are
          found: vsearch, and simulate_metagenomes ([tools] simulate_metagenomes; built from protal's repository,
          2.5.28 or later) or, with [design] read_simulator = art, ART.
  lotus3  [lotus3] binary answers -v, and its configuration (lOTUs.cfg) is there: checked, nothing fetched.

An item is done when its stamp (<db_dir>/.stamps/<item>.json) holds the key it would write now.
"""
import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request
import zipfile

import common
import design
import sources

GTDB = "https://data.gtdb.ecogenomic.org/releases"
ENV_YAML = os.path.join(common.HERE, "envs", "lotus3-bench.yaml")
ITEMS = ("gtdb", "eukore", "env", "lotus3")


def fetch(url, dest, md5=None, tries=5):
    """url -> dest, resuming a partial download (dest.part); md5 checked where given."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    part = dest + ".part"
    for attempt in range(1, tries + 1):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        request = urllib.request.Request(url, headers={"User-Agent": "lotus3-benchmark"})
        if have:
            request.add_header("Range", f"bytes={have}-")
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                mode = "ab" if have and response.status == 206 else "wb"
                with open(part, mode) as out:
                    shutil.copyfileobj(response, out, 1 << 20)
            break
        except (urllib.error.URLError, OSError) as e:
            if isinstance(e, urllib.error.HTTPError) and e.code == 416:  # the part is whole already
                break
            common.say(f"  {url}: {e} (try {attempt} of {tries})")
            if attempt == tries:
                raise SystemExit(f"could not fetch {url}")
            time.sleep(30 * attempt)
    if md5:
        digest = hashlib.md5()
        with open(part, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 22), b""):
                digest.update(block)
        if digest.hexdigest() != md5:
            os.remove(part)
            raise SystemExit(f"{url}: MD5 {digest.hexdigest()}, its release lists {md5}: removed, fetch again")
    os.replace(part, dest)


class Download:
    def __init__(self, conf):
        self.conf = conf
        self.stamps = common.Stamps(conf.db_dir())
        self.settings = design.settings(conf)
        self.needs_eukaryotes = any(design.scenario(conf, s)["protists"] + design.scenario(conf, s)["fungi"] > 0
                                    for s in self.settings["scenarios"].split(","))

    def key(self, item):
        c = self.conf
        if item == "gtdb":
            return dict(release=c.get("databases", "gtdb_release", "232"), given=c.get("databases", "gtdb"))
        if item == "eukore":
            return dict(given=c.get("databases", "eukore"), urls=c.get("databases", "eukore_urls"),
                        needed=self.needs_eukaryotes)
        if item == "env":
            with open(ENV_YAML) as fh:
                yaml = fh.read()
            return dict(yaml=common.digest(yaml), art=c.get("tools", "art"), vsearch=c.get("tools", "vsearch"),
                        env=c.get("tools", "env", "lotus3-bench"))
        return dict(binary=c.lotus3(), config=c.get("lotus3", "config"))

    def present(self, item):
        """Whether a done item's files are still there."""
        if item == "gtdb":
            paths = sources.gtdb_paths(self.conf)
            return all(os.path.isfile(paths[k]) for k in ("bac", "ar", "ssu"))
        if item == "eukore":
            return not self.needs_eukaryotes or sources.eukore_check(self.conf.eukore()) is None
        if item == "env":
            return all(self.conf.tool(t, required=False) for t in self.env_tools())
        return True

    def env_tools(self):
        """The benchmark's own tools: vsearch, and the read simulator's (ART from the environment;
        simulate_metagenomes is built from protal's repository, [tools] simulate_metagenomes)."""
        return ["vsearch", "art" if self.settings["read_simulator"] == "art" else "simulate_metagenomes"]

    def do(self, item):
        getattr(self, "do_" + item)()

    def do_gtdb(self):
        paths = sources.gtdb_paths(self.conf)
        release = paths["release"]
        names = {"bac": f"bac120_metadata_r{release}.tsv.gz", "ar": f"ar53_metadata_r{release}.tsv.gz",
                 "ssu": f"genomic_files_all/ssu_all_r{release}.fna.gz"}
        if self.conf.get("databases", "gtdb"):
            missing = [paths[k] for k in names if not os.path.isfile(paths[k])]
            if missing:
                raise SystemExit(f"[databases] gtdb = {paths['folder']} lacks {', '.join(missing)}")
            common.say(f"gtdb: r{release} files found in {paths['folder']}")
            return
        base = f"{GTDB}/release{release}/{release}.0"
        md5s = {}
        md5file = os.path.join(paths["folder"], "MD5SUM.txt")
        try:
            fetch(f"{base}/MD5SUM.txt", md5file)
            with open(md5file) as fh:
                for line in fh:
                    parts = line.split()
                    if len(parts) == 2:
                        md5s[parts[1].lstrip("*").lstrip("./")] = parts[0]
        except SystemExit:
            common.say("gtdb: no MD5SUM.txt for this release: the files are not checked")
        for key, name in names.items():
            dest = os.path.join(paths["folder"], name)
            if os.path.isfile(dest):
                continue
            common.say(f"gtdb: fetching {name}")
            fetch(f"{base}/{name}", dest, md5s.get(name))

    def do_eukore(self):
        if not self.needs_eukaryotes:
            common.say("eukore: no scenario has eukaryotes: not needed")
            return
        given = self.conf.get("databases", "eukore")
        if given:
            problem = sources.eukore_check(given)
            if problem:
                raise SystemExit(problem)
            common.say(f"eukore: package found, format {sources.eukore_format(given)}: {given}")
            return
        urls = self.conf.get("databases", "eukore_urls").split()
        if not urls:
            raise SystemExit("a scenario has protists or fungi: set [databases] eukore (an unpacked Eukore package, "
                             "e.g. the OUT/Eukore_<version> folder Eukore's build wrote) or [databases] eukore_urls")
        root = os.path.join(self.conf.db_dir(), "eukore")
        for url in urls:
            archive = os.path.join(root, "archives", os.path.basename(url.split("?")[0]))
            if not os.path.isfile(archive):
                common.say(f"eukore: fetching {url}")
                fetch(url, archive)
            common.say(f"eukore: unpacking {os.path.basename(archive)}")
            if zipfile.is_zipfile(archive):
                with zipfile.ZipFile(archive) as z:
                    z.extractall(root)
            else:
                with tarfile.open(archive) as t:
                    t.extractall(root)
        package = self.conf.eukore()
        problem = sources.eukore_check(package)
        if problem:
            raise SystemExit(f"eukore: unpacked into {root}, but {problem}")
        common.say(f"eukore: package {package} (format {sources.eukore_format(package)})")

    def do_env(self):
        tools = self.env_tools()
        if self.present("env"):
            common.say("env: " + ", ".join(f"{t} {self.conf.tool(t)}" for t in tools))
            return
        if "simulate_metagenomes" in tools and not self.conf.tool("simulate_metagenomes", required=False):
            raise SystemExit("env: simulate_metagenomes not found: build it from protal's repository (cmake --build "
                             "build --target simulate_metagenomes, 2.5.28 or later) and set [tools] "
                             "simulate_metagenomes, or set [design] read_simulator = art")
        mamba = self.conf.get("tools", "micromamba") or next(
            (shutil.which(x) for x in ("micromamba", "mamba", "conda") if shutil.which(x)), "")
        if not mamba:
            raise SystemExit("env: no micromamba, mamba or conda: set [tools] micromamba, or the tools' paths in [tools]")
        env = self.conf.get("tools", "env", "lotus3-bench")
        argv = [mamba, "create", "-y", "-n", env, "-f", ENV_YAML]
        if self.conf.get("tools", "env_prefix"):
            argv = [mamba, "create", "-y", "-p", self.conf.get("tools", "env_prefix"), "-f", ENV_YAML]
        common.say("env: " + " ".join(argv))
        if subprocess.run(argv).returncode != 0:
            raise SystemExit("env: creating the environment failed (above)")
        if not self.present("env"):
            raise SystemExit(f"env: created, but {' or '.join(tools)} not found in {self.conf.env_prefix() or env}")

    def do_lotus3(self):
        binary = self.conf.lotus3()
        if not os.path.isfile(binary):
            raise SystemExit(f"[lotus3] binary = {binary}: not found")
        cfg = self.conf.get("lotus3", "config") or os.path.join(os.path.dirname(binary), "lOTUs.cfg")
        if not os.path.isfile(cfg):
            raise SystemExit(f"lotus3's configuration {cfg} is missing: run its installer (perl helpers/"
                             f"autoInstall.pl) or set [lotus3] config")
        res = subprocess.run(["perl", binary, "-v"], capture_output=True, text=True)
        common.say(f"lotus3: {res.stdout.strip() or res.stderr.strip()[:200]} ({binary}; {cfg})")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_common_options(parser)
    args = parser.parse_args()
    conf = common.conf_from(args)
    d = Download(conf)
    due = []
    for item in ITEMS:
        if not common.selected(item, args.only):
            continue
        done, why = d.stamps.check(item, d.key(item))
        if done and not d.present(item):
            done, why = False, "its files are gone"
        if args.force or not done:
            due.append(item)
            common.say(f"due {item}: {'forced' if args.force else why}")
    if args.check:
        return common.CHECK_DUE if due else 0
    failed = []
    for item in due:
        try:
            d.do(item)
            d.stamps.mark(item, d.key(item))
        except (Exception, SystemExit) as e:  # no stamp: tried again next time
            common.say(f"FAILED {item}: {e}")
            failed.append(item)
    common.say("download summary: " + (f"FAILED {', '.join(failed)}" if failed else "all done"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
