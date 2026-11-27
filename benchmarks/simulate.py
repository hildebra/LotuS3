"""Simulate the benchmark's datasets: paired-end MiSeq amplicon reads of known communities, and their truth.

    python3 benchmarks/simulate.py               # every dataset that is due ([design] in bench.conf)
    python3 benchmarks/simulate.py --check       # what is due (exit status 3 if anything)
    python3 benchmarks/simulate.py --chunk 2/4   # array task 2 of 4: its share of the replicates
    python3 benchmarks/simulate.py --model_only  # the community model's numbers alone (no sequences, seconds)

Per scenario and replicate (design.py) it draws the species (sources.py: GTDB prokaryotes of the scenario's habitat,
Eukore protists and fungi), cuts their amplicons by in-silico PCR (a species none of whose templates amplifies is
replaced by the next), draws the community (community.py), and for every sample the PCR's molecules (error variants,
chimeras) and their reads with ART (art_illumina -amp -p, [design] art_profile). A replicate in [design]
clean_replicates also gets a clean twin: the same templates and read counts, its chimeric reads drawn again from the
templates, as perfect reads (no PCR or sequencing error).

Each dataset is a folder <data_dir>/datasets/<name>/:
  reads/<sample>_R1.fastq.gz, _R2.fastq.gz, map.txt (lotus3's -m: the samples' files and both primers),
  truth/templates.tsv (every template: species, source sequence, reads), truth/template_counts.tsv (reads per
  template and sample, PCR variants counted with their template), truth/inserts.fna (the templates' sequences between
  the primers), truth/chimeras.tsv and .fna (the distinct chimeras and their reads), truth/species.tsv,
  truth/molecules/<sample>.tsv.gz (each read's template, PCR errors and chimera parents), dataset.json.
"""
import argparse
import concurrent.futures
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
import zlib

import common
import community
import design
import sources

TEMPLATES = {}  # the worker processes' templates (set by the pool's initializer)
READ_EXT = {"protal": ".fq.gz", "art": ".fastq.gz", "perfect": ".fastq.gz"}  # the reads' files, by who wrote them


# the read simulators ----------------------------------------------------------------------------------------------
def art_version(art):
    try:
        text = subprocess.run([art], capture_output=True, text=True, timeout=60).stdout
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    m = re.search(r"Version\s+([\d.]+)", text)
    return m.group(1) if m else "unknown"


def reads_tool(conf, settings, required=True):
    """The read simulator's path and version (in the datasets' keys): ART, or simulate_metagenomes."""
    if settings["read_simulator"] == "art":
        path = conf.tool("art", required=required)
        return path, ("art " + art_version(path)) if path else "art: none"
    if settings["read_simulator"] != "protal":
        raise SystemExit(f"[design] read_simulator = {settings['read_simulator']}: protal or art")
    path = conf.tool("simulate_metagenomes", required=False)
    if not path:
        if required:
            raise SystemExit("simulate_metagenomes not found: set [tools] simulate_metagenomes (protal's build: cmake "
                             "--build build --target simulate_metagenomes), or [design] read_simulator = art")
        return "", "simulate_metagenomes: none"
    try:
        out = subprocess.run([path, "--version"], capture_output=True, text=True, timeout=60).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        out = ""
    return path, out or "simulate_metagenomes: unknown"


def protal_reads(path, settings, samples, fastas, reads_dir, seed, threads, log):
    """Every sample's reads from its molecules (one FASTA a sample) by simulate_metagenomes --illumina_templates, on
    all threads: <reads_dir>/<sample>_R1.fq.gz and _R2."""
    table = os.path.join(os.path.dirname(fastas[samples[0]]), "templates.tsv")
    with open(table, "w") as fh:
        for s in samples:
            fh.write(f"{s}\t{os.path.abspath(fastas[s])}\t{os.path.abspath(os.path.join(reads_dir, s))}\n")
    argv = [path, "--illumina_templates", table, "--sequencer", settings["sequencer"], "--read_length",
            str(settings["read_length"]), "--seed", str(seed % (1 << 63)), "-t", str(threads)]
    for key in ("mean_quality", "calibration"):
        if str(settings[key]).strip():
            argv += ["--" + key, str(settings[key])]
    res = common.timed_run(argv, log)
    missing = [s for s in samples for k in (1, 2)
               if not os.path.isfile(os.path.join(reads_dir, f"{s}_R{k}{READ_EXT['protal']}"))]
    if res["rc"] != 0 or missing:
        raise RuntimeError(f"simulate_metagenomes failed (status {res['rc']}; log {log}): {' '.join(argv)}")
    for s in samples:
        os.remove(fastas[s])
    os.remove(table)


class Pools:
    """The species a scenario draws from, cached in <data_dir>/sources/ (GTDB's metadata is read once for all)."""

    def __init__(self, conf, settings):
        self.conf, self.settings = conf, settings
        self.gtdb = sources.gtdb_paths(conf)
        self.eukore = conf.eukore() or ""
        self.folder = os.path.join(conf.data_dir(), "sources")
        self.stamps = common.Stamps(self.folder)
        self._species = None

    def key(self, sc):
        key = dict(version=design.DESIGN_VERSION, gtdb=[common.file_id(self.gtdb[k]) for k in ("bac", "ar")],
                   habitat=sc["habitat"], boost=sc["habitat_boost"], pad_exclude=design.GUT_REGEX)
        if sc["protists"] + sc["fungi"] > 0:
            key.update(eukore=[common.file_id(os.path.join(self.eukore, f))
                               for f in ("manifest.json", "species.tsv", "rrna/records.tsv")],
                       euk=[self.settings[k] for k in ("fungi_groups", "excluded_groups", "euk_records")])
        return key

    def get(self, sc):
        path = os.path.join(self.folder, f"pool_{sc['name']}.json")
        key = self.key(sc)
        done, _ = self.stamps.check(sc["name"], key)
        if done and os.path.isfile(path):
            with open(path) as fh:
                return json.load(fh)
        if self._species is None:
            common.say(f"reading GTDB r{self.gtdb['release']} metadata: {self.gtdb['folder']}")
            self._species = sources.gtdb_species(self.gtdb)
        habitat = sources.prokaryote_pool(self._species, sc["habitat"], sc["habitat_boost"])
        habitat = [p for p in habitat if p["habitat"]]
        taken = {p["name"] for p in habitat}
        # the padding where the habitat holds too few: species of no gut (or human) genome, in random order later
        exclude = design.GUT_REGEX if sc["name"] != "gut" else ""
        padding = [p for p in sources.prokaryote_pool(self._species, sc["habitat"], "", exclude)
                   if p["name"] not in taken]
        pool = dict(prokaryotes=habitat, padding=padding, eukaryotes=[])
        if sc["protists"] + sc["fungi"] > 0:
            s = self.settings
            pool["eukaryotes"] = sources.eukaryote_pool(
                self.eukore, set(s["fungi_groups"].split(",")), set(s["excluded_groups"].split(",")),
                s["euk_records"])
        os.makedirs(self.folder, exist_ok=True)
        with open(path + ".tmp", "w") as fh:
            json.dump(pool, fh)
        os.replace(path + ".tmp", path)
        self.stamps.mark(sc["name"], key)
        common.say(f"pool {sc['name']}: {len(habitat)} habitat prokaryote species, {len(padding)} for padding, "
                   f"{len(pool['eukaryotes'])} eukaryote species")
        return pool


# species and templates --------------------------------------------------------------------------------------------
def choose(conf, settings, sc, pool, rng):
    """The community's species and their templates -> (species list, templates {id: dict}, notes)."""
    pcr = sources.Pcr(sc["forward_primer"], sc["reverse_primer"], settings["max_primer_mismatches"],
                      max(sc["min_amplicon"], settings["read_length"] + 1), sc["max_amplicon"])
    notes = []
    species, templates = [], {}

    def add(sp, kind, group, domain, lineage, products):
        species.append(dict(name=sp, kind=kind, group=group, domain=domain, lineage=lineage, core=False,
                            templates=[]))
        for source, product in products:
            tid = f"T{len(templates) + 1:06d}"
            templates[tid] = dict(id=tid, species=sp, kind=kind, group=group, domain=domain, source=source, **product)
            species[-1]["templates"].append(tid)

    # prokaryotes: the most typical pool_factor x need of the habitat, in random order; padding after them
    need = sc["prokaryotes"]
    if need:
        habitat = pool["prokaryotes"]
        top = habitat[:max(need, int(need * sc["pool_factor"]))]
        order = rng.sample(top, len(top))
        rest = habitat[len(top):]
        order += rng.sample(rest, len(rest))
        if len(habitat) < need * 1.2 and sc["name"] != "gut":
            pad = pool["padding"]
            order += rng.sample(pad, min(len(pad), 2 * (need - len(habitat)) + need // 5 + 100))
            notes.append(f"{len(habitat)} habitat species for {need}: padded with GTDB species of no gut genome")
        # cross-talk and contaminants: foreign species (none from the habitat, none of the community's candidates)
        drawn = {p["name"] for p in order}
        foreign = [p for p in pool["padding"] if p["name"] not in drawn]
        foreign = rng.sample(foreign, min(len(foreign), 4 * settings["contaminant_species"])) \
            if settings["contaminant_share"] > 0 else []
        genomes = {p["genome"] for p in order + foreign}
        common.say(f"  reading the 16S copies of {len(genomes)} genomes")
        copies = sources.ssu_copies(sources.gtdb_paths(conf)["ssu"], genomes)
        failed = got = 0
        score = {}
        for p in order:
            if got >= need:
                break
            products = [(cid, prod) for cid, seq in copies.get(p["genome"], [])
                        for prod in [pcr.amplify(seq)] if prod]
            if not products:
                failed += 1
                continue
            add(p["name"], "prokaryote", p["domain"], p["domain"], p["lineage"], products)
            score[p["name"]] = p["score"]
            got += 1
        notes.append(f"prokaryotes: {got} of {need} wanted ({failed} drawn species did not amplify)")
        # the core: the most typical species taken
        for sp in sorted((s for s in species if s["kind"] == "prokaryote"),
                         key=lambda s: (-score[s["name"]], s["name"]))[:sc["core_species"]]:
            sp["core"] = True
        taken = {s["name"] for s in species}
        cont = 0
        for p in foreign:
            if cont >= settings["contaminant_species"]:
                break
            products = [(cid, prod) for cid, seq in copies.get(p["genome"], [])
                        for prod in [pcr.amplify(seq)] if prod]
            if not products or p["name"] in taken:
                continue
            add(p["name"], "contaminant", "contaminant", p["domain"], p["lineage"], products)
            species[-1].update(prevalence=1.0, log_abundance=rng.gauss(0.0, settings["contaminant_sigma"]))
            cont += 1
        if foreign:
            notes.append(f"contaminants: {cont} foreign species, {settings['contaminant_share']:.2%} of every "
                         f"sample's reads")
    # eukaryotes: Eukore's protists and fungi, each kind in random order; every candidate's 18S read in one pass
    euk_need = [(kind, need) for kind, need in (("protist", sc["protists"]), ("fungi", sc["fungi"])) if need]
    if euk_need:
        orders = {}
        for kind, _ in euk_need:
            cand = [e for e in pool["eukaryotes"] if e["kind"] == kind]
            orders[kind] = rng.sample(cand, len(cand))
        wanted = {r[0]: (r[1], r[2]) for order in orders.values() for e in order for r in e["records"]}
        common.say(f"  reading the 18S of {len(wanted)} Eukore records")
        seqs = sources.eukore_18s(conf.eukore(), wanted)
        for kind, need in euk_need:
            failed = got = 0
            for e in orders[kind]:
                if got >= need:
                    break
                products = [(rec, prod) for rec, _, _ in e["records"] if rec in seqs
                            for prod in [pcr.amplify(seqs[rec])] if prod]
                if not products:
                    failed += 1
                    continue
                add(e["name"], kind, e["group"], "Eukaryota", e["lineage"], products)
                got += 1
            notes.append(f"{kind}: {got} of {need} wanted ({failed} drawn species did not amplify)")
    species.sort(key=lambda s: s["name"])
    return species, templates, notes


# one sample -------------------------------------------------------------------------------------------------------
def _init_worker(templates):
    TEMPLATES.clear()
    TEMPLATES.update(templates)


def _gzip_to(src, dst):
    pigz = shutil.which("pigz")
    if pigz:
        with open(dst, "wb") as out:
            subprocess.run([pigz, "-c", "-p", "1", src], stdout=out, check=True)
    else:
        with open(src, "rb") as fin, common.open_text(dst, "wb") as fout:
            shutil.copyfileobj(fin, fout, 1 << 20)
    os.remove(src)


def simulate_sample(job):
    """One sample's reads (ART) and, for a clean twin, its perfect reads -> what the truth needs of it."""
    s = job["settings"]
    rng = community.new_rng(job["seed"])
    ids = [t for t, _ in job["weights"]]
    weights = [w for _, w in job["weights"]]
    total = sum(weights)
    depth = job["depth"]
    contaminants = job.get("contaminants", [])  # [(templates, the species' weight)]
    n_cont = int(round(depth * s["contaminant_share"])) if contaminants else 0
    n_chim = int(round(depth * s["chimera_rate"]))
    counts = community.multinomial(rng, ids, weights, depth - n_chim - n_cont)
    chimeras = community.make_chimeras(rng, n_chim, counts, TEMPLATES, s["chimera_copies"],
                                         s["chimera_hotspots"])
    n_chim = sum(ch["reads"] for ch in chimeras)
    # chimeras that could not be made (no parents sharing a k-mer): template reads instead, the depth kept
    for tid, n in community.multinomial(rng, ids, weights,
                                        depth - n_chim - n_cont - sum(counts.values())).items():
        counts[tid] = counts.get(tid, 0) + n
    w_of = {t: s["pcr_templates"] * w / total for t, w in job["weights"]}  # a template's copies entering the PCR
    if n_cont:  # cross-talk and contaminants: the pool's shares, each sample's around them; no chimeras of them
        c_ids, c_w = [], []
        for tids, w in contaminants:
            here = w * rng.lognormvariate(0.0, 0.5)
            c_ids += tids
            c_w += [here] * len(tids)
        for tid, n in community.multinomial(rng, c_ids, c_w, n_cont).items():
            counts[tid] = counts.get(tid, 0) + n
            w_of[tid] = s["pcr_templates"] * n / depth
    molecules = []  # (sequence, template, errors, kind, parents)
    error_reads = 0
    for tid in sorted(counts):
        t = TEMPLATES[tid]
        n0 = max(1, int(round(w_of[tid])))
        for seq, errors in community.pcr_reads(rng, t["insert"], counts[tid], n0, s["pcr_cycles"],
                                               s["pcr_error_rate"], s["pcr_indel_share"]):
            molecules.append((t["forward"] + seq + t["reverse"], tid, errors, "template", "-"))
            error_reads += errors > 0
    for i, ch in enumerate(chimeras):
        ch["id"] = f"C{job['sample']}_{i + 1}"
        for _ in range(ch["reads"]):
            molecules.append((ch["forward"] + ch["insert"] + ch["reverse"], ch["id"], 0, "chimera", ch["parents"]))
    rng.shuffle(molecules)
    name = job["sample"]
    tmp = job["tmp"]
    os.makedirs(tmp, exist_ok=True)
    fasta = os.path.join(tmp, f"{name}.fa")
    common.write_fasta(fasta, ((f"{name}_{k + 1}", m[0]) for k, m in enumerate(molecules)))
    if s["read_simulator"] == "art":  # else simulate_metagenomes reads every sample's FASTA at once (protal_reads)
        prefix = os.path.join(tmp, f"{name}_")
        argv = [job["art"], "-ss", s["art_profile"], "-amp", "-p", "-na", "-l", str(s["read_length"]), "-c", "1",
                "-i", fasta, "-o", prefix, "-rs", str(job["seed"] % 2147483647)] + shlex.split(s["art_options"])
        res = subprocess.run(argv, capture_output=True, text=True)
        if res.returncode != 0 or not os.path.isfile(prefix + "1.fq"):
            raise RuntimeError(f"ART failed on {name}: {' '.join(argv)}\n{res.stdout[-2000:]}{res.stderr[-2000:]}")
        _gzip_to(prefix + "1.fq", os.path.join(job["reads"], f"{name}_R1{READ_EXT['art']}"))
        _gzip_to(prefix + "2.fq", os.path.join(job["reads"], f"{name}_R2{READ_EXT['art']}"))
        os.remove(fasta)
    with common.open_text(os.path.join(job["molecules"], f"{name}.tsv.gz"), "wt") as fh:
        fh.write("read\ttemplate\tkind\tpcr_errors\tparents\n")
        for k, m in enumerate(molecules):
            fh.write(f"{name}_{k + 1}\t{m[1]}\t{m[3]}\t{m[2]}\t{m[4]}\n")
    out = dict(sample=name, counts=counts, reads=len(molecules), chimeric_reads=n_chim, error_reads=error_reads,
               chimeras=[{k: ch[k] for k in ("id", "insert", "parents", "breakpoint", "reads")} for ch in chimeras],
               fasta=fasta if s["read_simulator"] != "art" else "")
    if job.get("clean_reads"):  # the twin: its chimeric reads drawn again from the templates, no errors at all
        clean = dict(counts)
        for tid, n in community.multinomial(rng, ids, weights, depth - sum(counts.values())).items():
            clean[tid] = clean.get(tid, 0) + n
        order = [tid for tid in sorted(clean) for _ in range(clean[tid])]
        rng.shuffle(order)
        length = s["read_length"]
        qual = "I" * length
        r1 = common.open_text(os.path.join(job["clean_reads"], f"{name}_R1{READ_EXT['perfect']}"), "wt")
        r2 = common.open_text(os.path.join(job["clean_reads"], f"{name}_R2{READ_EXT['perfect']}"), "wt")
        with r1, r2:
            for k, tid in enumerate(order):
                t = TEMPLATES[tid]
                mol = t["forward"] + t["insert"] + t["reverse"]
                r1.write(f"@{name}_{k + 1}/1\n{mol[:length]}\n+\n{qual[:len(mol[:length])]}\n")
                rev = common.revcomp(mol)[:length]
                r2.write(f"@{name}_{k + 1}/2\n{rev}\n+\n{qual[:len(rev)]}\n")
        out["clean_counts"] = clean
    return out


# a dataset's files ------------------------------------------------------------------------------------------------
def write_truth(folder, sc, species, templates, samples, counts, chimeras, ext):
    truth = os.path.join(folder, "truth")
    os.makedirs(truth, exist_ok=True)
    reads_of = {t: sum(counts[s].get(t, 0) for s in samples) for t in templates}
    in_samples = {t: sum(1 for s in samples if counts[s].get(t, 0) > 0) for t in templates}
    common.write_tsv(os.path.join(truth, "templates.tsv"), [
        dict(template=t["id"], species=t["species"], kind=t["kind"], group=t["group"], domain=t["domain"],
             source=t["source"], amplicon_length=t["amplicon_length"], insert_length=len(t["insert"]),
             forward_mm=t["forward_mm"], reverse_mm=t["reverse_mm"], reads=reads_of[t["id"]],
             samples=in_samples[t["id"]]) for t in templates.values()])
    common.write_tsv(os.path.join(truth, "template_counts.tsv"),
                     [dict(template=t, **{s: counts[s].get(t, 0) for s in samples}) for t in templates
                      if reads_of[t] > 0], ["template"] + samples)
    common.write_fasta(os.path.join(truth, "inserts.fna"), ((t["id"], t["insert"]) for t in templates.values()))
    common.write_tsv(os.path.join(truth, "chimeras.tsv"), [
        dict(chimera=c["id"], sample=c["id"][1:].rsplit("_", 1)[0], parents=c["parents"],
             breakpoint=c["breakpoint"], reads=c["reads"], length=len(c["insert"])) for c in chimeras],
        ["chimera", "sample", "parents", "breakpoint", "reads", "length"])
    common.write_fasta(os.path.join(truth, "chimeras.fna"), ((c["id"], c["insert"]) for c in chimeras))
    sp_reads = {}
    sp_samples = {}
    for sp in species:
        sp_reads[sp["name"]] = sum(reads_of[t] for t in sp["templates"])
        sp_samples[sp["name"]] = sum(1 for s in samples if any(counts[s].get(t, 0) for t in sp["templates"]))
    common.write_tsv(os.path.join(truth, "species.tsv"), [
        dict(species=sp["name"], kind=sp["kind"], group=sp["group"], domain=sp["domain"], core=int(sp["core"]),
             prevalence_drawn=round(sp["prevalence"], 4), log_abundance=round(sp["log_abundance"], 4),
             templates=len(sp["templates"]), reads=sp_reads[sp["name"]], samples=sp_samples[sp["name"]],
             lineage=sp["lineage"]) for sp in species])
    with open(os.path.join(folder, "map.txt"), "w") as fh:
        fh.write("#SampleID\tfastqFile\tForwardPrimer\tReversePrimer\n")
        for s in samples:
            fh.write(f"{s}\t{s}_R1{ext},{s}_R2{ext}\t{sc['forward_primer']}\t{sc['reverse_primer']}\n")
    members = [sp for sp in species if sp["kind"] != "contaminant"]
    detected = [sp for sp in members if sp_reads[sp["name"]] > 0]
    return dict(species=len(members), species_with_reads=len(detected),
                species_under_10_reads=sum(1 for sp in detected if sp_reads[sp["name"]] < 10),
                templates=len(templates), templates_with_reads=sum(1 for t in reads_of if reads_of[t] > 0),
                species_per_sample=round(sum(sp_samples[sp["name"]] for sp in members) / len(samples), 1),
                species_in_under_20pct=sum(1 for sp in detected if sp_samples[sp["name"]] < 0.2 * len(samples)),
                contaminant_species=len(species) - len(members),
                contaminant_reads=sum(sp_reads[sp["name"]] for sp in species if sp["kind"] == "contaminant"))


def make_unit(conf, settings, sc_name, rep, with_clean, pools, threads, keys):
    sc = design.scenario(conf, sc_name)
    name = design.dataset_name(sc_name, rep)
    names = [name] + ([design.dataset_name(sc_name, rep, True)] if with_clean else [])
    base = conf.datasets_dir()
    work = {n: os.path.join(base, n + ".tmp") for n in names}
    for n in names:
        if os.path.isdir(work[n]):  # a replicate's earlier try that did not finish
            common.remove_tree(work[n], base)
        os.makedirs(os.path.join(work[n], "reads"))
        os.makedirs(os.path.join(work[n], "truth", "molecules"), exist_ok=True)
    start = time.time()
    common.say(f"{name}: {sc['description']}")
    rng = community.new_rng(design.seed_of(settings["seed"], sc_name, rep, "community"))
    species, templates, notes = choose(conf, settings, sc, pools.get(sc), rng)
    for note in notes:
        common.say("  " + note)
    members = [sp for sp in species if sp["kind"] != "contaminant"]
    community.draw_community(rng, members, sc)
    contaminants = [(sp["templates"], math.exp(sp["log_abundance"])) for sp in species if sp["kind"] == "contaminant"]
    depths = community.sample_depths(rng, sc)
    templates_of = {sp["name"]: sp["templates"] for sp in members}
    width = max(2, len(str(sc["samples"])))
    samples = [f"S{i + 1:0{width}d}" for i in range(sc["samples"])]
    tmp = os.path.join(conf.scratch_dir(), f"lotus3_bench_{name}")
    tool, tool_version = reads_tool(conf, settings)
    jobs = [dict(sample=s, depth=depths[i], seed=design.seed_of(settings["seed"], sc_name, rep, "sample", i),
                 weights=community.template_weights(members, templates_of, i), contaminants=contaminants,
                 settings=settings, art=tool, tmp=tmp,
                 reads=os.path.join(work[name], "reads"),
                 molecules=os.path.join(work[name], "truth", "molecules"),
                 clean_reads=os.path.join(work[names[1]], "reads") if with_clean else "")
            for i, s in enumerate(samples)]
    results = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(threads, len(jobs)), initializer=_init_worker,
                                                initargs=(templates,)) as pool:
        for res in pool.map(simulate_sample, jobs):
            results[res["sample"]] = res
    if settings["read_simulator"] == "protal":  # the molecules' reads, every sample at once on all threads
        protal_reads(tool, settings, samples, {s: results[s]["fasta"] for s in samples},
                     os.path.join(work[name], "reads"), design.seed_of(settings["seed"], sc_name, rep, "reads"),
                     threads, os.path.join(work[name], "reads.log"))
    shutil.rmtree(tmp, ignore_errors=True)
    chimeras = [c for s in samples for c in results[s]["chimeras"]]
    stats = write_truth(work[name], sc, species, templates, samples, {s: results[s]["counts"] for s in samples},
                        chimeras, READ_EXT[settings["read_simulator"]])
    reads = sum(results[s]["reads"] for s in samples)
    stats.update(reads=reads, chimeric_reads=sum(results[s]["chimeric_reads"] for s in samples),
                 reads_with_pcr_errors=sum(results[s]["error_reads"] for s in samples),
                 distinct_chimeras=len(chimeras))
    meta = dict(name=name, scenario=sc_name, replicate=rep, clean=False, samples=samples, settings=settings,
                scenario_settings=sc, notes=notes, stats=stats, reads_tool=tool_version,
                seconds=round(time.time() - start))
    datasets = [(name, meta)]
    if with_clean:
        cname = names[1]
        cstats = write_truth(work[cname], sc, species, templates, samples,
                             {s: results[s]["clean_counts"] for s in samples}, [], READ_EXT["perfect"])
        cstats.update(reads=reads, chimeric_reads=0, reads_with_pcr_errors=0, distinct_chimeras=0)
        datasets.append((cname, dict(meta, name=cname, clean=True, stats=cstats, twin_of=name)))
    stamps = common.Stamps(base)
    for n, m in datasets:
        with open(os.path.join(work[n], "dataset.json"), "w") as fh:
            json.dump(m, fh, indent=1)
        final = os.path.join(base, n)
        if os.path.isdir(final):
            common.remove_tree(final, base)
        os.replace(work[n], final)
        stamps.mark(n, keys[n], stats=m["stats"])
        s = m["stats"]
        common.say(f"{n}: {s['species_with_reads']} species with reads ({s['species_under_10_reads']} under 10 "
                   f"reads), {s['species_per_sample']} per sample, {s['templates_with_reads']} templates, "
                   f"{s['reads']} read pairs, {s['chimeric_reads']} chimeric, {s['reads_with_pcr_errors']} with PCR "
                   f"errors ({round(time.time() - start)} s)")


def unit_keys(conf, settings, sc_name, rep, with_clean, reads_version):
    sc = design.scenario(conf, sc_name)
    gtdb = sources.gtdb_paths(conf)
    key = dict(version=design.DESIGN_VERSION, scenario=sc, settings=settings, replicate=rep, reads=reads_version,
               gtdb=[common.file_id(gtdb[k]) for k in ("bac", "ar", "ssu")])
    if sc["protists"] + sc["fungi"] > 0:
        package = conf.eukore()
        key["eukore"] = [common.file_id(os.path.join(package, f)) for f in ("species.tsv", "rrna/records.tsv",
                                                                             "rrna/records.fna.gz")]
    out = {design.dataset_name(sc_name, rep): dict(key, clean=False)}
    if with_clean:
        out[design.dataset_name(sc_name, rep, True)] = dict(key, clean=True)
    return out


def model_only(conf):
    """The community model with stand-in species: species per sample, and the shares of species under 10 reads
    and in under 20% of the samples, per scenario (to set [gut]/[soil]'s sigmas and prevalences)."""
    settings = design.settings(conf)
    for name, rep, _ in design.units(conf):
        if rep != 1:
            continue
        sc = design.scenario(conf, name)
        rng = community.new_rng(design.seed_of(settings["seed"], name, rep, "model"))
        n = sc["prokaryotes"] + sc["protists"] + sc["fungi"]
        species = [dict(name=f"sp{i}", core=i < sc["core_species"],
                        kind="prokaryote" if i < sc["prokaryotes"] else "eukaryote") for i in range(n)]
        community.draw_community(rng, species, sc)
        depths = community.sample_depths(rng, sc)
        names = [sp["name"] for sp in species]
        total = dict.fromkeys(names, 0)
        held = dict.fromkeys(names, 0)
        for i, depth in enumerate(depths):
            w = [sp["abundance"].get(i, 0.0) * (1 if sp["kind"] == "eukaryote" else 2.5) for sp in species]
            for sp_name, c in community.multinomial(rng, names, w, depth).items():
                total[sp_name] += c
                held[sp_name] += 1
        seen = [x for x in names if total[x] > 0]
        common.say(f"{name}: {len(seen)} of {n} species get reads; {sum(held.values()) / len(depths):.0f} per "
                   f"sample; under 10 reads: {sum(1 for x in seen if total[x] < 10) / len(seen):.0%}; in under 20% "
                   f"of samples: {sum(1 for x in seen if held[x] < 0.2 * len(depths)) / len(seen):.0%}")


# depth series ------------------------------------------------------------------------------------------------------
def thin_sample(job):
    """One sample's read pairs kept with probability `share`, each by a digest of the seed and its molecule (the
    read's name before '-' or '/'), so that every depth keeps a subset of the deeper ones' reads. -> (sample, kept
    molecules)"""
    limit = int(job["share"] * 0xFFFFFFFF)
    salt = f"{job['seed']}:".encode()
    kept = set()
    with common.open_text(job["in"][0]) as f1, common.open_text(job["in"][1]) as f2, \
            common.open_text(job["out"][0], "wt") as o1, common.open_text(job["out"][1], "wt") as o2:
        while True:
            head = f1.readline()
            if not head:
                break
            rec1 = head + f1.readline() + f1.readline() + f1.readline()
            rec2 = f2.readline() + f2.readline() + f2.readline() + f2.readline()
            molecule = head[1:].split(None, 1)[0].split("-", 1)[0].split("/", 1)[0]
            if zlib.crc32(salt + molecule.encode()) <= limit:
                o1.write(rec1)
                o2.write(rec2)
                kept.add(molecule)
    return job["sample"], kept


def derive_depth(conf, parent, depth, key, threads):
    """<parent>_d<depth>: the parent's samples thinned read by read to a mean of `depth` read pairs (the same share of
    each, so their spread stays), the truth recounted from the molecules of the reads kept."""
    base = conf.datasets_dir()
    src = os.path.join(base, parent)
    meta = json.load(open(os.path.join(src, "dataset.json")))
    name = f"{parent}_d{depth}"
    work = os.path.join(base, name + ".tmp")
    if os.path.isdir(work):
        common.remove_tree(work, base)
    os.makedirs(os.path.join(work, "reads"))
    os.makedirs(os.path.join(work, "truth"))
    share = min(1.0, depth / meta["scenario_settings"]["pairs"])
    ext = READ_EXT[meta["settings"]["read_simulator"]]
    samples = meta["samples"]
    jobs = [dict(sample=s, share=share, seed=design.seed_of(meta["settings"]["seed"], name),
                 **{"in": [os.path.join(src, "reads", f"{s}_R{k}{ext}") for k in (1, 2)],
                    "out": [os.path.join(work, "reads", f"{s}_R{k}{ext}") for k in (1, 2)]}) for s in samples]
    kept = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(threads, len(jobs))) as pool:
        for sample, molecules in pool.map(thin_sample, jobs):
            kept[sample] = molecules
    counts = {s: {} for s in samples}  # template or chimera -> reads kept
    for s in samples:
        for row in common.iter_tsv(os.path.join(src, "truth", "molecules", f"{s}.tsv.gz"), {"read", "template"}):
            if row["read"] in kept[s]:
                counts[s][row["template"]] = counts[s].get(row["template"], 0) + 1
    truth, out = os.path.join(src, "truth"), os.path.join(work, "truth")
    reads_of = {}
    for s in samples:
        for t, n in counts[s].items():
            reads_of[t] = reads_of.get(t, 0) + n
    held = {t: sum(1 for s in samples if counts[s].get(t, 0)) for t in reads_of}
    templates = common.read_tsv(os.path.join(truth, "templates.tsv"))
    for row in templates:
        row.update(reads=reads_of.get(row["template"], 0), samples=held.get(row["template"], 0))
    common.write_tsv(os.path.join(out, "templates.tsv"), templates)
    common.write_tsv(os.path.join(out, "template_counts.tsv"),
                     [dict(template=r["template"], **{s: counts[s].get(r["template"], 0) for s in samples})
                      for r in templates if r["reads"]], ["template"] + samples)
    chimeras = [dict(r, reads=reads_of[r["chimera"]]) for r in common.read_tsv(os.path.join(truth, "chimeras.tsv"))
                if reads_of.get(r["chimera"])]
    common.write_tsv(os.path.join(out, "chimeras.tsv"), chimeras,
                     ["chimera", "sample", "parents", "breakpoint", "reads", "length"])
    wanted = {r["chimera"] for r in chimeras}
    common.write_fasta(os.path.join(out, "chimeras.fna"), common.read_fasta(os.path.join(truth, "chimeras.fna"),
                                                                            wanted=wanted))
    shutil.copy(os.path.join(truth, "inserts.fna"), os.path.join(out, "inserts.fna"))
    shutil.copy(os.path.join(src, "map.txt"), os.path.join(work, "map.txt"))
    of_species = {}
    for r in templates:
        of_species.setdefault(r["species"], []).append(r["template"])
    species = common.read_tsv(os.path.join(truth, "species.tsv"))
    for r in species:
        tids = of_species.get(r["species"], [])
        r.update(reads=sum(reads_of.get(t, 0) for t in tids),
                 samples=sum(1 for s in samples if any(counts[s].get(t, 0) for t in tids)))
    common.write_tsv(os.path.join(out, "species.tsv"), species)
    pairs = sum(len(kept[s]) for s in samples)
    stats = dict(reads=pairs, species_with_reads=sum(1 for r in species if r["reads"]),
                 templates_with_reads=sum(1 for r in templates if r["reads"]),
                 chimeric_reads=sum(r["reads"] for r in chimeras), distinct_chimeras=len(chimeras))
    meta = dict(meta, name=name, parent=parent, depth=depth, stats=stats)
    with open(os.path.join(work, "dataset.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    final = os.path.join(base, name)
    if os.path.isdir(final):
        common.remove_tree(final, base)
    os.replace(work, final)
    common.Stamps(base).mark(name, key, stats=stats)
    common.say(f"{name}: {pairs} read pairs ({share:.3f} of {parent}), {stats['species_with_reads']} species and "
               f"{stats['templates_with_reads']} templates with reads, {stats['chimeric_reads']} chimeric")


def depth_jobs(conf, settings, stamps, only, chunk):
    """The depth series' datasets that are due -> [(parent, depth, key)], after their parents."""
    depths = [int(float(x)) for x in str(settings["depths"]).split(",") if x.strip()]
    reps = {int(x) for x in str(settings["depth_replicates"]).split(",") if x.strip()}
    out = []
    for sc_name, rep, _ in design.units(conf):
        parent = design.dataset_name(sc_name, rep)
        if rep not in reps or not common.selected(parent, only) or not common.in_chunk(parent, chunk):
            continue
        for depth in depths:
            name = f"{parent}_d{depth}"
            parent_stamp = stamps.get(parent)
            key = dict(version=design.DESIGN_VERSION, depth=depth,
                       parent=common.digest(parent_stamp["key"]) if parent_stamp else "")
            done, why = stamps.check(name, key)
            if not done:
                out.append((parent, depth, key))
                common.say(f"due {name}: {why}")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_common_options(parser)
    parser.add_argument("--model_only", action="store_true", help="the community model's numbers alone")
    args = parser.parse_args()
    conf = common.conf_from(args)
    if args.model_only:
        model_only(conf)
        return 0
    settings = design.settings(conf)
    _, reads_version = reads_tool(conf, settings, required=False)  # in the keys: a node without it finds all due
    stamps = common.Stamps(conf.datasets_dir())
    due = []
    for sc_name, rep, with_clean in design.units(conf):
        keys = unit_keys(conf, settings, sc_name, rep, with_clean, reads_version)
        unit = design.dataset_name(sc_name, rep)
        if not common.selected(unit, args.only) or not common.in_chunk(unit, args.chunk):
            continue
        whys = [(n, stamps.check(n, k)) for n, k in keys.items()]
        if args.force or any(not d for _, (d, _) in whys):
            due.append((sc_name, rep, with_clean, keys))
            for n, (d, why) in whys:
                common.say(f"due {n}: {'forced' if args.force else why}" if not d or args.force else f"done {n}")
    if args.check:
        return common.CHECK_DUE if due or depth_jobs(conf, settings, stamps, args.only, args.chunk) else 0
    os.makedirs(conf.datasets_dir(), exist_ok=True)
    pools = Pools(conf, settings)
    failed = []
    for sc_name, rep, with_clean, keys in due:
        try:
            make_unit(conf, settings, sc_name, rep, with_clean, pools, conf.threads(args.threads), keys)
        except (Exception, SystemExit) as e:  # one replicate failing leaves the others to be made
            common.say(f"FAILED {design.dataset_name(sc_name, rep)}: {e}")
            failed.append(design.dataset_name(sc_name, rep))
    for parent, depth, key in depth_jobs(conf, settings, stamps, args.only, args.chunk):  # after their parents
        if parent in failed:
            continue
        try:
            derive_depth(conf, parent, depth, key, conf.threads(args.threads))
        except (Exception, SystemExit) as e:
            common.say(f"FAILED {parent}_d{depth}: {e}")
            failed.append(f"{parent}_d{depth}")
    if failed:
        common.say(f"simulate summary: FAILED {', '.join(failed)}")
        return 1
    common.say("simulate summary: all done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
