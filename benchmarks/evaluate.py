"""Score lotus3's OTUs against the simulated truth: one-to-one F1, and why each error happened.

    python3 benchmarks/evaluate.py            # score every finished run that is due, then write the tables
    python3 benchmarks/evaluate.py --check    # what is due (exit status 3 if anything)

Truth: the templates (16S copies, 18S records) with at least one read in the dataset, their inserts (between the
primers) clustered at [score] otu_identity (default 0.97; vsearch --cluster_size, by read count): a truth OTU. Species
whose amplicons share a truth OTU count as one unit; species recall is given beside it.

Matching: each sequence of lotus3's OTU.fna against every truth insert and every simulated chimera (vsearch
--usearch_global, --iddef 2: terminal gaps not counted, so that a representative of unmerged pairs, which is its R1,
matches the whole insert; query coverage at least 90%). A lotus3 OTU and a truth OTU match where the OTU is at least
otu_identity like any member; matches are assigned one to one, best identity first, where identities of 99% and more
count as equal and the larger OTU wins (a large OTU whose representative holds a few errors keeps its truth OTU against
a small exact copy). Assigned pairs are true positives, lotus3 OTUs left over false positives, truth OTUs left over
false negatives.

Cross-talk and contaminant templates (simulate.py's contaminant_share) are no truth. Every false positive gets a
cause, in this order: contaminant (at least otu_identity like a cross-talk or contaminant template, and closer to it
than to any other), chimera (closer to a simulated chimera than to any template, and at
least otu_identity like it; checked first, as a chimera of close relatives is near a parent's truth OTU), variant (99%
or more like a template whose truth OTU another lotus3 OTU holds: a real copy split off, as where lotus3's 200-base
clustering window separates a genome's 16S copies that the whole insert keeps together), split (the same at
otu_identity to 99%: an error variant split off), noise (90% or more like a template) or unexplained. Every false
negative: absorbed (a lotus3 OTU is at least otu_identity like it but holds another truth OTU) or missed.

Beside the OTU F1: an exact-sequence F1 (units: distinct inserts; a match: 100% identity over the whole OTU), the
per-sample presence F1 of the matched pairs (OTU.txt against the truth's reads per sample), species recall, the share
of reads in false OTUs, recall by a truth OTU's reads, by its samples, by group (Bacteria, Archaea, protists, fungi),
and by novelty: its best identity to lotus3's reference chimera database (UCHIME_REFDB of lOTUs.cfg), where a truth
sequence in that database makes reference-based steps look better than on real data.

Writes <eval_dir>/runs/<dataset>/<run>/ (otus.tsv, truth_otus.tsv, score.json) and the tables <eval_dir>/scores.tsv
(one row per run), summary.tsv (mean and SD over replicates), recall_by_reads.tsv, recall_by_samples.tsv,
by_group.tsv, recall_by_novelty.tsv, and failed_runs.tsv.
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys

import common
import run_lotus

SCORE_VERSION = 3  # raise when a change alters a score (2: chimera before split, near-exact ties, variant; 3: contaminants)
CONTAMINANT = "CONTAMINANT_"  # the prefix of cross-talk and contaminant templates in the search database
NEAR_EXACT = 99.0  # identity at which a representative counts as the template itself (errors in a few bases)
READ_BINS = [(1, 1, "1"), (2, 9, "2-9"), (10, 99, "10-99"), (100, 999, "100-999"), (1000, None, ">=1000")]
SAMPLE_BINS = [(1, 1, "1"), (2, 3, "2-3"), (4, 10, "4-10"), (11, None, ">=11")]
MIN_QCOV = 90.0


def vsearch_version(vsearch):
    res = subprocess.run([vsearch, "--version"], capture_output=True, text=True)
    m = re.search(r"vsearch v([\w.]+)", res.stdout + res.stderr)
    return m.group(1) if m else "unknown"


def run_vsearch(vsearch, args, log):
    res = subprocess.run([vsearch] + args, capture_output=True, text=True)
    with open(log, "a") as fh:
        fh.write("$ vsearch " + " ".join(args) + "\n" + res.stderr[-5000:] + "\n")
    if res.returncode != 0:
        raise RuntimeError(f"vsearch failed ({log}): {res.stderr[-1000:]}")


def label(text):
    return text.split(";", 1)[0]


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def read_bin(n):
    return next(name for lo, hi, name in READ_BINS if n >= lo and (hi is None or n <= hi))


def sample_bin(n):
    return next(name for lo, hi, name in SAMPLE_BINS if n >= lo and (hi is None or n <= hi))


def novelty_bin(identity):
    if identity is None:
        return "no ref"
    return ">=99%" if identity >= 99.0 else "97-99%" if identity >= 97.0 else "<97%"


def lotus_ref_db(conf):
    """lotus3's reference chimera database (UCHIME_REFDB of its lOTUs.cfg), or ""."""
    binary = conf.lotus3()
    cfg = conf.get("lotus3", "config") or os.path.join(os.path.dirname(binary), "lOTUs.cfg")
    try:
        with open(cfg) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) >= 2 and parts[0] == "UCHIME_REFDB":
                    path = parts[1]
                    if not os.path.isabs(path):
                        path = os.path.join(os.path.dirname(binary), path)
                    return os.path.normpath(path) if os.path.isfile(path) else ""
    except OSError:
        pass
    return ""


# truth ------------------------------------------------------------------------------------------------------------
class Truth:
    """A dataset's truth OTUs (cached in <eval_dir>/truth/<dataset>/)."""

    def __init__(self, folder, cache, vsearch, threads, identity, ref_db):
        self.folder = folder
        truth = os.path.join(folder, "truth")
        self.samples = load_json(os.path.join(folder, "dataset.json"))["samples"]
        self.templates = {r["template"]: r for r in common.read_tsv(os.path.join(truth, "templates.tsv"))}
        counts = {r["template"]: {s: int(r[s]) for s in self.samples}
                  for r in common.read_tsv(os.path.join(truth, "template_counts.tsv"))}
        # cross-talk and contaminants are no truth: an OTU of theirs is a false one (cause contaminant)
        self.counts = {t: c for t, c in counts.items() if self.templates[t].get("kind") != "contaminant"}
        all_inserts = dict(common.read_fasta(os.path.join(truth, "inserts.fna"), wanted=set(counts)))
        self.contaminants = {t: s for t, s in all_inserts.items() if t not in self.counts}
        inserts = {t: s for t, s in all_inserts.items() if t in self.counts}
        self.inserts = inserts
        os.makedirs(cache, exist_ok=True)
        log = os.path.join(cache, "vsearch.log")
        sized = os.path.join(cache, "inserts_sized.fna")
        common.write_fasta(sized, ((f"{t};size={sum(self.counts[t].values())}", inserts[t])
                                   for t in sorted(self.counts)))
        uc = os.path.join(cache, "clusters.uc")
        centroids = os.path.join(cache, "centroids.fna")
        run_vsearch(vsearch, ["--cluster_size", sized, "--id", str(identity), "--sizein", "--qmask", "none",
                              "--uc", uc, "--centroids", centroids, "--threads", str(threads)], log)
        self.otu_of = {}
        with open(uc) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] == "S":
                    self.otu_of[label(f[8])] = label(f[8])
                elif f[0] == "H":
                    self.otu_of[label(f[8])] = label(f[9])
        self.otus = {}
        for t, otu in self.otu_of.items():
            o = self.otus.setdefault(otu, dict(members=[], counts=dict.fromkeys(self.samples, 0)))
            o["members"].append(t)
            for s, n in self.counts[t].items():
                o["counts"][s] += n
        for otu, o in self.otus.items():
            o["reads"] = sum(o["counts"].values())
            o["samples"] = sum(1 for n in o["counts"].values() if n > 0)
            top = max(o["members"], key=lambda t: (sum(self.counts[t].values()), t))
            row = self.templates[top]
            o["group"] = row["group"] if row["kind"] == "prokaryote" else row["kind"]
            o["species"] = sorted({self.templates[t]["species"] for t in o["members"]})
            o["novelty"] = None
        if ref_db:  # each truth OTU's best identity to lotus3's reference chimera database
            hits = os.path.join(cache, "refdb_hits.tsv")
            run_vsearch(vsearch, ["--usearch_global", centroids, "--db", ref_db, "--id", "0.7", "--iddef", "2",
                                  "--maxaccepts", "16", "--maxrejects", "256", "--strand", "both", "--qmask", "none",
                                  "--dbmask", "none", "--threads", str(threads), "--userout", hits,
                                  "--userfields", "query+target+id2"], log)
            with open(hits) as fh:
                for line in fh:
                    q, _, ident = line.rstrip("\n").split("\t")
                    o = self.otus.get(label(q))
                    if o is not None:
                        o["novelty"] = max(o["novelty"] or 0.0, float(ident))
        # exact units: distinct inserts
        self.unit_of = {}
        by_seq = {}
        for t in sorted(self.counts):
            self.unit_of[t] = by_seq.setdefault(inserts[t], t)
        self.chimeras = os.path.join(truth, "chimeras.fna")


# one run ----------------------------------------------------------------------------------------------------------
def read_otu_table(path):
    with open(path) as fh:
        samples = fh.readline().rstrip("\n").split("\t")[1:]
        table = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 1:
                table[f[0]] = {s: float(x) for s, x in zip(samples, f[1:])}
    return samples, table


def greedy(edges):
    """One-to-one assignment, best first: edges [(score..., a, b)] sorted -> {a: b}."""
    taken_a, taken_b, out = set(), set(), {}
    for edge in sorted(edges):
        a, b = edge[-2], edge[-1]
        if a not in taken_a and b not in taken_b:
            out[a] = b
            taken_a.add(a)
            taken_b.add(b)
    return out


def f1(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    return p, r, (2 * p * r / (p + r) if p + r else 0.0)


def score_run(truth, run_dir, work, vsearch, threads, identity):
    otu_fa = os.path.join(run_dir, "OTU.fna")
    otus = dict(common.read_fasta(otu_fa))
    otu_ids = list(otus)
    _, table = read_otu_table(os.path.join(run_dir, "OTU.txt"))
    os.makedirs(work, exist_ok=True)
    log = os.path.join(work, "vsearch.log")
    if os.path.exists(log):
        os.remove(log)
    db = os.path.join(work, "truth_and_chimeras.fna")
    records = [(t, truth.inserts[t]) for t in sorted(truth.counts)]
    if os.path.isfile(truth.chimeras):
        records += [(n, s) for n, s in common.read_fasta(truth.chimeras)]
    records += [(CONTAMINANT + t, s) for t, s in sorted(truth.contaminants.items())]
    common.write_fasta(db, records)
    query = os.path.join(work, "otus.fna")
    common.write_fasta(query, ((o, otus[o]) for o in otu_ids))
    hits = os.path.join(work, "hits.tsv")
    run_vsearch(vsearch, ["--usearch_global", query, "--db", db, "--id", "0.8", "--iddef", "2", "--maxaccepts", "64",
                          "--maxrejects", "512", "--maxhits", "64", "--strand", "both", "--qmask", "none",
                          "--dbmask", "none", "--threads", str(threads), "--userout", hits,
                          "--userfields", "query+target+id2+qcov"], log)
    best = {}         # otu -> {truth otu: identity}
    best_chimera = {}
    best_contaminant = {}
    exact = {}        # otu -> exact units it holds whole
    with open(hits) as fh:
        for line in fh:
            q, t, ident, qcov = line.rstrip("\n").split("\t")
            ident, qcov = float(ident), float(qcov)
            if qcov < MIN_QCOV:
                continue
            if t in truth.otu_of:
                cell = best.setdefault(q, {})
                totu = truth.otu_of[t]
                cell[totu] = max(cell.get(totu, 0.0), ident)
                if ident >= 100.0 and qcov >= 100.0:
                    exact.setdefault(q, set()).add(truth.unit_of[t])
            elif t.startswith(CONTAMINANT):
                best_contaminant[q] = max(best_contaminant.get(q, 0.0), ident)
            else:
                best_chimera[q] = max(best_chimera.get(q, 0.0), ident)
    threshold = identity * 100.0
    reads = {o: sum(table.get(o, {}).values()) for o in otu_ids}
    near = {o: {totu for totu, ident in cell.items() if ident >= threshold} for o, cell in best.items()}
    # best identity first, but NEAR_EXACT and above count as equal and the larger OTU wins: a large OTU whose
    # representative holds a few errors keeps its truth OTU against a small exact copy
    match = greedy([(-min(ident, NEAR_EXACT), -reads.get(o, 0), -ident, -truth.otus[totu]["reads"], o, totu)
                    for o, cell in best.items() for totu, ident in cell.items() if ident >= threshold])
    matched_truth = {v: k for k, v in match.items()}
    absorbed = {totu for ts in near.values() for totu in ts}
    otu_rows = []
    causes = dict(contaminant=0, chimera=0, variant=0, split=0, noise=0, unexplained=0)
    fp_reads = 0.0
    group_fp = {}
    for o in otu_ids:
        cell = best.get(o, {})
        nearest = max(cell, key=lambda x: (cell[x], x), default="")
        bt = cell[nearest] if nearest else None
        if o in match:
            status, totu = "TP", match[o]
        else:
            totu = nearest
            if best_contaminant.get(o, 0.0) >= threshold and best_contaminant[o] > max(bt or 0.0,
                                                                                       best_chimera.get(o, 0.0)):
                status = "contaminant"  # cross-talk or a contaminant: real DNA, not the sample's
            elif best_chimera.get(o, 0.0) >= threshold and best_chimera[o] > (bt or 0.0):
                status = "chimera"  # before split: a chimera of close relatives is near a parent's truth OTU
            elif near.get(o):
                status = "variant" if bt >= NEAR_EXACT else "split"
            elif bt is not None and bt >= 90.0:
                status = "noise"
            else:
                status = "unexplained"
            causes[status] += 1
            fp_reads += reads[o]
            grp = truth.otus[totu]["group"] if totu else "unknown"
            group_fp[grp] = group_fp.get(grp, 0) + 1
        otu_rows.append(dict(otu=o, status=status, truth_otu=totu, identity=cell.get(totu, "") if totu else "",
                             best_template_identity=bt if bt is not None else "",
                             best_chimera_identity=best_chimera.get(o, ""), reads=reads[o], length=len(otus[o])))
    truth_rows = []
    for totu, t in sorted(truth.otus.items()):
        if totu in matched_truth:
            status = "TP"
        else:
            status = "absorbed" if totu in absorbed else "missed"
        truth_rows.append(dict(truth_otu=totu, status=status, otu=matched_truth.get(totu, ""), reads=t["reads"],
                               samples=t["samples"], group=t["group"], members=len(t["members"]),
                               species=",".join(t["species"]),
                               novelty=t["novelty"] if t["novelty"] is not None else ""))
    tp = len(match)
    fp = len(otu_ids) - tp
    fn = len(truth.otus) - tp
    precision, recall, f1_otu = f1(tp, fp, fn)
    # exact sequences
    units = {truth.unit_of[t] for t in truth.counts}
    unit_reads = {}
    for t in truth.counts:
        unit_reads[truth.unit_of[t]] = unit_reads.get(truth.unit_of[t], 0) + sum(truth.counts[t].values())
    ematch = greedy([(-unit_reads[u], -reads[o], o, u) for o, us in exact.items() for u in us])
    etp = len(ematch)
    _, _, f1_exact = f1(etp, len(otu_ids) - etp, len(units) - etp)
    # per-sample presence of the matched pairs, false OTUs' samples false, missed truth's samples missed
    stp = sfp = sfn = 0
    for o in otu_ids:
        counts = table.get(o, {})
        if o in match:
            tc = truth.otus[match[o]]["counts"]
            for s in truth.samples:
                have, real = counts.get(s, 0) > 0, tc[s] > 0
                stp += have and real
                sfp += have and not real
                sfn += real and not have
        else:
            sfp += sum(1 for s in truth.samples if counts.get(s, 0) > 0)
    for totu, t in truth.otus.items():
        if totu not in matched_truth:
            sfn += t["samples"]
    _, _, f1_sample = f1(stp, sfp, sfn)
    detected_species = {sp for totu in matched_truth for sp in truth.otus[totu]["species"]}
    all_species = {sp for t in truth.otus.values() for sp in t["species"]}
    total_reads = sum(reads.values())
    score = dict(truth_otus=len(truth.otus), lotus_otus=len(otu_ids), tp=tp, fp=fp, fn=fn,
                 precision=precision, recall=recall, f1=f1_otu, exact_units=len(units), exact_tp=etp,
                 f1_exact=f1_exact, f1_sample=f1_sample, species=len(all_species),
                 species_recall=len(detected_species) / len(all_species) if all_species else 0.0,
                 fp_read_share=fp_reads / total_reads if total_reads else 0.0,
                 **{f"fp_{k}": v for k, v in causes.items()},
                 fn_absorbed=sum(1 for r in truth_rows if r["status"] == "absorbed"),
                 fn_missed=sum(1 for r in truth_rows if r["status"] == "missed"),
                 group_fp=group_fp)
    common.write_tsv(os.path.join(work, "otus.tsv"), otu_rows)
    common.write_tsv(os.path.join(work, "truth_otus.tsv"), truth_rows)
    for f in (db, query, hits):
        os.remove(f)
    return score, truth_rows


def breakdowns(truth_rows, group_fp):
    """Recall by reads, samples, novelty; recall and precision by group -> {table: [rows]}."""
    out = {"recall_by_reads": {}, "recall_by_samples": {}, "recall_by_novelty": {}, "by_group": {}}
    for r in truth_rows:
        hit = r["status"] == "TP"
        for table, value in (("recall_by_reads", read_bin(r["reads"])), ("recall_by_samples",
                                                                         sample_bin(r["samples"])),
                             ("recall_by_novelty", novelty_bin(r["novelty"] if r["novelty"] != "" else None)),
                             ("by_group", r["group"])):
            cell = out[table].setdefault(value, dict(truth_otus=0, detected=0))
            cell["truth_otus"] += 1
            cell["detected"] += hit
    for grp, n in group_fp.items():
        out["by_group"].setdefault(grp, dict(truth_otus=0, detected=0))["false_otus"] = n
    rows = {}
    for table, cells in out.items():
        rows[table] = []
        for value, c in cells.items():
            row = dict(bin=value, truth_otus=c["truth_otus"], detected=c["detected"],
                       recall=c["detected"] / c["truth_otus"] if c["truth_otus"] else "")
            if table == "by_group":
                fpn = c.get("false_otus", 0)
                row.update(false_otus=fpn, precision=c["detected"] / (c["detected"] + fpn)
                           if c["detected"] + fpn else "")
            rows[table].append(row)
    return rows


# tables -----------------------------------------------------------------------------------------------------------
def mean_sd(values):
    values = [v for v in values if v != ""]
    if not values:
        return "", ""
    m = sum(values) / len(values)
    sd = math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - 1)) if len(values) > 1 else 0.0
    return m, sd


def write_tables(conf):
    base = os.path.join(conf.eval_dir(), "runs")
    rows, extra = [], {}
    for dataset in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        meta = load_json(os.path.join(conf.datasets_dir(), dataset, "dataset.json"))
        for run in sorted(os.listdir(os.path.join(base, dataset))):
            path = os.path.join(base, dataset, run, "score.json")
            if not os.path.isfile(path):
                continue
            s = load_json(path)
            timing = {}
            tpath = os.path.join(conf.results_dir(), dataset, run + ".run.json")
            if os.path.isfile(tpath):
                timing = load_json(tpath)
            row = dict(dataset=dataset, scenario=meta["scenario"], replicate=meta["replicate"],
                       clean=int(meta["clean"]), run=run)
            row.update({k: v for k, v in s["score"].items() if k != "group_fp"})
            row.update(wall_h=round(timing.get("wall_s", 0) / 3600, 3) if timing else "",
                       cpu_h=round(timing.get("cpu_s", 0) / 3600, 3) if timing else "",
                       max_rss_gb=round(timing.get("max_rss_mb", 0) / 1024, 2) if timing else "",
                       threads=timing.get("threads", ""))
            rows.append(row)
            for table, trows in s["breakdowns"].items():
                extra.setdefault(table, []).extend(dict(dataset=dataset, scenario=meta["scenario"],
                                                        clean=int(meta["clean"]), run=run, **r) for r in trows)
    out = conf.eval_dir()
    if rows:
        common.write_tsv(os.path.join(out, "scores.tsv"), rows)
        metrics = ["precision", "recall", "f1", "f1_exact", "f1_sample", "species_recall", "fp_read_share",
                   "lotus_otus", "truth_otus", "wall_h", "max_rss_gb"]
        groups = {}
        for r in rows:
            groups.setdefault((r["scenario"], r["clean"], r["run"]), []).append(r)
        summary = []
        for (scenario, clean, run), rs in sorted(groups.items()):
            row = dict(scenario=scenario, clean=clean, run=run, replicates=len(rs))
            for m in metrics:
                mean, sd = mean_sd([r[m] for r in rs])
                row[m] = mean
                row[m + "_sd"] = sd
            summary.append(row)
        common.write_tsv(os.path.join(out, "summary.tsv"), summary)
    for table, trows in extra.items():
        common.write_tsv(os.path.join(out, table + ".tsv"), trows)
    failed = []
    results = conf.results_dir()
    for dataset in sorted(os.listdir(results)) if os.path.isdir(results) else []:
        folder = os.path.join(results, dataset)
        if not os.path.isdir(folder):
            continue
        for f in sorted(os.listdir(folder)):
            if f.endswith(".failed"):
                failed.append(dict(dataset=dataset, run=f[:-len(".failed")],
                                   why=open(os.path.join(folder, f)).read().strip()))
    common.write_tsv(os.path.join(out, "failed_runs.tsv"), failed, ["dataset", "run", "why"])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_common_options(parser)
    args = parser.parse_args()
    conf = common.conf_from(args)
    identity = conf.getfloat("score", "otu_identity", 0.97)
    vsearch = conf.tool("vsearch", required=not args.check) or "vsearch"
    vversion = vsearch_version(vsearch) if os.path.exists(vsearch) else "none"
    run_stamps = common.Stamps(conf.results_dir())
    stamps = common.Stamps(conf.eval_dir())
    ref_db = lotus_ref_db(conf)
    due = []
    version = run_lotus.lotus3_version(conf)
    for job in run_lotus.plan(conf, version, args.only, args.chunk):
        run_stamp = run_stamps.get(job["label"])
        if not run_stamp or run_stamp.get("key") != job["key"]:
            continue  # not run (or not of the current lotus3 and options): nothing to score
        key = dict(version=SCORE_VERSION, identity=identity, vsearch=vversion, run=common.digest(run_stamp["key"]),
                   ref_db=common.file_id(ref_db) if ref_db else "")
        done, why = stamps.check(job["label"], key)
        if args.force or not done:
            due.append((job, key))
            common.say(f"due {job['label']}: {'forced' if args.force else why}")
    if args.check:
        return common.CHECK_DUE if due else 0
    threads = conf.threads(args.threads)
    truths = {}
    failed = []
    for job, key in due:
        try:
            if job["dataset"] not in truths:
                common.say(f"truth of {job['dataset']}")
                truths[job["dataset"]] = Truth(job["folder"], os.path.join(conf.eval_dir(), "truth", job["dataset"]),
                                               vsearch, threads, identity, ref_db)
            work = os.path.join(conf.eval_dir(), "runs", job["dataset"], job["run"])
            score, truth_rows = score_run(truths[job["dataset"]], job["out"], work, vsearch, threads, identity)
            with open(os.path.join(work, "score.json"), "w") as fh:
                json.dump(dict(score=score, breakdowns=breakdowns(truth_rows, score["group_fp"]), key=key), fh,
                          indent=1)
            stamps.mark(job["label"], key)
            common.say(f"{job['label']}: F1 {score['f1']:.3f} (precision {score['precision']:.3f}, recall "
                       f"{score['recall']:.3f}; {score['lotus_otus']} OTUs, {score['truth_otus']} true)")
        except (Exception, SystemExit) as e:
            common.say(f"FAILED scoring {job['label']}: {e}")
            failed.append(job["label"])
    rows = write_tables(conf)
    common.say(f"evaluate summary: {len(rows)} runs in {conf.eval_dir()}/scores.tsv"
               + (f"; FAILED {', '.join(failed)}" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
