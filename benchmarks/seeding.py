"""The seeding study: what lotus3's dereplication rule (-derepMin, sdm's -min_derep_copies) keeps and drops, and which
rule finds the OTUs best, by depth, diversity and PCR error.

    python3 benchmarks/seeding.py                      # every simulated dataset of bench.conf's data_dir
    python3 benchmarks/seeding.py --datasets 'gut_r1*'
    python3 benchmarks/seeding.py --real DIR --real_map MAP [--real_refs FASTA --real_mock SAMPLE]

sdm runs once per dataset as lotus3 runs it (lotus3's sdm and configs/sdm_miSeq.txt), but with -min_derep_copies 1, so
that every unique (read 1 without its primer, cut to sdm's 200 bases) and its reads per sample are kept
(derep.fas, derep.map). On those:

- composition: each unique is the template itself (exact: the start of a template's insert), a chimera (exact: a
  simulated chimera's, not a template's), an error variant (97% or more like a template), or far (less: several
  errors, a chimera with errors); its reads and uniques by its total reads and its samples. This is the rule's
  premise: are the uniques it drops noise?
- error level: of the 100 most abundant uniques, the reads one substitution away from them per read of theirs (what
  sdm could measure at run time as a run's PCR and sequencing error), and the share of reads in singletons.
- rules: the family X:1,ceil(X/2):2,ceil(3X/8):3 (X = 8 is lotus3's 8:1,4:2,3:3), and depth-scaled rules; the
  uniques a rule keeps are clustered at 97% (vsearch --cluster_size, by reads) and checked for chimeras de novo
  (vsearch --uchime_denovo, as lotus3's VSEARCH path), and the OTUs scored as evaluate.py scores lotus3's (F1).

A real run (--real) has no truth: its composition is against the mock's references (--real_refs, the reads of
sample --real_mock), and its error level is measured the same way, to set the simulation's.

Writes <eval_dir>/seeding/: composition.tsv, error_level.tsv, rules.tsv; sdm's outputs are kept in
<data_dir>/seeding/<dataset>/.
"""
import argparse
import fnmatch
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import zlib

import common
import evaluate

COUNT_BINS = [(1, 1), (2, 2), (3, 4), (5, 7), (8, 15), (16, 31), (32, 99), (100, None)]
SAMPLE_BINS = [(1, 1), (2, 2), (3, None)]
RULE_X = [2, 3, 4, 6, 8, 12, 16, 24, 32, 48]
SINGLETON_SAMPLE = 20000  # singletons classified (a random sample of them; the rest by their share)


def bin_name(value, bins):
    for lo, hi in bins:
        if value >= lo and (hi is None or value <= hi):
            return f"{lo}" if lo == hi else (f">={lo}" if hi is None else f"{lo}-{hi}")
    return "?"


def family(x):
    """lotus3's rule shape scaled: X:1, ceil(X/2):2, ceil(3X/8):3 (X = 8: 8:1,4:2,3:3)."""
    return [(x, 1), (max(1, math.ceil(x / 2)), 2), (max(1, math.ceil(3 * x / 8)), 3)]


def passes(rule, total, samples):
    return any(total >= copies and samples >= need for copies, need in rule)


def rule_text(rule):
    return ",".join(f"{c}:{s}" for c, s in rule)


# sdm ---------------------------------------------------------------------------------------------------------------
def sdm_of(conf):
    return conf.get("tools", "sdm") or os.path.join(os.path.dirname(conf.lotus3()), "bin", "sdm")


def run_sdm(conf, reads, map_file, out, threads):
    """sdm as lotus3 runs it, every unique kept: <out>/derep.fas, derep.map, demulti.log (once)."""
    if os.path.isfile(os.path.join(out, "derep.map")) and os.path.isfile(os.path.join(out, "derep.fas")):
        return
    os.makedirs(out, exist_ok=True)
    options = os.path.join(os.path.dirname(conf.lotus3()), "configs", "sdm_miSeq.txt")
    argv = [sdm_of(conf), "-i_path", reads, "-o_fna", f"{out}/demulti.1.fna,{out}/demulti.2.fna",
            "-o_fna2", f"{out}/demulti.1.add.fna,{out}/demulti.2.add.fna", "-sample_sep", "___",
            "-log", f"{out}/demulti.log", "-map", map_file, "-options", options,
            "-o_dereplicate", f"{out}/derep.fas", "-dere_size_fmt", "0", "-min_derep_copies", "1",
            "-suppressOutput", "1", "-o_qual_offset", "33", "-paired", "2", "-oneLineFastaFormat", "1",
            "-threads", str(threads)]
    res = common.timed_run(argv, os.path.join(out, "sdm.log"))
    if res["rc"] != 0 or not os.path.isfile(os.path.join(out, "derep.map")):
        raise RuntimeError(f"sdm failed (status {res['rc']}): {os.path.join(out, 'sdm.log')}")
    for f in os.listdir(out):  # the filtered reads: not needed here
        if f.startswith("demulti.") and f != "demulti.log":
            os.remove(os.path.join(out, f))
    common.say(f"  sdm: {res['wall_s']} s, {res['max_rss_mb']} MB")


def read_derep(out):
    """-> (sample names, [(name, sequence, {sample index: reads})])."""
    seqs = dict(common.read_fasta(os.path.join(out, "derep.fas"), name_of=lambda h: h.split(";", 1)[0]))
    uniques = []
    with open(os.path.join(out, "derep.map")) as fh:
        samples = [f.split(":", 1)[1] for f in fh.readline().rstrip("\n").split("\t")[1:]]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[0].split(";", 1)[0]
            counts = {}
            for cell in f[1:]:
                if cell:
                    i, n = cell.split(":")
                    counts[int(i)] = int(n)
            uniques.append((name, seqs[name], counts))
    return samples, uniques


def sdm_filtering(out):
    """sdm's rejected shares of read 1 and read 2, from demulti.log."""
    with open(os.path.join(out, "demulti.log")) as fh:
        for line in fh:
            if line.strip().startswith("Rejected:"):
                pct = re.findall(r"\(([\d.]+)%\)", line)
                return [float(x) for x in pct[:2]]
    return [None, None]


# what the uniques are ----------------------------------------------------------------------------------------------
def classify(uniques, exact, references, vsearch, threads, work, rng):
    """Each unique's class: 'template' (its sequence in `exact` as a template's), 'chimera' (as a chimera's), else by
    its best identity to `references` (vsearch, terminal gaps not counted): 'error' (97% or more), 'far'. Singletons
    beyond SINGLETON_SAMPLE are left 'unclassified' and counted by the share of those classified.
    -> {name: class}"""
    cls = {}
    rest = []
    singles = []
    for name, seq, counts in uniques:
        hit = exact.get(seq)
        if hit:
            cls[name] = hit
        elif sum(counts.values()) == 1:
            singles.append((name, seq))
        else:
            rest.append((name, seq))
    if len(singles) > SINGLETON_SAMPLE:
        keep = set(rng.sample(range(len(singles)), SINGLETON_SAMPLE))
        for i, (name, _) in enumerate(singles):
            if i not in keep:
                cls[name] = "unclassified"
        singles = [s for i, s in enumerate(singles) if i in keep]
    rest += singles
    if rest:
        os.makedirs(work, exist_ok=True)
        query = os.path.join(work, "query.fna")
        common.write_fasta(query, rest)
        hits = os.path.join(work, "hits.tsv")
        subprocess.run([vsearch, "--usearch_global", query, "--db", references, "--id", "0.5", "--iddef", "2",
                        "--maxaccepts", "8", "--maxrejects", "64", "--strand", "plus", "--qmask", "none",
                        "--dbmask", "none", "--threads", str(threads), "--userout", hits, "--userfields",
                        "query+id2", "--output_no_hits", "--quiet"], check=True)
        best = {}
        with open(hits) as fh:
            for line in fh:
                q, ident = line.rstrip("\n").split("\t")
                best[q] = max(best.get(q, 0.0), float(ident) if ident != "*" else 0.0)
        for name, _ in rest:
            cls[name] = "error" if best.get(name, 0.0) >= 97.0 else "far"
        os.remove(query)
        os.remove(hits)
    return cls


def composition_rows(label, uniques, cls, sample_filter=None):
    """Uniques and reads by class, total reads and samples (unclassified singletons spread by the classified
    singletons' shares)."""
    table = {}
    for name, _, counts in uniques:
        if sample_filter is not None:
            counts = {i: n for i, n in counts.items() if i in sample_filter}
        total = sum(counts.values())
        if not total:
            continue
        key = (bin_name(total, COUNT_BINS), bin_name(len(counts), SAMPLE_BINS), cls.get(name, "far"))
        cell = table.setdefault(key, [0, 0])
        cell[0] += 1
        cell[1] += total
    # spread unclassified singletons
    single = {k: v for k, v in table.items() if k[0] == "1" and k[2] not in ("unclassified",)}
    unclassified = table.pop(("1", "1", "unclassified"), None)
    if unclassified:
        n = sum(v[0] for v in single.values()) or 1
        for k, v in single.items():
            v[0] += round(unclassified[0] * v[0] / n)
            v[1] += round(unclassified[1] * v[1] / n)
    return [dict(dataset=label, reads_bin=k[0], samples_bin=k[1], kind=k[2], uniques=v[0], reads=v[1])
            for k, v in sorted(table.items())]


def neighbours(seq):
    for i, b in enumerate(seq):
        for alt in "ACGT":
            if alt != b:
                yield seq[:i] + alt + seq[i + 1:]


def error_level(uniques, top=100, skew=20, wide=1000):
    """The run's error level as sdm could measure it: of the `top` most abundant uniques that are no substitution
    from a more abundant one (parents: a genome's 16S copies one base apart are both parents), the reads one
    substitution away, if under 1/skew of the parent's (errors, not another copy), per read of the parent's; and the
    share of reads in singletons. Diversity, from the parents' reads alone (so the error level does not move it): the
    share of the top `top` parents' reads in their first 10 and 20 (conc10, conc20), their inverse Simpson index, and
    the reads of parents `top`+1 to `wide` per read of the top `top` (tail)."""
    by_seq = {seq: sum(c.values()) for _, seq, c in uniques}
    total = sum(by_seq.values())
    parents, taken = [], set()
    for seq, n in sorted(by_seq.items(), key=lambda kv: -kv[1]):
        if len(parents) >= wide:
            break
        if seq in taken:
            continue
        near = list(neighbours(seq))
        if any(by_seq.get(v, 0) > n for v in near):  # one substitution from a more abundant unique: its error
            continue
        parents.append((seq, n, near if len(parents) < top else None))
        taken.update(near)
    parent_reads = neighbour_reads = 0
    for seq, n, near in parents[:top]:
        parent_reads += n
        neighbour_reads += sum(by_seq.get(v, 0) for v in near if 0 < by_seq.get(v, 0) * skew < n)
    singletons = sum(n for n in by_seq.values() if n == 1)
    counts = [n for _, n, _ in parents]
    head = counts[:top]
    return dict(uniques=len(by_seq), reads=total, parents=min(top, len(parents)),
                one_substitution_per_read=neighbour_reads / max(1, parent_reads),
                singleton_read_share=singletons / max(1, total), top_reads_share=parent_reads / max(1, total),
                conc10=sum(head[:10]) / max(1, parent_reads), conc20=sum(head[:20]) / max(1, parent_reads),
                inv_simpson=parent_reads ** 2 / max(1, sum(n * n for n in head)),
                tail=sum(counts[top:]) / max(1, parent_reads), wide_parents=len(parents))


# rules -------------------------------------------------------------------------------------------------------------
def score_rule(rule, samples, uniques, truth, vsearch, threads, work):
    """The OTUs of the uniques a rule keeps (clustered at 97%, chimeras de novo out), scored against the truth."""
    os.makedirs(work, exist_ok=True)
    kept = [(name, seq, counts) for name, seq, counts in uniques
            if passes(rule, sum(counts.values()), len(counts))]
    if not kept:
        return dict(seeds=0, otus=0, tp=0, fp=0, fn=len(truth.otus), precision=0.0, recall=0.0, f1=0.0)
    seeds = os.path.join(work, "seeds.fna")
    common.write_fasta(seeds, ((f"{n};size={sum(c.values())}", s)
                               for n, s, c in sorted(kept, key=lambda u: -sum(u[2].values()))))
    centroids, uc = os.path.join(work, "centroids.fna"), os.path.join(work, "clusters.uc")
    subprocess.run([vsearch, "--cluster_size", seeds, "--id", "0.97", "--sizein", "--sizeout", "--qmask", "none",
                    "--centroids", centroids, "--uc", uc, "--threads", str(threads), "--quiet"], check=True)
    otus = os.path.join(work, "OTU.fna")
    subprocess.run([vsearch, "--uchime_denovo", centroids, "--abskew", "2", "--nonchimeras", otus, "--quiet"],
                   check=True)
    of = {}
    with open(uc) as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] in ("S", "H"):
                of[f[8].split(";", 1)[0]] = (f[8] if f[0] == "S" else f[9]).split(";", 1)[0]
    names = [n.split(";", 1)[0] for n, _ in common.read_fasta(otus)]
    common.write_fasta(otus, ((n.split(";", 1)[0], s) for n, s in list(common.read_fasta(otus))))
    table = {n: [0] * len(samples) for n in names}
    for name, _, counts in kept:
        otu = of.get(name)
        if otu in table:
            for i, c in counts.items():
                table[otu][i] += c
    with open(os.path.join(work, "OTU.txt"), "w") as fh:
        fh.write("OTU\t" + "\t".join(samples) + "\n")
        for n in names:
            fh.write(n + "\t" + "\t".join(str(c) for c in table[n]) + "\n")
    score, _ = evaluate.score_run(truth, work, os.path.join(work, "score"), vsearch, threads, 0.97)
    return dict(seeds=len(kept), otus=len(names), **{k: score[k] for k in (
        "tp", "fp", "fn", "precision", "recall", "f1", "fp_contaminant", "fp_chimera", "fp_variant", "fp_split", "fp_noise",
        "fp_unexplained", "fn_absorbed", "fn_missed")})


# drivers -----------------------------------------------------------------------------------------------------------
def simulated(conf, args, vsearch, threads, out_dir):
    base = conf.datasets_dir()
    names = sorted(d for d in os.listdir(base) if os.path.isfile(os.path.join(base, d, "dataset.json"))
                   and not d.endswith(".tmp"))
    names = [d for d in names if any(fnmatch.fnmatch(d, p) for p in args.datasets.split(","))]
    rows_c, rows_e, rows_r = [], [], []
    for name in names:
        folder = os.path.join(base, name)
        meta = json.load(open(os.path.join(folder, "dataset.json")))
        if meta.get("clean"):
            continue
        common.say(f"{name}")
        out = os.path.join(conf.data_dir(), "seeding", name)
        run_sdm(conf, os.path.join(folder, "reads"), os.path.join(folder, "map.txt"), out, threads)
        samples, uniques = read_derep(out)
        settings = meta["settings"]
        info = dict(dataset=name, scenario=meta["scenario"], depth=meta.get("depth") or meta["scenario_settings"]["pairs"],
                    pcr_error_rate=settings["pcr_error_rate"], calibration=settings.get("calibration", ""),
                    pairs=meta["stats"]["reads"])
        if args.error_only:
            rej = sdm_filtering(out)
            rows_e.append(dict(info, sdm_rejected_r1=rej[0], sdm_rejected_r2=rej[1], **error_level(uniques)))
            common.say(f"  error level {rows_e[-1]['one_substitution_per_read']:.3f} error reads per parent read; "
                       f"sdm rejected {rej[0]}% of read 1, {rej[1]}% of read 2")
            common.write_tsv(os.path.join(out_dir, "error_level.tsv"), rows_e)
            continue
        truth = evaluate.Truth(folder, os.path.join(out, "truth"), vsearch, threads, 0.97, "")
        # exact: the first bases of every template's insert and chimera, as long as the uniques are
        length = max((len(s) for _, s, _ in uniques), default=200)
        exact = {}
        for t, seq in common.read_fasta(os.path.join(folder, "truth", "chimeras.fna")):
            exact[seq[:length]] = "chimera"
        for t, seq in common.read_fasta(os.path.join(folder, "truth", "inserts.fna")):
            # a chimera identical to a template over the read is the template; cross-talk and contaminants apart
            exact[seq[:length]] = "contaminant" if t in truth.contaminants else "template"
        refs = os.path.join(out, "references.fna")
        common.write_fasta(refs, common.read_fasta(os.path.join(folder, "truth", "inserts.fna")))
        cls = classify(uniques, exact, refs, vsearch, threads, os.path.join(out, "work"),
                       random.Random(7))
        rows_c += [dict(info, **r) for r in composition_rows(name, uniques, cls)]
        rej = sdm_filtering(out)
        rows_e.append(dict(info, sdm_rejected_r1=rej[0], sdm_rejected_r2=rej[1], **error_level(uniques)))
        common.say(f"  error level {rows_e[-1]['one_substitution_per_read']:.3f} error reads per parent read; sdm "
                   f"rejected {rej[0]}% of read 1, {rej[1]}% of read 2")
        rules = [(f"X{x}", family(x)) for x in RULE_X]
        for label, rule in rules:
            res = score_rule(rule, samples, uniques, truth, vsearch, threads, os.path.join(out, "rule"))
            rows_r.append(dict(info, rule=label, rule_text=rule_text(rule), truth_otus=len(truth.otus), **res))
            common.say(f"  {label} ({rule_text(rule)}): {res['seeds']} seeds, {res['otus']} OTUs, F1 "
                       f"{res['f1']:.3f} (precision {res['precision']:.3f}, recall {res['recall']:.3f})")
        shutil.rmtree(os.path.join(out, "rule"), ignore_errors=True)
        for table, rows in (("composition", rows_c), ("error_level", rows_e), ("rules", rows_r)):
            common.write_tsv(os.path.join(out_dir, f"{table}.tsv"), rows)  # after each dataset: partial results
    return rows_c, rows_e, rows_r


def score_mock_rule(rule, uniques, refs, vsearch, threads, work):
    """A rule on a real mock's reads: its OTUs (as score_rule makes them) against the mock's strains, the references
    clustered at 97% (a strain's copies one truth OTU); one to one at 97% (terminal gaps not counted). -> counts"""
    os.makedirs(work, exist_ok=True)
    kept = [(n, s, c) for n, s, c in uniques if passes(rule, sum(c.values()), len(c))]
    truth_uc = os.path.join(work, "refs.uc")
    subprocess.run([vsearch, "--cluster_fast", refs, "--id", "0.97", "--uc", truth_uc, "--quiet", "--qmask", "none"],
                   check=True)
    truth_of = {}
    with open(truth_uc) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in ("S", "H"):
                truth_of[f[8].split()[0]] = (f[8] if f[0] == "S" else f[9]).split()[0]
    n_truth = len(set(truth_of.values()))
    if not kept:
        return dict(seeds=0, otus=0, tp=0, fp=0, fn=n_truth, precision=0.0, recall=0.0, f1=0.0)
    seeds = os.path.join(work, "seeds.fna")
    common.write_fasta(seeds, ((f"{n};size={sum(c.values())}", s)
                               for n, s, c in sorted(kept, key=lambda u: -sum(u[2].values()))))
    centroids, otus = os.path.join(work, "centroids.fna"), os.path.join(work, "otus.fna")
    subprocess.run([vsearch, "--cluster_size", seeds, "--id", "0.97", "--sizein", "--sizeout", "--qmask", "none",
                    "--centroids", centroids, "--threads", str(threads), "--quiet"], check=True)
    subprocess.run([vsearch, "--uchime_denovo", centroids, "--abskew", "2", "--nonchimeras", otus, "--quiet"],
                   check=True)
    hits = os.path.join(work, "hits.tsv")
    subprocess.run([vsearch, "--usearch_global", otus, "--db", refs, "--id", "0.97", "--iddef", "2", "--maxaccepts",
                    "8", "--qmask", "none", "--dbmask", "none", "--userout", hits, "--userfields", "query+target+id2",
                    "--quiet", "--threads", str(threads)], check=True)
    names = [n.split(";", 1)[0] for n, _ in common.read_fasta(otus)]
    size = {n.split(";", 1)[0]: int(re.search(r"size=(\d+)", n).group(1)) for n, _ in common.read_fasta(otus)}
    edges = []
    with open(hits) as fh:
        for line in fh:
            q, t, ident = line.rstrip("\n").split("\t")
            edges.append((-min(float(ident), evaluate.NEAR_EXACT), -size[q.split(";", 1)[0]], q.split(";", 1)[0],
                          truth_of[t]))
    match = evaluate.greedy(edges)
    tp = len(match)
    precision, recall, f1 = evaluate.f1(tp, len(names) - tp, n_truth - tp)
    return dict(seeds=len(kept), otus=len(names), tp=tp, fp=len(names) - tp, fn=n_truth - tp, precision=precision,
                recall=recall, f1=f1)


def thin_real(reads, map_file, share, out):
    """A real run's read pairs (the map's fastqFile pairs) kept with probability `share`, each pair by a digest of
    its read name (the header's first word without /1 or /2), into <out>/; the map copied."""
    os.makedirs(out, exist_ok=True)
    limit = int(share * 0xFFFFFFFF)
    for row in common.read_tsv(map_file):
        files = row["fastqFile"].split(",")
        if len(files) != 2:
            raise SystemExit(f"{map_file}: --real_thin takes paired reads (fastqFile R1,R2)")
        ins = [common.open_text(os.path.join(reads, f)) for f in files]
        outs = [common.open_text(os.path.join(out, os.path.basename(f) + ("" if f.endswith(".gz") else ".gz")), "wt")
                for f in files]
        while True:
            recs = [[fh.readline() for _ in range(4)] for fh in ins]
            if not recs[0][0]:
                break
            name = recs[0][0][1:].split(None, 1)[0]
            name = name[:-2] if name.endswith(("/1", "/2")) else name
            if zlib.crc32(name.encode()) <= limit:
                for fh, rec in zip(outs, recs):
                    fh.write("".join(rec))
        for fh in ins + outs:
            fh.close()
    with open(map_file) as src, open(os.path.join(out, "map.txt"), "w") as dst:
        for line in src:
            if not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                f[1] = ",".join(x + ("" if x.endswith(".gz") else ".gz") for x in f[1].split(","))
                line = "\t".join(f) + "\n"
            dst.write(line)
    return os.path.join(out, "map.txt")


def real(conf, args, vsearch, threads, out_dir):
    """--real, at each share of --real_thin (1: the whole run): its error level, and its mock's composition and rules."""
    base = os.path.join(conf.data_dir(), "seeding", "real_" + os.path.basename(os.path.normpath(args.real)))
    rows_c, rows_e, rows_r = [], [], []
    for share in (float(x) for x in args.real_thin.split(",")):
        label = "real" if share >= 1 else f"real_f{share:g}"
        reads, map_file = args.real, args.real_map
        if share < 1:
            reads = os.path.join(base + f"_f{share:g}", "reads")
            if not os.path.isfile(os.path.join(reads, "map.txt")):
                thin_real(args.real, args.real_map, share, reads)
            map_file = os.path.join(reads, "map.txt")
        common.say(f"{label}")
        c, e, r = real_one(conf, args, reads, map_file, base + ("" if share >= 1 else f"_f{share:g}"), label,
                           vsearch, threads)
        rows_c += c
        rows_e += e
        rows_r += r
        common.write_tsv(os.path.join(out_dir, "real_composition.tsv"), rows_c,
                         ["dataset", "reads_bin", "samples_bin", "kind", "uniques", "reads"])
        common.write_tsv(os.path.join(out_dir, "real_error_level.tsv"), rows_e)
        if rows_r:
            common.write_tsv(os.path.join(out_dir, "real_rules.tsv"), rows_r)


def real_one(conf, args, reads, map_file, out, label, vsearch, threads):
    run_sdm(conf, reads, map_file, out, threads)
    samples, uniques = read_derep(out)
    rej = sdm_filtering(out)
    rows_e = [dict(dataset=label, sdm_rejected_r1=rej[0], sdm_rejected_r2=rej[1], **error_level(uniques))]
    rows_c, rows_r = [], []
    if args.real_refs and args.real_mock:
        mock = {i for i, s in enumerate(samples) if s == args.real_mock}
        if not mock:
            raise SystemExit(f"--real_mock {args.real_mock}: no such sample in {samples}")
        mock_uniques = [(n, s, {i: c for i, c in counts.items() if i in mock}) for n, s, counts in uniques
                        if any(i in mock for i in counts)]
        mock_label = label + "_mock"
        if args.error_only:
            rows_e.append(dict(dataset=mock_label, sdm_rejected_r1=rej[0], sdm_rejected_r2=rej[1],
                               **error_level(mock_uniques)))
            return rows_c, rows_e, rows_r
        refs = [seq for _, seq in common.read_fasta(args.real_refs)]
        exact = {}
        for _, seq, _ in mock_uniques:  # a unique inside a reference is that reference's
            if any(seq in r for r in refs):
                exact[seq] = "template"
        cls = classify(mock_uniques, exact, args.real_refs, vsearch, threads, os.path.join(out, "work"),
                       random.Random(7))
        # chimeras among the far ones: vsearch --uchime_ref against the mock's references
        far = [(n, s) for n, s, _ in mock_uniques if cls.get(n) == "far"]
        if far:
            q = os.path.join(out, "work", "far.fna")
            common.write_fasta(q, far)
            chim = os.path.join(out, "work", "chimeras.fna")
            subprocess.run([vsearch, "--uchime_ref", q, "--db", args.real_refs, "--chimeras", chim, "--quiet",
                            "--threads", str(threads)], check=True)
            for n, _ in common.read_fasta(chim):
                cls[n] = "chimera"
        rows_c = composition_rows(mock_label, mock_uniques, cls)
        e = error_level(mock_uniques)
        rows_e.append(dict(dataset=mock_label, sdm_rejected_r1=rej[0], sdm_rejected_r2=rej[1], **e))
        common.say(f"  mock: {e['reads']} reads, error level {e['one_substitution_per_read']:.3f}")
        for x in [1] + RULE_X:
            rule = family(x)
            res = score_mock_rule(rule, mock_uniques, args.real_refs, vsearch, threads, os.path.join(out, "rule"))
            rows_r.append(dict(dataset=mock_label, reads=e["reads"], error_level=e["one_substitution_per_read"],
                               rule=f"X{x}", rule_text=rule_text(rule), **res))
            common.say(f"  mock X{x} ({rule_text(rule)}): {res['otus']} OTUs, {res['tp']} strains found, "
                       f"F1 {res['f1']:.3f}")
    return rows_c, rows_e, rows_r


# candidate auto rules: X of the rule family from a run's numbers (depth: reads a sample after sdm's filtering; error:
# the error level, reads one substitution from the top parents per read of theirs; dom: the share of reads in the top
# 100 parents, low for diverse communities)
FORMULAS = {
    "fixed2": lambda s: 2,
    "fixed8 (old default)": lambda s: 8,
    "depth_lin": lambda s: max(2, s["depth"] / 25000),
    "depth_sqrt": lambda s: max(2, 2 * math.sqrt(s["depth"] / 25000)),
    "depth_error": lambda s: max(2, s["depth"] * s["error"] / 5000),
    # sdm 3.68's -min_derep_copies auto (Dereplicate::autoCopyRules), rounded as sdm rounds
    "auto (sdm 3.68)": lambda s: min(32, max(2, math.floor(
        6 * math.sqrt(s["depth"] / 1e4) * 0.01 / max(s["tail"], 0.005) + 0.5))),
}


def dominance_formula(a, b, d0):
    """X = max(2, a (depth/10,000)^b s), s = (dom - d0) / (1 - d0) above d0, else 0: a depth rule for runs whose reads
    sit in few sequences (mocks, simple communities), none for diverse ones."""
    def x(s):
        f = max(0.0, (s["dom"] - d0) / (1.0 - d0))
        return max(2.0, a * (s["depth"] / 10000.0) ** b * f)
    return x


def tail_formula(a, b, c, cap, t_ref=0.01):
    """X = a (depth/10,000)^b (t_ref/tail)^c, between 2 and cap: a depth rule damped by the reads in rare sequence
    types (tail: reads of parents 101-1000 per read of the top 100; about 0.01 in mocks, 0.05 gut, 0.2 mid, 0.4 soil)."""
    def x(s):
        tail = max(s["tail"], 1e-4)
        return min(cap, max(2.0, a * (s["depth"] / 10000.0) ** b * (t_ref / tail) ** c))
    return x


def candidates():
    """The candidate auto formulas: FORMULAS, a dominance grid and a tail grid."""
    formulas = dict(FORMULAS)
    for a in (1, 2, 4, 8, 16, 32):
        for b in (0.5, 0.75, 1.0):
            for d0 in (0.5, 0.6, 0.7, 0.8):
                formulas[f"dom a={a} b={b} d0={d0}"] = dominance_formula(a, b, d0)
    for a in (2, 4, 5, 6, 7, 8, 12, 16, 24):
        for b in (0.25, 0.5, 0.75, 1.0):
            for c in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0):
                for cap in (24, 32, 48, 64, 1e9):
                    formulas[f"tail a={a} b={b} c={c} cap={cap:g}"] = tail_formula(a, b, c, cap)
    return formulas


def f1_at(curve, x):
    """F1 at X, linear between the swept X values (curve: sorted [(X, F1)])."""
    if x <= curve[0][0]:
        return curve[0][1]
    for (x0, f0), (x1, f1) in zip(curve, curve[1:]):
        if x <= x1:
            return f0 + (f1 - f0) * (x - x0) / (x1 - x0)
    return curve[-1][1]


def summary(paths, out_dir):
    """Every rules.tsv (simulated, 30 samples) and real_rules.tsv (a real mock, one sample) with its error level under
    the given folders -> best_rules.tsv (per dataset: depth, error level, dominance, the best X, F1 at it, at X = 2 and
    8, the X range within 0.005 of the best, each formula's X and F1) and formulas.tsv (per formula: F1 lost to each
    dataset's best, mean and worst, over the simulated and the real datasets apart); the dominance formulas a grid."""
    runs = []  # (kind, run tag, dataset, [rule rows], error-level row, samples)
    for path in paths:
        for root, _, files in os.walk(path):
            tag = os.path.relpath(root, path).split(os.sep)[0]
            for kind, rules, levels in (("sim", "rules.tsv", "error_level.tsv"),
                                        ("real", "real_rules.tsv", "real_error_level.tsv")):
                if rules in files and levels in files:
                    errors = {r["dataset"]: r for r in common.read_tsv(os.path.join(root, levels))}
                    by = {}
                    for r in common.read_tsv(os.path.join(root, rules)):
                        by.setdefault(r["dataset"], []).append(r)
                    for dataset, rs in sorted(by.items()):
                        runs.append((kind, tag, dataset, rs, errors.get(dataset, {}), 30 if kind == "sim" else 1))
    formulas = candidates()
    best_rows, lost = [], {name: {"sim": [], "real": []} for name in formulas}
    for kind, run, dataset, rs, e, samples in runs:
        curve = sorted((int(r["rule"][1:]), float(r["f1"])) for r in rs if int(r["rule"][1:]) >= 2)
        best_x, best_f1 = max(curve, key=lambda c: (c[1], -c[0]))
        # depth as sdm measures it: the dereplicated reads (after its filtering) a sample
        depth = float(e.get("reads") or rs[0].get("pairs") or 0) / samples
        error = float(e.get("one_substitution_per_read", 0.0) or 0.0)
        dom = float(e.get("top_reads_share", 0.0) or 0.0)
        s = dict(depth=depth, error=error, dom=dom, total=depth * samples,
                 **{k: float(e.get(k) or 0.0) for k in ("conc10", "conc20", "inv_simpson", "tail")})
        near = [x for x, f in curve if f >= best_f1 - 0.005]
        row = dict(kind=kind, run=run, dataset=dataset, depth=round(depth), error_level=round(error, 4),
                   dominance=round(dom, 3), best_x=best_x, best_f1=best_f1, near_best_x=f"{min(near)}-{max(near)}",
                   f1_x2=dict(curve).get(2, ""), f1_x8=dict(curve).get(8, ""),
                   **{k: round(s[k], 4) for k in ("conc10", "conc20", "inv_simpson", "tail")})
        for name, formula in formulas.items():
            x = formula(s)
            lost[name][kind].append(best_f1 - f1_at(curve, x))
            if name in FORMULAS:
                row[name] = round(f1_at(curve, x), 4)
                row[name + "_x"] = round(x, 1)
        best_rows.append(row)
    common.write_tsv(os.path.join(out_dir, "best_rules.tsv"), best_rows)
    form_rows = []
    for name, v in lost.items():
        row = dict(formula=name)
        for kind in ("sim", "real"):
            if v[kind]:
                row.update({f"{kind}_datasets": len(v[kind]), f"{kind}_mean_lost": sum(v[kind]) / len(v[kind]),
                            f"{kind}_worst_lost": max(v[kind])})
        row["both_mean_lost"] = sum(row.get(f"{k}_mean_lost", 0.0) for k in ("sim", "real")) / \
            max(1, sum(1 for k in ("sim", "real") if v[k]))
        form_rows.append(row)
    form_rows.sort(key=lambda r: r["both_mean_lost"])
    common.write_tsv(os.path.join(out_dir, "formulas.tsv"), form_rows)
    safe = [r for r in form_rows if r.get("sim_worst_lost", 0) <= 0.02][:8]  # no simulated dataset loses over 0.02
    for r in [r for r in form_rows if r["formula"] in FORMULAS] + form_rows[:8] + safe:
        common.say(f"{r['formula']}: F1 lost to the best rule, simulated {r.get('sim_mean_lost', 0):.4f} mean "
                   f"{r.get('sim_worst_lost', 0):.4f} worst; real {r.get('real_mean_lost', 0):.4f} mean "
                   f"{r.get('real_worst_lost', 0):.4f} worst")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--conf")
    parser.add_argument("--datasets", default="*", help="glob patterns of the simulated datasets (comma-separated)")
    parser.add_argument("--real", help="a real run's reads (a folder), instead of the simulated datasets")
    parser.add_argument("--real_map", help="its mapping file (lotus3's)")
    parser.add_argument("--real_refs", help="its mock community's reference sequences")
    parser.add_argument("--real_mock", help="the mock's sample")
    parser.add_argument("--real_thin", default="1",
                        help="shares of the real run's read pairs to analyse, each a run of its own (e.g. 0.05,0.2,1)")
    parser.add_argument("--error_only", action="store_true",
                        help="the datasets' error level, diversity and sdm's filtering alone (to calibrate the reads; "
                             "with --real: the run's and its mock's, real_error_level.tsv)")
    parser.add_argument("--summary", nargs="+", metavar="DIR",
                        help="instead: the best rule of every dataset in these folders' rules.tsv files, and how the "
                             "candidate auto formulas fare (best_rules.tsv, formulas.tsv in --out)")
    parser.add_argument("--out", help="with --summary: where the tables go (default: the current folder)")
    parser.add_argument("--threads", type=int)
    args = parser.parse_args()
    if args.summary:
        summary(args.summary, args.out or ".")
        return 0
    conf = common.conf_from(args)
    vsearch = conf.tool("vsearch")
    threads = conf.threads(args.threads)
    out_dir = os.path.join(conf.eval_dir(), "seeding")
    os.makedirs(out_dir, exist_ok=True)
    if args.real:
        real(conf, args, vsearch, threads, out_dir)
    else:
        simulated(conf, args, vsearch, threads, out_dir)
    common.say(f"seeding: tables in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
