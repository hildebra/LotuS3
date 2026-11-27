"""Where the simulated communities' sequences come from, and the in-silico PCR that cuts their amplicons.

Prokaryotes: GTDB (default release 232). A species' habitat is the NCBI isolation sources of its genomes
(bac120/ar53_metadata's ncbi_isolation_source, a scenario's habitat regex); each species takes one genome (a habitat
genome before others, then the NCBI assembly level, then CheckM2 quality) and every 16S copy GTDB found in it
(ssu_all_r<R>.fna.gz), so that copy numbers and intragenomic variants are part of the truth. Copies are those of the
assembly: a draft genome's collapsed operons count once.

Eukaryotes: a Eukore package (formats 4 to 7), as ribotal's database build reads it: its species (species.tsv, their
Eukore group: Fungi, Alveolata, Rhizaria, Stramenopiles, Amoebozoa, ...) and their 18S records (rrna/records.tsv,
records.fna.gz), none Eukore calls low confidence, per species up to [design] euk_records records of distinct 99% 18S
types, genome records and curated units before published reads. Each record's 18S region is the PCR template.
"""
import json
import os
import re

import common

LEVELS = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
CONFIDENCE = {"high": 0, "unverified": 1, "medium": 2}  # low is never taken
MIN_COMPLETENESS, MAX_CONTAMINATION = 80.0, 10.0  # CheckM2, for a genome to be taken at all


# GTDB -------------------------------------------------------------------------------------------------------------
def gtdb_paths(conf):
    release = conf.get("databases", "gtdb_release", "232")
    folder = conf.get("databases", "gtdb") or os.path.join(conf.db_dir(), "gtdb", f"r{release}")

    def find(name):
        for sub in ("", "genomic_files_all"):
            path = os.path.join(folder, sub, name)
            if os.path.isfile(path):
                return path
        return os.path.join(folder, name)

    return dict(release=release, folder=folder, bac=find(f"bac120_metadata_r{release}.tsv.gz"),
                ar=find(f"ar53_metadata_r{release}.tsv.gz"), ssu=find(f"ssu_all_r{release}.fna.gz"))


def _number(text, default=0.0):
    try:
        return float(text)
    except ValueError:
        return default


def gtdb_species(paths):
    """Every GTDB species with a genome holding a 16S -> {species: dict(lineage, domain, genomes=[(accession, level,
    quality, isolation_source)])}."""
    columns = ("accession", "checkm2_completeness", "checkm2_contamination", "gtdb_taxonomy", "ncbi_assembly_level",
               "ncbi_isolation_source", "ssu_count")
    species = {}
    for path, domain in ((paths["bac"], "Bacteria"), (paths["ar"], "Archaea")):
        if not os.path.isfile(path):
            raise SystemExit(f"GTDB metadata missing: {path} (run download.py, or set [databases] gtdb)")
        with common.open_text(path) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            idx = [head.index(c) for c in columns]
            for line in fh:
                f = line.rstrip("\n").split("\t")
                acc, comp, cont, tax, level, source, ssu = (f[i] for i in idx)
                if _number(ssu) < 1:
                    continue
                comp, cont = _number(comp), _number(cont, 100.0)
                if comp < MIN_COMPLETENESS or cont > MAX_CONTAMINATION:
                    continue
                name = tax.rsplit(";s__", 1)[-1]
                entry = species.setdefault(name, dict(lineage=tax, domain=domain, genomes=[]))
                entry["genomes"].append((acc, LEVELS.get(level, 4), round(comp - 5 * cont, 2),
                                         "" if source in ("none", "") else source))
    return species


def prokaryote_pool(species, habitat, boost="", exclude=""):
    """The species of a habitat, most typical first -> [dict(name, lineage, domain, genome, score, habitat)]: score is
    the genomes from the habitat, those also matching `boost` (human sources for the gut) counted 3 more times.
    Species with a genome matching `exclude` are left out."""
    habitat_re = re.compile(habitat)
    boost_re = re.compile(boost) if boost else None
    exclude_re = re.compile(exclude) if exclude else None
    pool = []
    for name, entry in species.items():
        sources = [g[3] for g in entry["genomes"]]
        if exclude_re and any(exclude_re.search(s) for s in sources):
            continue
        hits = [g for g in entry["genomes"] if g[3] and habitat_re.search(g[3])]
        boosted = sum(1 for g in hits if boost_re and boost_re.search(g[3]))
        best = min(entry["genomes"], key=lambda g: (0 if g in hits else 1, g[1], -g[2], g[0]))
        pool.append(dict(name=name, lineage=entry["lineage"], domain=entry["domain"], genome=best[0],
                         score=len(hits) + 3 * boosted, habitat=bool(hits)))
    pool.sort(key=lambda p: (-p["score"], p["name"]))
    return pool


def ssu_copies(path, genomes):
    """Every 16S copy of the wanted genomes in GTDB's ssu_all -> {genome: [(copy id, sequence)]}."""
    out = {}
    name, keep, parts = None, False, []

    def flush():
        if keep:
            out.setdefault(name.split("~", 1)[0], []).append((name, "".join(parts).upper()))

    with common.open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                name = line[1:].split(None, 1)[0]
                keep = name.split("~", 1)[0] in genomes
                parts = []
            elif keep:
                parts.append(line.strip())
    flush()
    return out


# Eukore -----------------------------------------------------------------------------------------------------------
def eukore_check(package):
    """Why a folder is not a Eukore package this reads, or None."""
    if not package:
        return "no Eukore package given ([databases] eukore)"
    manifest = os.path.join(package, "manifest.json")
    if not os.path.isfile(manifest):
        return f"{package}: no Eukore package (no manifest.json)"
    for rel in ("species.tsv", "rrna/records.tsv", "rrna/records.fna.gz"):
        if not os.path.isfile(os.path.join(package, rel)):
            return f"{package}: {rel} is missing"
    return None


def eukore_format(package):
    try:
        with open(os.path.join(package, "manifest.json")) as fh:
            return json.load(fh).get("format")
    except (OSError, ValueError):
        return None


def _group(row):
    """A species' Eukore group (format 5 and later), else one from its NCBI lineage (format 4)."""
    if row.get("group"):
        return row["group"]
    lineage = row.get("ncbi_lineage", "")
    for clade in ("Fungi", "Metazoa", "Viridiplantae"):
        if clade in lineage.split(";"):
            return clade
    return "other eukaryotes"


def eukaryote_pool(package, fungi_groups, excluded_groups, per_species):
    """The package's protists and fungi with 18S records -> [dict(name, taxid, group, kind, lineage, records)]."""
    problem = eukore_check(package)
    if problem:
        raise SystemExit(problem)
    species = {}
    for row in common.read_tsv(os.path.join(package, "species.tsv")):
        group = _group(row)
        if group in excluded_groups:
            continue
        lineage = row.get("eukaryome", "-")
        if not lineage or lineage == "-":
            lineage = row.get("ncbi_lineage", "")
        species[row["taxid"]] = dict(name=row["name"], taxid=row["taxid"], group=group, lineage=lineage,
                                     kind="fungi" if group in fungi_groups else "protist", records=[])
    candidates = {}
    columns = {"record", "species_taxid", "confidence", "regions", "rank", "source", "type"}
    for row in common.iter_tsv(os.path.join(package, "rrna/records.tsv"), columns):  # millions of rows: streamed
        sp = species.get(row.get("species_taxid"))
        if sp is None or row.get("confidence") not in CONFIDENCE or "18S:" not in row.get("regions", ""):
            continue
        if row.get("rank", "species") != "species":  # format 7: a record labelled above species names no species
            continue
        region = next(r for r in row["regions"].split(",") if r.startswith("18S:"))
        start, end = (int(x) for x in region[4:].split("-"))
        own = 0 if row.get("source") in ("genome", "curated_unit") else 1
        candidates.setdefault(row["species_taxid"], []).append(
            ((own, CONFIDENCE[row["confidence"]], -(end - start), row["record"]), row.get("type", "1"),
             row["record"], start, end))
    for taxid, rows in candidates.items():
        rows.sort()
        chosen, types = [], set()
        for _, rtype, record, start, end in rows:  # one record per 99% 18S type first, then the next best
            if rtype not in types:
                chosen.append((record, start, end))
                types.add(rtype)
        for _, _, record, start, end in rows:
            if len(chosen) >= per_species:
                break
            if all(record != c[0] for c in chosen):
                chosen.append((record, start, end))
        species[taxid]["records"] = chosen[:per_species]
    return sorted((s for s in species.values() if s["records"]), key=lambda s: (s["kind"], s["name"]))


def eukore_18s(package, records):
    """The 18S of the wanted records -> {record: 18S sequence}; records: {record: (start, end)}."""
    out = {}
    for name, seq in common.read_fasta(os.path.join(package, "rrna/records.fna.gz"), wanted=set(records)):
        start, end = records[name]
        out[name] = seq[start:end]
    return out


# in-silico PCR ----------------------------------------------------------------------------------------------------
def primer_sets(primer):
    return [frozenset(common.IUPAC[c]) for c in primer.upper()]


def _anchor(sets):
    return "".join("[" + "".join(sorted(s)) + "]" for s in sets)


def find_sites(seq, sets, max_mm, three_prime_right):
    """Where a primer (its IUPAC sets along seq's strand) binds seq with at most max_mm mismatches, none in its
    3'-most 2 bases (the right end for a forward primer, the left for a reverse primer's reverse complement)
    -> [(start, mismatches)]."""
    n = len(sets)
    anchor = sets[-2:] if three_prime_right else sets[:2]
    offset = n - 2 if three_prime_right else 0
    out = []
    for m in re.finditer("(?=" + _anchor(anchor) + ")", seq):
        start = m.start() - offset
        if start < 0 or start + n > len(seq):
            continue
        mm = 0
        for i in range(n):
            if seq[start + i] not in sets[i]:
                mm += 1
                if mm > max_mm:
                    break
        else:
            out.append((start, mm))
    return out


def _resolve(site, sets):
    """The primer oligo that bound: the template's base where the primer allows it, else the primer's first."""
    return "".join(b if b in s else min(s) for b, s in zip(site, sets))


class Pcr:
    """A primer pair's in-silico PCR: amplify(seq) -> dict(insert, forward, reverse, forward_mm, reverse_mm,
    amplicon_length) or None; forward and reverse are the oligos as the amplicon carries them (reverse as its reverse
    complement on the amplicon's strand). Both strands of seq are tried."""

    def __init__(self, forward, reverse, max_mm, min_len, max_len):
        self.f = primer_sets(forward)
        self.r = primer_sets(common.revcomp(reverse))
        self.max_mm, self.min_len, self.max_len = max_mm, min_len, max_len

    def amplify(self, seq):
        nf, nr = len(self.f), len(self.r)
        for strand in (seq, common.revcomp(seq)):
            fsites = find_sites(strand, self.f, self.max_mm, True)
            if not fsites:
                continue
            rsites = find_sites(strand, self.r, self.max_mm, False)
            best = None
            for fs, fmm in fsites:
                for rs, rmm in rsites:
                    length = rs + nr - fs
                    if rs >= fs + nf and self.min_len <= length <= self.max_len:
                        cand = (fmm + rmm, length, fs, rs, fmm, rmm)
                        if best is None or cand < best:
                            best = cand
            if best is None:
                continue
            _, length, fs, rs, fmm, rmm = best
            insert = strand[fs + nf:rs]
            if not insert or set(insert) - set("ACGT"):
                return None  # ambiguous bases in the product: not a clean template
            return dict(insert=insert, forward=_resolve(strand[fs:fs + nf], self.f),
                        reverse=_resolve(strand[rs:rs + nr], self.r), forward_mm=fmm, reverse_mm=rmm,
                        amplicon_length=length)
        return None
