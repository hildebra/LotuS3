"""The community and PCR model: which species are in which sample at what abundance, and the molecules a sample's
PCR makes of them (error variants that share their errors as PCR lineages do, and chimeras).

Abundance: a species' base log-abundance is normal (abundance_sigma), raised for the core species (core_boost) and
with its prevalence (prevalence_link); in each sample it holds, it varies around that (sample_sigma). Prevalence: the
core species' uniform in core_prevalence, the others' Beta(prevalence_beta). A template's (a 16S copy's, an 18S
record's) share of a sample is its species' abundance (a eukaryote's split over its records), so prokaryote reads
follow copy number.

PCR errors: a template with N0 copies entering the PCR (its share of pcr_templates) makes in cycle c about
N0 * 2^(c-1) * L * rate new errors, each carried by a 1/(N0 * 2^c) share of its final copies. The early cycles' errors,
which a sample's reads of the template may hold several times, are made one by one (on a variant chosen by share, so
that errors stack as lineages do); the later ones, each in a read at most, are drawn per read (Poisson).

Chimeras: chimera_rate of a sample's reads; each distinct chimera has 1 + Geometric reads (mean chimera_copies), its
parents two templates of different species drawn by their reads in the sample, joined where they share a 12-mer
near the same relative position (template switching needs homology); a pair without one is drawn again. Most
(chimera_hotspots) break at one of a few fixed places (conserved stretches), so that common parents make the same
chimera in many samples, as real PCRs do: a seeding rule that asks for a sequence in several samples does not get
rid of them.
"""
import math
import random

BASES = "ACGT"


def poisson(rng, lam):
    if lam <= 0:
        return 0
    if lam > 50:
        return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    limit, k, p = math.exp(-lam), 0, rng.random()
    while p > limit:
        k += 1
        p *= rng.random()
    return k


def draw_community(rng, species, sc):
    """species: [dict(name, core)] in the scenario's order of typicality, the core ones flagged -> adds to each:
    prevalence, log_abundance, and abundance={sample index: abundance} for the samples holding it (at least one)."""
    lo, hi = (float(x) for x in sc["core_prevalence"].split(","))
    a, b = (float(x) for x in sc["prevalence_beta"].split(","))
    n = sc["samples"]
    for sp in species:
        sp["prevalence"] = rng.uniform(lo, hi) if sp["core"] else min(0.95, max(1.0 / n, rng.betavariate(a, b)))
    mean_p = sum(sp["prevalence"] for sp in species) / max(1, len(species))
    for sp in species:
        sp["log_abundance"] = (rng.gauss(0.0, sc["abundance_sigma"]) + (sc["core_boost"] if sp["core"] else 0.0)
                               + sc["prevalence_link"] * (sp["prevalence"] - mean_p))
        holds = [i for i in range(n) if rng.random() < sp["prevalence"]] or [rng.randrange(n)]
        sp["abundance"] = {i: math.exp(sp["log_abundance"] + rng.gauss(0.0, sc["sample_sigma"])) for i in holds}
    return species


def sample_depths(rng, sc):
    return [max(100, int(round(sc["pairs"] * math.exp(rng.gauss(0.0, sc["depth_sigma"])
                                                      - sc["depth_sigma"] ** 2 / 2))))
            for _ in range(sc["samples"])]


def template_weights(species, templates_of, sample):
    """[(template id, weight)] of a sample: a species' abundance on each of its templates (a prokaryote's 16S copies
    each; a eukaryote's records sharing it)."""
    out = []
    for sp in species:
        ab = sp["abundance"].get(sample)
        if ab is None:
            continue
        tids = templates_of[sp["name"]]
        share = ab if sp["kind"] == "prokaryote" else ab / len(tids)
        out.extend((t, share) for t in tids)
    return out


def multinomial(rng, items, weights, n):
    """Counts of n draws -> {item: count} (only those drawn)."""
    counts = {}
    if n <= 0 or not items:
        return counts
    for item in rng.choices(items, weights=weights, k=n):
        counts[item] = counts.get(item, 0) + 1
    return counts


def mutate(rng, seq, indel_share):
    """One random error: a substitution, or a 1-base insertion or deletion. -> (new sequence)"""
    i = rng.randrange(len(seq))
    if rng.random() < indel_share:
        if rng.random() < 0.5 and len(seq) > 1:
            return seq[:i] + seq[i + 1:]
        return seq[:i] + rng.choice(BASES) + seq[i:]
    return seq[:i] + rng.choice([b for b in BASES if b != seq[i]]) + seq[i + 1:]


def pcr_reads(rng, insert, n_reads, n0, cycles, rate, indel_share):
    """The inserts of n_reads reads of one template after PCR -> [(sequence, errors)] (one per read)."""
    if n_reads <= 0:
        return []
    length = len(insert)
    variants = [[insert, 1.0, 0]]  # sequence, share of the final copies, errors
    late_from = cycles + 1
    for c in range(1, cycles + 1):
        share = 1.0 / (n0 * 2 ** c)
        if n_reads * share < 0.02:  # this cycle's errors are each in a read at most: drawn per read below
            late_from = c
            break
        for _ in range(poisson(rng, n0 * 2 ** (c - 1) * length * rate)):
            parent = rng.choices(variants, weights=[v[1] for v in variants])[0]
            moved = min(share, parent[1])
            parent[1] -= moved
            variants.append([mutate(rng, parent[0], indel_share), moved, parent[2] + 1])
    late = length * rate * (cycles - late_from + 1) / 2.0 if late_from <= cycles else 0.0
    out = []
    for v in rng.choices(variants, weights=[v[1] for v in variants], k=n_reads):
        seq, errors = v[0], v[2]
        for _ in range(poisson(rng, late)):
            seq = mutate(rng, seq, indel_share)
            errors += 1
        out.append((seq, errors))
    return out


HOTSPOTS = (0.3, 0.5, 0.7)  # where most template switches happen, as a share of the 5' parent's length


def chimera(rng, a, b, k=12, window=40, tries=10, hotspot_share=0.0):
    """A chimera of inserts a (5' part) and b (3' part), joined at a k-mer both share near the same relative position
    -> (sequence, breakpoint in a) or None. With hotspot_share, that share of tries breaks at one of HOTSPOTS
    (conserved stretches, where polymerases switch templates most): the same parents then make the same chimera in
    every sample, as in real PCRs."""
    if len(a) < 4 * k or len(b) < 4 * k:
        return None
    for _ in range(tries):
        if rng.random() < hotspot_share:
            i = min(len(a) - k * 2 - 1, max(k * 2, int(rng.choice(HOTSPOTS) * len(a))))
        else:
            i = rng.randrange(k * 2, len(a) - k * 2)
        kmer = a[i:i + k]
        guess = int(i * len(b) / len(a))
        lo, hi = max(0, guess - window), min(len(b) - k, guess + window)
        j = b.find(kmer, lo, hi + k)
        if j >= 0:
            seq = a[:i] + b[j:]
            if seq != a and seq != b:
                return seq, i
    return None


def make_chimeras(rng, n_reads, read_counts, templates, mean_copies, hotspot_share=0.0):
    """About n_reads chimeric reads of a sample -> [dict(insert, forward, reverse, parents, breakpoint, reads)];
    read_counts: {template id: its reads in the sample}; templates: {id: dict(insert, forward, reverse, species)}."""
    out = []
    ids = [t for t in read_counts if read_counts[t] > 0]
    if len(ids) < 2 or n_reads <= 0:
        return out
    weights = [read_counts[t] for t in ids]
    p_more = 1.0 - 1.0 / max(1.0, mean_copies)
    made, failures = 0, 0
    while made < n_reads and failures < 50 + n_reads:
        ta, tb = rng.choices(ids, weights=weights, k=2)
        a, b = templates[ta], templates[tb]
        if a["species"] == b["species"]:
            failures += 1
            continue
        joined = chimera(rng, a["insert"], b["insert"], hotspot_share=hotspot_share)
        if joined is None:
            failures += 1
            continue
        copies = 1
        while rng.random() < p_more and made + copies < n_reads:
            copies += 1
        out.append(dict(insert=joined[0], forward=a["forward"], reverse=b["reverse"], parents=f"{ta},{tb}",
                        breakpoint=joined[1], reads=copies))
        made += copies
    return out


def new_rng(seed):
    return random.Random(seed)
