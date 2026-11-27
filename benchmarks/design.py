"""The scenarios and the simulation's settings: what simulate.py makes, with bench.conf's overrides.

A scenario's settings are its defaults below, then the tiny preset's ([design] preset = tiny: a test of the scripts,
not a benchmark), then bench.conf's section of the scenario's name ([gut], [soil]). The datasets are
<scenario>_r<replicate>, and <scenario>_r<replicate>_clean for [design] clean_replicates: the same community and read
counts without PCR errors, chimeras or sequencing errors (what lotus3 loses to the marker, depth and its seeding rule
rather than to noise).
"""
import hashlib

# Raise when a change alters the simulated reads or truth of the same settings: every dataset is made again.
# 2: reads by simulate_metagenomes; chimeras that cannot be made are template reads (the depth kept)
# 3: chimeras recur at hotspots; depth_sigma 0.5; calibration 0.3 (the real run's error level)
# 4: cross-talk and contaminants (contaminant_share of every sample's reads)
DESIGN_VERSION = 4

PRIMERS = {
    "515F": "GTGYCAGCMGCCGCGGTAA",   # 515F-Y, Parada et al. 2016 Environ Microbiol 18:1403
    "806R": "GGACTACNVGGGTWTCTAAT",  # 806RB, Apprill et al. 2015 Aquat Microb Ecol 75:129
    "926R": "CCGYCAATTYMTTTRAGTTT",  # Parada et al. 2016: 16S V4-V5 and 18S V4 in one PCR
}

# Isolation sources (GTDB's ncbi_isolation_source) that place a genome in a habitat; human_regex weights gut species
GUT_REGEX = (r"(?i)\b(feces|faeces|fecal|faecal|stool|gut|intestin\w*|colon|colonic|c[ae]cum|c[ae]cal|rectal|"
             r"rectum|gastrointestinal|ileum|ileal|jejun\w*|duoden\w*)\b")
HUMAN_REGEX = r"(?i)\b(human|homo sapiens|infant|child|children|adult|patient|volunteer|neonat\w*)\b"
SOIL_REGEX = (r"(?i)\b(soils?|rhizospher\w*|rhizoplane|roots?|sediments?|compost\w*|peat\w*|permafrost|grassland|"
              r"forest|farmland|paddy|agricultur\w*|tundra|desert|cropland|mud|bog|fen)\b")
WATER_REGEX = (r"(?i)\b(freshwater|lakes?|rivers?|ponds?|streams?|marine|seawater|sea water|ocean\w*|estuar\w*|"
               r"wastewater|activated sludge|bioreactor|groundwater|aquifer)\b")

# depth_sigma: SD of a sample's log depth (0.5: the deepest of 30 samples about 5 times the shallowest, as in real runs)
SCENARIOS = {
    "gut": dict(
        description="human gut: 400 prokaryote species, about 40 of them in nearly every sample; 16S V4",
        prokaryotes=400, protists=0, fungi=0,
        habitat=GUT_REGEX, habitat_boost=HUMAN_REGEX,
        forward_primer=PRIMERS["515F"], reverse_primer=PRIMERS["806R"],
        min_amplicon=250, max_amplicon=450,
        samples=30, pairs=50000, depth_sigma=0.5,
        core_species=40, core_prevalence="0.8,1.0", prevalence_beta="1.2,2.5",
        abundance_sigma=1.2, sample_sigma=0.8, core_boost=1.5, prevalence_link=2.0,
        pool_factor=3.0,
    ),  # simulate.py --model_only, 2026-11-27: 398 of 400 species get reads, 151 a sample, 5% under 10 reads
    "soil": dict(
        description="soil: 10,000 species (7,300 prokaryotes, 1,700 protists, 1,000 fungi), most rare; "
                    "16S V4-V5 and 18S V4 with one primer pair",
        prokaryotes=7300, protists=1700, fungi=1000,
        habitat=SOIL_REGEX, habitat_boost="",
        forward_primer=PRIMERS["515F"], reverse_primer=PRIMERS["926R"],
        min_amplicon=300, max_amplicon=1000,
        samples=30, pairs=100000, depth_sigma=0.5,
        core_species=100, core_prevalence="0.6,1.0", prevalence_beta="0.6,1.5",
        abundance_sigma=1.7, sample_sigma=1.0, core_boost=1.0, prevalence_link=2.0,
        pool_factor=1.5,
    ),  # --model_only: ~8,800 of 10,000 species get reads, ~2,300 a sample, 35% under 10 reads, 53% in under 20% of
    # samples (a rarer tail costs species a sample at this depth: abundance_sigma 2.0 gives 38% and 1,800)
    "mid": dict(
        description="water: 2,000 prokaryote species between the gut's and the soil's diversity; 16S V4",
        prokaryotes=2000, protists=0, fungi=0,
        habitat=WATER_REGEX, habitat_boost="",
        forward_primer=PRIMERS["515F"], reverse_primer=PRIMERS["806R"],
        min_amplicon=250, max_amplicon=450,
        samples=30, pairs=75000, depth_sigma=0.5,
        core_species=60, core_prevalence="0.7,1.0", prevalence_beta="0.8,1.8",
        abundance_sigma=1.5, sample_sigma=1.0, core_boost=1.2, prevalence_link=2.0,
        pool_factor=2.0,
    ),
}

TINY = {  # [design] preset = tiny: minutes on a laptop
    "gut": dict(prokaryotes=30, samples=4, pairs=2000, core_species=5),
    "soil": dict(prokaryotes=120, protists=30, fungi=20, samples=4, pairs=4000, core_species=10),
    "mid": dict(prokaryotes=60, samples=4, pairs=3000, core_species=6),
}

GLOBAL = dict(  # [design]: every scenario
    scenarios="gut,soil",
    replicates=3,
    clean_replicates="1",
    # A depth series: datasets <name>_d<pairs> of the replicates in depth_replicates, each sample thinned read by
    # read to this mean of read pairs (comma-separated; empty: none), their truth recounted from the reads kept
    depths="",
    depth_replicates="1",
    seed=20261127,
    read_length=250,
    # The reads: protal's simulate_metagenomes --illumina_templates (its in-process instrument models, [tools]
    # simulate_metagenomes), or art (art_illumina -amp).
    read_simulator="protal",
    # simulate_metagenomes: its instrument model (--sequencer), and the reads' mean written quality and error
    # calibration (--mean_quality, --calibration; empty: the model's), set so that sdm drops 10-30% of the reads, as of
    # real MiSeq amplicon runs. On the tiny gut set (2026-11-27, lotus3 defaults) sdm dropped 18% of R1 and 35% of R2 at
    # MSv3's own qualities, 15% and 19% at mean quality 37, 14% and 18% at 38 (ART MSv1: 60% and 99.9%); of a real
    # MiSeq 2x250 V4 run (mothur's MiSeq SOP data, Kozich et al. 2013), 16.5% and 34%: MSv3's own qualities.
    # The calibration scales the errors alone (not the qualities sdm filters by): at MSv3's 1.5 the reads held 0.43
    # reads one substitution from the top sequences per read of theirs (seeding.py's error level), the real run 0.14,
    # its mock 0.10; 0.8: 0.28, 0.5: 0.20, 0.4: 0.17, 0.3: 0.14 (sdm's filtering the same).
    sequencer="MSv3",
    mean_quality="",
    calibration="0.3",
    # ART's error profile, and more of ART's options (e.g. -qs 2 -qs2 2). MSv1, not MSv3: on 2,265 gut V4 amplicons
    # (2026-11-27) ART's MSv3's first cycles are mostly Q2, its R1 primer intact in 14% of reads (sdm kept 0.9% of R1);
    # MSv1's in 97%, 1.0 expected errors a R1 and 3.9 a R2; sdm still dropped 60% of R1 (real runs: 10-30%)
    art_profile="MSv1",
    art_options="",
    pcr_cycles=30,
    pcr_error_rate=1e-5,      # polymerase errors per base and duplication (Taq-like)
    pcr_indel_share=0.05,     # of PCR errors, the share that are 1-base indels
    pcr_templates=100000,     # SSU copies entering the PCR of one sample
    chimera_rate=0.08,        # share of a sample's reads that are chimeras
    chimera_copies=3.0,       # mean reads of one distinct chimera
    chimera_hotspots=0.7,     # share of chimeras that break at one of a few fixed places (recurring across samples)
    # Cross-talk and contaminants: this share of every sample's reads from a pool of foreign species (GTDB species of
    # no genome from the scenario's habitat), the same pool in every sample, its species' shares log-normal
    # (contaminant_sigma: a few dominate), each sample's around them (SD 0.5). Real mocks' false OTUs are such reads:
    # mock-16 (mockrobiota, 149k reads) held 3% of its reads in 100%-GTDB matches of 20 species it does not hold.
    contaminant_share=0.005,
    contaminant_species=50,
    contaminant_sigma=2.0,
    max_primer_mismatches=3,  # in-silico PCR: per primer, none in its 3'-most 2 bases
    euk_records=3,            # Eukore records (99% 18S types) per eukaryote species at most
    fungi_groups="Fungi",
    excluded_groups="Vertebrata,Metazoa,Viridiplantae",  # neither protist nor fungus here
)
TINY_GLOBAL = dict(replicates=1, clean_replicates="1")


def _typed(value, like):
    if isinstance(like, bool):
        return value.lower() in ("1", "yes", "true")
    if isinstance(like, int):
        return int(float(value))
    if isinstance(like, float):
        return float(value)
    return value


def preset(conf):
    value = conf.get("design", "preset", "full")
    if value not in ("full", "tiny"):
        raise SystemExit(f"[design] preset = {value}: full or tiny")
    return value


def settings(conf):
    """[design]'s settings, typed."""
    out = dict(GLOBAL)
    if preset(conf) == "tiny":
        out.update(TINY_GLOBAL)
    for key, default in GLOBAL.items():
        value = conf.get("design", key)
        if value:
            out[key] = _typed(value, default)
    return out


def scenario(conf, name):
    if name not in SCENARIOS:
        raise SystemExit(f"[design] scenarios: unknown scenario {name} (known: {', '.join(SCENARIOS)})")
    out = dict(SCENARIOS[name])
    if preset(conf) == "tiny":
        out.update(TINY.get(name, {}))
    for key, default in SCENARIOS[name].items():
        value = conf.get(name, key)
        if value:
            out[key] = _typed(value, default)
    out["name"] = name
    return out


def pair(text):
    a, b = (float(x) for x in text.split(","))
    return a, b


def units(conf):
    """The (scenario, replicate, with_clean_twin) simulate.py makes, in order (clean_replicates 0: none)."""
    s = settings(conf)
    clean = {int(x) for x in str(s["clean_replicates"]).split(",") if x.strip()}
    out = []
    for name in (x.strip() for x in s["scenarios"].split(",") if x.strip()):
        scenario(conf, name)  # unknown names fail here
        for rep in range(1, s["replicates"] + 1):
            out.append((name, rep, rep in clean))
    return out


def dataset_name(scenario_name, replicate, clean=False):
    return f"{scenario_name}_r{replicate}" + ("_clean" if clean else "")


def seed_of(base, *parts):
    """A dataset's (or sample's) own seed from the global seed: the same whatever else is simulated."""
    text = "|".join(str(x) for x in (base,) + parts)
    return int(hashlib.sha256(text.encode()).hexdigest()[:15], 16)
