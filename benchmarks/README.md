# Simulation benchmark: how well lotus3 finds the true OTUs

These scripts measure how well lotus3 recovers the OTUs of simulated amplicon datasets in two scenarios, scored as
one-to-one F1 against the known truth:

- **gut**: 400 prokaryote species, about 40 of them in nearly every sample; 16S V4 (515F-Y/806RB).
- **soil**: 10,000 species, most of them rare: 7,300 prokaryotes, 1,700 protists and 1,000 fungi; 16S V4-V5 and
  18S V4 with one primer pair (515F-Y/926R).

Each dataset has 30 samples of 2×250 bp MiSeq reads (50,000 pairs a gut sample, 100,000 a soil one). The scenarios
are defined in [`design.py`](design.py), and every value can be changed in `bench.conf`.

The benchmark is written in Python (standard library only, Python 3.8 or later), separate from the Perl pipeline.
Like ribotal's `benchmarks/`, it runs as SLURM jobs: the downloads run on a node with internet access, and everything
else runs offline on compute nodes.

| Step | Script | Runs on | Writes |
|---|---|---|---|
| 1 | `download.py` | a download node (1-2 cores) | GTDB's metadata and 16S sequences, Eukore (if fetched), the `lotus3-bench` environment (vsearch, ART): `db_dir`; checks that `simulate_metagenomes` is there |
| 2 | `simulate.py` | compute nodes (an array: `--chunk I/N`) | the datasets: reads, mapping file, truth: `data_dir/datasets/<name>/` |
| 3 | `run_lotus.py` | compute nodes (an array) | lotus3's output, one folder per dataset and run: `results_dir` |
| 4 | `evaluate.py` | a compute node | the scores and tables: `eval_dir` |

## Set-up

1. Install lotus3 with its own tools and databases (`perl helpers/autoInstall.pl`). The benchmark runs that
   installation: `[lotus3] binary` and `config`.
2. Copy [`bench.conf.example`](bench.conf.example) to `benchmarks/bench.conf` (git ignores it), or point
   `LOTUS_BENCH_CONF` at another file. Then fill in:
   - `[paths] db_dir`, `data_dir`;
   - `[databases] gtdb`: a folder that already holds GTDB r232's `bac120_metadata_r232.tsv.gz`,
     `ar53_metadata_r232.tsv.gz` and `ssu_all_r232.fna.gz`. Leave it empty and `download.py` fetches them;
   - `[databases] eukore`: the unpacked Eukore package, as ribotal uses it, for the soil scenario's protists and
     fungi. Best is the `OUT/Eukore_<version>` folder Eukore's build wrote. `eukore_urls` instead fetches release
     archives;
   - `[slurm]`: partitions, cores and memory for each kind of job.

## Running it

```bash
bash benchmarks/run.sh status          # what each step has left to do
bash benchmarks/run.sh all 8           # download, then simulate -> lotus3 (8 array tasks) -> evaluate
bash benchmarks/run.sh download        # or one step at a time; AFTER=<job> chains a step after a job
bash benchmarks/run.sh bench 8         # simulate -> lotus3 -> evaluate, without the download
DRY=1 bash benchmarks/run.sh all 8     # the sbatch calls only
```

Without SLURM (`[slurm] use = no`, or no `sbatch` on the PATH) the steps run on the current machine, one after
another, under `[slurm] lock` if it is set. Each script also runs on its own (`python3 benchmarks/simulate.py`, ...)
and takes `--check`, `--only`, `--force`, `--threads` and `--chunk I/N`.

Every step redoes only what is due: each output has a stamp that holds the versions, settings and inputs it was made
with. A dataset is made again when the design, ART or the source files change. A lotus3 run is repeated when the
lotus3 version, its options or the dataset change. A score is recomputed when its run or `SCORE_VERSION` changes. One
failing replicate, run or score never stops the others. The failed runs are listed in `failed_runs.tsv`.

`[design] preset = tiny` makes 4 small samples of each scenario, as a test of the scripts. On a laptop the whole
chain takes about a minute.

## What is simulated

**Species.** Gut prokaryotes are GTDB species with a genome isolated from feces or the gut, preferring human
sources. Soil prokaryotes are species with a soil, rhizosphere or sediment genome. If the habitat holds too few,
the soil list is padded with GTDB species that have no gut genome. Each species uses one genome and every 16S copy
GTDB found in it (`ssu_all`), so copy number and intragenomic variants are part of the truth. A draft genome's
collapsed operons count once.

Protists and fungi come from Eukore's species (by Eukore group: animals and plants are left out). Each species
uses up to 3 of its 18S records, one per 99% 18S type, never a low-confidence record.

A species is replaced by the next one in the list when none of its templates amplifies in-silico. The PCR allows up
to 3 mismatches per primer, none in the primer's 3'-most 2 bases, and the amplicon carries the primer oligo, not
the template's bases.

**Community.** Prevalence and abundance follow the model in [`community.py`](community.py): the core species are
uniformly prevalent in `core_prevalence`, the rest follow a Beta distribution, and log-abundances are normal and
rise with prevalence. `simulate.py --model_only` prints the model's numbers in seconds. With the defaults:

| Scenario | Species with reads | Species a sample | Species with fewer than 10 reads | Species in fewer than 20% of samples |
|---|---|---|---|---|
| gut | 398 of 400 | 151 | 5% | 29% |
| soil | about 8,800 of 10,000 | about 2,300 | 35% | 53% |

At 100,000 pairs a sample, a rarer soil tail costs species a sample: `abundance_sigma = 2.0` gives 38% under 10
reads but only 1,800 species a sample.

**PCR and reads.** Each sample's PCR makes error variants that share their errors, as PCR lineages do. By default the
error rate is 1e-5 per base and duplication over 30 cycles, so about 4% of gut reads carry an error (more of the
longer soil amplicons). 8% of reads are
chimeras: two templates of different species joined at a shared 12-mer, each distinct chimera with about 3 reads.
protal's `simulate_metagenomes --illumina_templates` (2.5.28 or later, `[tools] simulate_metagenomes`) then sequences
every molecule once, with its MiSeq v3 model, all samples of a dataset in one call on all threads.

The error level is the assumption that moves the scores most. Real MiSeq amplicon runs lose 10-30% of their reads in
sdm. At MSv3's own qualities (the default), sdm drops 18% of R1 and 35% of R2. Of a real MiSeq 2×250 V4 run (mothur's
MiSeq SOP data, Kozich et al. 2013) it drops 16.5% and 34%. `[design] mean_quality = 37` gives 15% and 19%.

The errors inside the reads sdm keeps are set apart from the qualities, by `[design] calibration`. The default, 0.3,
gives the real run's error level: 0.14 reads one substitution from the most abundant sequences per read of theirs
(`seeding.py --error_only`; its mock 0.10). MSv3's own calibration, 1.5, gives 0.43, three times as many.
ART, still available as `[design] read_simulator = art`, made reads that sdm dropped 60% of R1 and 99.9% of R2 even
with its MSv1 profile (its MSv3 profile has Q2 in most of its first cycles).

**Clean twins.** For `[design] clean_replicates` (default replicate 1), each scenario also gets a twin with the same
templates and read counts as perfect reads: no PCR errors, chimeras or sequencing errors. The gap between a dataset
and its twin is what noise costs. What the twin still loses comes from the marker, the depth and lotus3's seeding
rule (`-derepMin`).

## Runs

`[runs]` lists the runs every dataset gets: `-CL vsearch`, `uparse`, `swarm`, `unoise` and `dada2` at lotus3's
defaults, plus `[lotus3] options` (default `-buildPhylo 0`). `[ablations]` adds runs on each scenario's first noisy
replicate: no LULU, no chimera checks, `-derepMin 2:1`, merged reads before clustering. A run that fails, such as
DADA2 without its R packages, is reported and does not stop the rest.

## Scores

- **Truth OTUs.** The inserts (between the primers) of the templates that got at least one read, clustered at 97%
  (`[score] otu_identity`; vsearch `--cluster_size`, by reads). Species whose amplicons share a truth OTU count as
  one unit.
- **Matching.** Each lotus3 OTU is aligned to every truth insert and every simulated chimera. Terminal gaps are not
  counted, so the R1-only representative of an unmerged pair can match its whole insert. An OTU and a truth OTU match
  at 97% to any member, and matches are assigned one to one, best identity first. Identities of 99% and more count as
  equal, and the larger OTU wins, so a large OTU whose representative has a few errors keeps its truth OTU. Assigned
  pairs are TP, leftover OTUs are FP, and leftover truth OTUs are FN.
- **Causes.** Each FP is, checked in this order:
  - a chimera (closer to a simulated chimera than to any template);
  - a variant (at least 99% like a template whose truth OTU another OTU holds: a real copy split off, for example
    where lotus3's 200-base clustering window separates a genome's 16S copies that the whole insert keeps together);
  - a split (the same between 97% and 99%: an error variant split off);
  - noise (at least 90% like a template);
  - or unexplained.

  Each FN is absorbed (a lotus3 OTU matches it but holds another truth OTU) or missed.
- **Further scores.** Exact-sequence F1, per-sample presence F1, species recall, and the share of reads in false OTUs.
- **Breakdowns.** Recall by a truth OTU's reads and by the number of samples it is in. Recall and precision by group:
  Bacteria, Archaea, protists, fungi. Recall by novelty: a truth OTU's best identity to lotus3's reference chimera
  database (`UCHIME_REFDB`). A truth sequence that is in that database makes reference-based steps look better than
  on real data.

`eval_dir` holds `scores.tsv` (one row per run, with wall time and peak memory), `summary.tsv` (mean and SD over
replicates for each scenario, clean or noisy, and run), `recall_by_reads.tsv`, `recall_by_samples.tsv`,
`by_group.tsv`, `recall_by_novelty.tsv` and `failed_runs.tsv`. Each run's folder under `runs/<dataset>/<run>/` lists
every OTU with its status (`otus.tsv`) and every truth OTU with its status (`truth_otus.tsv`).

## The seeding study (`-derepMin`)

lotus3 seeds its OTUs only from sequences that pass the dereplication rule (`-derepMin`, sdm's `-min_derep_copies`):
until sdm 3.68 `8:1,4:2,3:3`, at least 8 reads, or 4 reads over 2 samples, or 3 over 3. [`seeding.py`](seeding.py)
measures what such a rule keeps and drops, and which rule finds the OTUs best:

```bash
python3 benchmarks/seeding.py                      # every simulated dataset of data_dir
python3 benchmarks/seeding.py --real DIR --real_map MAP --real_refs MOCK.fasta --real_mock SAMPLE [--real_thin 0.05,0.2,1]
python3 benchmarks/seeding.py --summary DIR... --out OUT   # the best rule of each dataset; candidate auto formulas
```

sdm runs once per dataset, as lotus3 runs it, but with every unique kept (`-min_derep_copies 1`). Then:
- **composition.tsv**: each unique is a template, an error variant (97% or more like one), a chimera, a contaminant
  or far, by its reads and its samples. This checks the rule's premise that what it drops is noise.
- **error_level.tsv**: the run's numbers as sdm measures them. Parents are the most abundant uniques that are no
  substitution from a more abundant one. The error level is the reads one substitution from the top 100 parents
  (under 1/20 of theirs), per read of theirs. The tail is the reads of parents 101 to 1000 per read of the top 100.
  Also the share of reads in singletons, the concentration of the top parents and sdm's filtering of read 1 and read 2
  (`--error_only`: these numbers alone, from the kept sdm output).
- **rules.tsv**: F1 of the family `X:1,⌈X/2⌉:2,⌈3X/8⌉:3` (X = 8 is the old default) after 97% clustering and a de novo
  chimera check.

The axes are depth (`[design] depths`: datasets thinned read by read), diversity (gut, `mid`, soil), PCR error
(`[design] pcr_error_rate`, a data_dir each), chimeras and contaminants (`contaminant_share`). A real run's mock
(`--real`, e.g. mothur's MiSeq SOP data with `HMP_MOCK.v35.fasta`, or the mockrobiota mocks; `--real_thin` for
shares of its reads) gives the same composition, error level and rule sweep against the mock's strains.

### Results (November 2026) and `-derepMin auto`

135 simulated datasets (gut, mid and soil; 30 samples at 10,000 to 416,000 read pairs a sample; PCR error 2e-6 to
4e-5 a base and cycle; error calibration 0.3 and 1.5; contaminants 0 to 2%) and 8 real ones (mothur's SOP mock,
mockrobiota mock-12 and mock-16 thinned to 4,000 to 1.5 million reads):

- The premise holds only in part. Singletons are where most far noise sits (the SOP mock from every unique: 43 OTUs,
  23 of them false; from uniques of 2 reads or more: 2 false). But error variants, the bulk of the uniques at every
  read count, end up in their template's OTU at 97% anyway. Chimeras can't be told apart by their read counts.
- The error level doesn't move the best rule. Neither PCR error nor sequencing error changed which X won.
- Diversity and depth do. Diverse runs (mid, soil) want X = 2 at every depth. The old default lost them 0.05 F1 on
  average (up to 0.11). Simple runs want more reads as depth grows: gut at 100,000 reads a sample 4 to 8, at 416,000
  up to 48; mocks 8 at 7,000 reads, 48 at 30,000. Their false OTUs are contaminants and cross-talk (real taxa outside
  the mock, 100% matches in GTDB), which pass a low rule once the run is deep enough.
- The tail separates the communities and errors hardly move it: mocks 0.002-0.02, gut 0.04-0.07, mid 0.16-0.27, soil
  0.39-0.41. The share of reads in the top parents doesn't: errors lower it, and a gut is as concentrated as a mock.

sdm 3.68's `-min_derep_copies auto` (lotus3's default `-derepMin auto`) takes X = 6 √(depth / 10,000) × 0.01 / tail
(tail at least 0.005; depth: mean reads a sample after sdm's filtering), rounded and kept between 2 and 32. F1 lost
to each dataset's best rule:

| rule | simulated, mean | simulated, worst | real, mean | real, worst |
| --- | --- | --- | --- | --- |
| `8:1,4:2,3:3` (old default) | 0.048 | 0.107 | 0.032 | 0.076 |
| `2:1` | 0.0007 | 0.014 | 0.093 | 0.220 |
| auto | 0.0008 | 0.015 | 0.012 | 0.050 |

Real lotus3 runs (`-CL vsearch`, no LULU, no reference chimera check; 0.5% contaminants, PCR error 1e-5) agree:

| dataset | auto rule | F1 auto | F1 `8:1,4:2,3:3` |
| --- | --- | --- | --- |
| soil, 10,000 reads a sample | `2:1` | 0.803 | 0.714 |
| gut, 25,000 | `2:1` | 0.872 | 0.856 |
| gut, 100,000 | `4:1,2:2` | 0.860 | 0.854 |

These runs needed a lotus3 fix. Its VSEARCH de novo chimera check got the OTUs without `;size=` abundances, so it
found no chimeras at all. A lower rule then let hundreds of chimeric OTUs through (gut, 25,000: F1 0.625 with `2:1`).
Runs with `-CL vsearch`, swarm or CD-HIT whose chimera check ran in VSEARCH were affected, whatever the rule.

The fit was for 97% OTUs (UPARSE, VSEARCH: lotus3's defaults). Swarm, UNOISE3 and DADA2 weren't studied.

### What else costs F1 (November 2026)

Ablations of real lotus3 runs (`-CL vsearch`, `-derepMin auto`, no LULU, no reference chimera check), F1:

| dataset | default | `-mergePreClusterReads 1` | `-chim_skew 16` | no chimera check |
| --- | --- | --- | --- | --- |
| gut, 100,000 reads a sample | 0.860 | 0.871 | 0.851 | 0.564 |
| gut, 25,000 | 0.872 | 0.892 | 0.866 | 0.625 |
| mid, 25,000 | 0.907 | 0.924 | 0.902 | 0.665 |
| soil, 10,000 | 0.803 | 0.843 | 0.801 | 0.790 |
| soil, 50,000 | 0.857 | 0.896 | 0.860 | 0.820 |

- Abundant OTUs were lost after seeding, not before: every missed truth OTU with 10 reads or more was a seed. lotus3
  clustered read 1's first 200 bases (sdm's `TruncateSequenceLength`), while an OTU is a 97% cluster over the whole
  amplicon. Over 200 bases, species merge and single OTUs split. Clustering the merged pairs fixes most of it.
  - Near-duplicate false OTUs in soil fall from 69 to 17.
  - Recall of truth OTUs with 2-9 reads rises from 0.75 to 0.83.
  - 4-7% more reads are kept, and the error level halves (merging corrects the overlap).
  - Fungi and protists, whose 550-630 bp inserts don't merge, keep their recall.
  - lotus3 now merges by default for VSEARCH and UPARSE (USEARCH >= 9) with paired Illumina reads.
  - UPARSE, merged pairs alone, loses every taxon whose pairs don't merge: soil's fungi and protists fall from recall
    0.5-1 to 0. Its unmerged pairs can't simply go in with the merged ones: `cluster_otus` needs one input sorted by
    size, and it counts terminal gaps as differences, so a 200-base read 1 and its own merged pair would make two OTUs.
    lotus3 therefore handles them apart (`uparse_add_unmerged`). VSEARCH searches each unmerged read 1 against the
    merged OTUs, ignoring terminal gaps; a hit joins its OTU. A second UPARSE run clusters the rest into OTUs of
    their own, with the merged OTUs, cut to read 1's length, as chimera parents only. Without those parents, gut and
    mid gained 4-8 new OTUs that were mostly chimeras. F1 with usearch 12:

    | dataset | unmerged (old default) | merged only | merged + unmerged pairs (new default) |
    | --- | --- | --- | --- |
    | gut, 100,000 | 0.835 | 0.867 | 0.866 |
    | gut, 25,000 | 0.849 | 0.872 | 0.872 |
    | mid, 25,000 | 0.882 | 0.919 | 0.919 |
    | soil, 10,000 | 0.787 | 0.802 | 0.811 |
    | soil, 50,000 | 0.844 | 0.863 | 0.870 |

    Soil's eukaryotes keep their unmerged recall (fungi 2 of 4 and 4 of 4, protists 5 of 8 and 10 of 12). Of gut's
    1,190 unmerged read 1s at 25,000 reads a sample, 1,186 joined a merged OTU and none made a new one. In soil 45-51
    new OTUs came from them.
- The de novo chimera check is essential (gut: F1 0.56 without it). A stricter skew (`-chim_skew 16`) keeps a few
  more real OTUs but lets more chimeras through.
- Contaminants and cross-talk are most of gut's remaining false OTUs (43 of 51). They sit in more samples at a lower,
  more even abundance than true OTUs, but too close to rare true taxa for an abundance or prevalence cutoff. The best
  cutoff helped gut at 100,000 reads by 0.017 and cost mid and soil more. Removing them needs negative controls.
- Soil's recall is bounded by its data: 365 of its 2,030 truth OTUs have one read at 10,000 reads a sample.
- The soil scenario has few eukaryotes (12 truth OTUs at 10,000 reads): 515F/926R amplifies little 18S in silico.
  Protists and fungi need a scenario of their own (18S or ITS primers).

## Tests

```bash
python3 -m unittest discover -s benchmarks
```

The tests cover the in-silico PCR, the community and PCR model, the GTDB and Eukore readers, and the scoring of a
made-up run. The tests that need vsearch or ART are skipped when those tools are missing.
