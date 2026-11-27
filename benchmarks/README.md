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
| 1 | `download.py` | a download node (1-2 cores) | GTDB's metadata and 16S sequences, Eukore (if fetched), the `lotus3-bench` environment (ART, vsearch): `db_dir` |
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
ART (`art_illumina -amp -p`) then sequences every molecule once.

The default error profile is **MSv1**, not MSv3. ART's MSv3 profile has Q2 in most of its first cycles: only 14% of
R1s kept an intact primer, and sdm accepted 0.9% of them. With MSv1, 97% of R1 primers are intact, with about 1
expected error per R1 and 3.9 per R2. The error profile is the assumption that moves the scores most. To match a
real run, build ART profiles from it with `art_profiler_illumina` and set `[design] art_options = -1 R1.txt -2 R2.txt`.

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
  at 97% to any member, and matches are assigned one to one, best identity first. Assigned pairs are TP, leftover
  OTUs are FP, and leftover truth OTUs are FN.
- **Causes.** Each FP is a split, a chimera, noise (at least 90% like a template) or unexplained. Each FN is absorbed
  (a lotus3 OTU matches it but holds another truth OTU) or missed.
- **Further scores.** Exact-sequence F1, per-sample presence F1, species recall, and the share of reads in false OTUs.
- **Breakdowns.** Recall by a truth OTU's reads and by the number of samples it is in. Recall and precision by group:
  Bacteria, Archaea, protists, fungi. Recall by novelty: a truth OTU's best identity to lotus3's reference chimera
  database (`UCHIME_REFDB`). A truth sequence that is in that database makes reference-based steps look better than
  on real data.

`eval_dir` holds `scores.tsv` (one row per run, with wall time and peak memory), `summary.tsv` (mean and SD over
replicates for each scenario, clean or noisy, and run), `recall_by_reads.tsv`, `recall_by_samples.tsv`,
`by_group.tsv`, `recall_by_novelty.tsv` and `failed_runs.tsv`. Each run's folder under `runs/<dataset>/<run>/` lists
every OTU with its status (`otus.tsv`) and every truth OTU with its status (`truth_otus.tsv`).

## Tests

```bash
python3 -m unittest discover -s benchmarks
```

The tests cover the in-silico PCR, the community and PCR model, the GTDB and Eukore readers, and the scoring of a
made-up run. The tests that need vsearch or ART are skipped when those tools are missing.
