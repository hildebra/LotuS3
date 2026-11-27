"""Tests of the benchmark's scripts: python3 -m unittest discover -s benchmarks (or pytest benchmarks/).

The in-silico PCR, the community and PCR model, the GTDB and Eukore readers on small made-up files, the matching
and scores, and the configuration and stamps. The scoring test needs vsearch and the sample test ART (on the PATH or
from bench.conf); they are skipped without them.
"""
import gzip
import json
import os
import random
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import common  # noqa: E402
import community  # noqa: E402
import design  # noqa: E402
import evaluate  # noqa: E402
import simulate  # noqa: E402
import sources  # noqa: E402

F = design.PRIMERS["515F"]
R = design.PRIMERS["806R"]
F_OLIGO = "GTGCCAGCAGCCGCGGTAA"    # one oligo of 515F
R_OLIGO = "GGACTACCAGGGTATCTAAT"   # one oligo of 806R


def random_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def amplicon_template(rng, insert_len=253):
    insert = random_seq(rng, insert_len)
    return insert, random_seq(rng, 30) + F_OLIGO + insert + common.revcomp(R_OLIGO) + random_seq(rng, 30)


class TempDir(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="lotus3_bench_test_")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)


class TestPcr(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(1)
        self.pcr = sources.Pcr(F, R, 3, 250, 450)

    def test_amplifies_both_strands(self):
        insert, seq = amplicon_template(self.rng)
        for template in (seq, common.revcomp(seq)):
            got = self.pcr.amplify(template)
            self.assertIsNotNone(got)
            self.assertEqual(got["insert"], insert)
            self.assertEqual(got["forward"], F_OLIGO)
            self.assertEqual(got["reverse"], common.revcomp(R_OLIGO))
            self.assertEqual((got["forward_mm"], got["reverse_mm"]), (0, 0))
            self.assertEqual(got["amplicon_length"], len(F_OLIGO) + len(insert) + len(R_OLIGO))

    def test_mismatches_and_three_prime_end(self):
        insert = random_seq(self.rng, 253)
        tail = common.revcomp(R_OLIGO)
        three = "CAT" + F_OLIGO[3:]  # 3 mismatches at the 5' end: taken
        got = self.pcr.amplify("AAAA" + three + insert + tail + "AAAA")
        self.assertIsNotNone(got)
        self.assertEqual(got["forward_mm"], 3)
        four = "CACA" + F_OLIGO[4:]  # 4 mismatches (515F's 4th base is Y): not taken
        self.assertIsNone(self.pcr.amplify("AAAA" + four + insert + tail + "AAAA"))
        last = F_OLIGO[:-1] + "C"  # a mismatch at the 3'-most base: not taken
        self.assertIsNone(self.pcr.amplify("AAAA" + last + insert + tail + "AAAA"))

    def test_mismatched_oligo_is_a_primer_variant(self):
        insert = random_seq(self.rng, 253)
        site = "CTG" + F_OLIGO[3:]  # the template differs; the amplicon carries a 515F oligo
        got = self.pcr.amplify("AAAA" + site + insert + common.revcomp(R_OLIGO) + "AAAA")
        sets = sources.primer_sets(F)
        self.assertTrue(all(b in s for b, s in zip(got["forward"], sets)))

    def test_length_range_and_ambiguity(self):
        insert, seq = amplicon_template(self.rng, insert_len=600)
        self.assertIsNone(self.pcr.amplify(seq))
        insert = random_seq(self.rng, 120) + "N" + random_seq(self.rng, 132)
        self.assertIsNone(self.pcr.amplify("AA" + F_OLIGO + insert + common.revcomp(R_OLIGO) + "AA"))


class TestCommunity(unittest.TestCase):
    SC = dict(samples=20, core_prevalence="0.8,1.0", prevalence_beta="1.2,2.5", abundance_sigma=1.2,
              sample_sigma=0.8, core_boost=1.5, prevalence_link=2.0, pairs=1000, depth_sigma=0.3)

    def species(self):
        return [dict(name=f"s{i}", core=i < 5, kind="prokaryote") for i in range(50)]

    def test_community_is_reproducible_and_complete(self):
        a = community.draw_community(random.Random(3), self.species(), self.SC)
        b = community.draw_community(random.Random(3), self.species(), self.SC)
        self.assertEqual([s["abundance"] for s in a], [s["abundance"] for s in b])
        for sp in a:
            self.assertTrue(sp["abundance"], "every species is in a sample")
            if sp["core"]:
                self.assertGreaterEqual(sp["prevalence"], 0.8)

    def test_weights_follow_templates(self):
        sp = community.draw_community(random.Random(4), self.species()[:2], self.SC)
        sp[1]["kind"] = "protist"
        templates_of = {"s0": ["a", "b"], "s1": ["c", "d"]}
        sample = next(iter(set(sp[0]["abundance"]) & set(sp[1]["abundance"])), None)
        if sample is None:
            self.skipTest("no shared sample for this seed")
        w = dict(community.template_weights(sp, templates_of, sample))
        self.assertAlmostEqual(w["a"], sp[0]["abundance"][sample])          # a prokaryote: each copy its abundance
        self.assertAlmostEqual(w["c"] * 2, sp[1]["abundance"][sample])      # a eukaryote: split over its records

    def test_pcr_errors(self):
        rng = random.Random(5)
        insert = random_seq(rng, 250)
        self.assertEqual({s for s, _ in community.pcr_reads(rng, insert, 100, 50, 30, 0.0, 0.05)}, {insert})
        reads = community.pcr_reads(rng, insert, 20000, 2000, 30, 1e-4, 0.0)
        self.assertEqual(len(reads), 20000)
        share = sum(1 for s, e in reads if e) / len(reads)
        self.assertTrue(0.2 < share < 0.45, share)  # about 30 x 250 x 1e-4 / 2 = 0.375 of reads hold an error
        self.assertTrue(all(len(s) == 250 for s, _ in reads))  # substitutions only

    def test_chimeras(self):
        rng = random.Random(6)
        shared = random_seq(rng, 150)
        a = random_seq(rng, 50) + shared + random_seq(rng, 50)  # parents alike in the middle alone
        b = random_seq(rng, 50) + shared + random_seq(rng, 50)
        joined = community.chimera(rng, a, b)
        self.assertIsNotNone(joined)
        seq, i = joined
        self.assertTrue(seq.startswith(a[:i]))
        self.assertTrue(b.endswith(seq[i:]))
        templates = {"t1": dict(insert=a, forward="F", reverse="R", species="x"),
                     "t2": dict(insert=b, forward="F", reverse="R", species="y"),
                     "t3": dict(insert=a, forward="F", reverse="R", species="x")}
        made = community.make_chimeras(rng, 30, {"t1": 10, "t2": 10, "t3": 5}, templates, 3.0)
        self.assertLessEqual(sum(c["reads"] for c in made), 30)
        for c in made:
            self.assertNotEqual(*[templates[t]["species"] for t in c["parents"].split(",")])

    def test_poisson_mean(self):
        rng = random.Random(7)
        for lam in (0.3, 4.0, 80.0):
            mean = sum(community.poisson(rng, lam) for _ in range(4000)) / 4000
            self.assertAlmostEqual(mean, lam, delta=0.1 * lam + 0.05)


class TestSources(TempDir):
    def write(self, rel, text, gz=False):
        path = os.path.join(self.tmp, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with (gzip.open(path, "wt") if gz else open(path, "w")) as fh:
            fh.write(text)
        return path

    def test_gtdb(self):
        head = "accession\tcheckm2_completeness\tcheckm2_contamination\tgtdb_taxonomy\tncbi_assembly_level\t" \
               "ncbi_isolation_source\tssu_count\n"
        tax = "d__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G {}"
        rows = [("RS_GCF_1.1", 99, 0, tax.format("a"), "Contig", "human feces", 2),
                ("RS_GCF_2.1", 99, 0, tax.format("a"), "Complete Genome", "soil", 7),
                ("GB_GCA_3.1", 95, 1, tax.format("b"), "Scaffold", "forest soil", 1),
                ("GB_GCA_4.1", 50, 1, tax.format("c"), "Scaffold", "soil", 1),   # too incomplete
                ("GB_GCA_5.1", 99, 1, tax.format("d"), "Scaffold", "soil", 0)]   # no 16S
        text = head + "".join("\t".join(map(str, r)) + "\n" for r in rows)
        self.write("gtdb/bac120_metadata_r232.tsv.gz", text, gz=True)
        self.write("gtdb/ar53_metadata_r232.tsv.gz", head, gz=True)
        self.write("gtdb/genomic_files_all/ssu_all_r232.fna.gz",
                   ">RS_GCF_1.1~c1 x\nACGT\nACGT\n>RS_GCF_1.1~c1-#1 x\nAAAA\n>GB_GCA_3.1~c9 x\nCCCC\n", gz=True)
        conf_path = self.write("bench.conf", f"[databases]\ngtdb = {self.tmp}/gtdb\n")
        paths = sources.gtdb_paths(common.Config(conf_path))
        species = sources.gtdb_species(paths)
        self.assertEqual(sorted(species), ["G a", "G b"])
        gut = sources.prokaryote_pool(species, design.GUT_REGEX, design.HUMAN_REGEX)
        self.assertEqual(gut[0]["name"], "G a")
        self.assertEqual(gut[0]["genome"], "RS_GCF_1.1")  # its gut genome, not its better soil one
        self.assertEqual(gut[0]["score"], 4)               # one gut genome, human: 1 + 3
        soil = [p for p in sources.prokaryote_pool(species, design.SOIL_REGEX) if p["habitat"]]
        self.assertEqual({p["name"] for p in soil}, {"G a", "G b"})
        self.assertEqual(next(p for p in soil if p["name"] == "G a")["genome"], "RS_GCF_2.1")
        padding = sources.prokaryote_pool(species, design.SOIL_REGEX, "", design.GUT_REGEX)
        self.assertEqual({p["name"] for p in padding}, {"G b"})  # G a has a gut genome
        copies = sources.ssu_copies(paths["ssu"], {"RS_GCF_1.1"})
        self.assertEqual(copies, {"RS_GCF_1.1": [("RS_GCF_1.1~c1", "ACGTACGT"), ("RS_GCF_1.1~c1-#1", "AAAA")]})

    def test_eukore(self):
        pkg = os.path.join(self.tmp, "Eukore_test")
        self.write("Eukore_test/manifest.json", json.dumps({"format": 7}))
        self.write("Eukore_test/species.tsv",
                   "taxid\tname\tgroup\tncbi_lineage\teukaryome\n"
                   "1\tFungus one\tFungi\tEukaryota;Fungi\tk__Fungi;s__Fungus_one\n"
                   "2\tCiliate two\tAlveolata\tEukaryota;;Ciliophora\t-\n"
                   "3\tWorm three\tMetazoa\tEukaryota;Metazoa\t-\n")
        rec = "record\tspecies_taxid\ttaxid\tsource\tregions\tconfidence\ttype\trank\n"
        rows = [("g1", 1, 1, "genome", "18S:0-8,ITS1:8-12", "medium", 1, "species"),
                ("g2", 1, 1, "EUKARYOME", "18S:2-10", "high", 1, "species"),
                ("g3", 1, 1, "EUKARYOME", "18S:0-8", "high", 2, "species"),
                ("g4", 1, 1, "EUKARYOME", "18S:0-8", "low", 3, "species"),
                ("c1", 2, 2, "EUKARYOME", "18S:0-6", "unverified", 1, "species"),
                ("c2", 2, 99, "EUKARYOME", "18S:0-6", "high", 1, "genus"),
                ("w1", 3, 3, "genome", "18S:0-8", "high", 1, "species")]
        self.write("Eukore_test/rrna/records.tsv", rec + "".join("\t".join(map(str, r)) + "\n" for r in rows))
        self.write("Eukore_test/rrna/records.fna.gz",
                   "".join(f">{r[0]}\nAACCGGTTAACCGG\n" for r in rows), gz=True)
        self.assertIsNone(sources.eukore_check(pkg))
        pool = sources.eukaryote_pool(pkg, {"Fungi"}, {"Metazoa"}, 2)
        by_name = {p["name"]: p for p in pool}
        self.assertEqual(set(by_name), {"Fungus one", "Ciliate two"})
        self.assertEqual(by_name["Fungus one"]["kind"], "fungi")
        self.assertEqual(by_name["Ciliate two"]["kind"], "protist")
        # one record per 18S type first, the genome's first; never a low one
        self.assertEqual([r[0] for r in by_name["Fungus one"]["records"]], ["g1", "g3"])
        self.assertEqual([r[0] for r in by_name["Ciliate two"]["records"]], ["c1"])
        seqs = sources.eukore_18s(pkg, {"g1": (0, 8), "g2": (2, 10)})
        self.assertEqual(seqs, {"g1": "AACCGGTT", "g2": "CCGGTTAA"})


class TestScores(unittest.TestCase):
    def test_greedy_and_f1(self):
        edges = [(-100.0, "o1", "t1"), (-99.0, "o2", "t1"), (-98.0, "o2", "t2"), (-97.5, "o3", "t2")]
        self.assertEqual(evaluate.greedy(edges), {"o1": "t1", "o2": "t2"})
        p, r, f = evaluate.f1(8, 2, 8)
        self.assertAlmostEqual(p, 0.8)
        self.assertAlmostEqual(r, 0.5)
        self.assertAlmostEqual(f, 2 * 0.8 * 0.5 / 1.3)
        self.assertEqual(evaluate.f1(0, 0, 0), (0.0, 0.0, 0.0))

    def test_bins(self):
        self.assertEqual([evaluate.read_bin(n) for n in (1, 2, 9, 10, 999, 1000)],
                         ["1", "2-9", "2-9", "10-99", "100-999", ">=1000"])
        self.assertEqual([evaluate.sample_bin(n) for n in (1, 3, 4, 11)], ["1", "2-3", "4-10", ">=11"])
        self.assertEqual([evaluate.novelty_bin(x) for x in (None, 99.5, 98.0, 90.0)],
                         ["no ref", ">=99%", "97-99%", "<97%"])


class TestCommon(TempDir):
    def test_config_paths_and_items(self):
        path = os.path.join(self.tmp, "sub", "bench.conf")
        os.makedirs(os.path.dirname(path))
        with open(path, "w") as fh:
            fh.write("[paths]\ndata_dir = data\n[runs]\nb = -CL swarm\na = -CL vsearch\n[gut]\nsamples = 5\n")
        conf = common.Config(path)
        self.assertEqual(conf.data_dir(), os.path.join(self.tmp, "sub", "data"))
        self.assertEqual(conf.results_dir(), os.path.join(self.tmp, "sub", "data", "lotus3_results"))
        self.assertEqual([k for k, _ in conf.items("runs")], ["b", "a"])
        self.assertEqual(design.scenario(conf, "gut")["samples"], 5)
        self.assertEqual(design.scenario(conf, "soil")["samples"], 30)
        self.assertEqual([u[0] for u in design.units(conf)], ["gut"] * 3 + ["soil"] * 3)

    def test_chunks_partition(self):
        names = [f"d{i}/r{j}" for i in range(7) for j in range(5)]
        seen = [n for k in range(1, 5) for n in names if common.in_chunk(n, f"{k}/4")]
        self.assertEqual(sorted(seen), sorted(names))
        self.assertTrue(common.selected("gut_r1/vsearch", "soil_*,gut_r1/*"))
        self.assertFalse(common.selected("gut_r2/vsearch", "soil_*,gut_r1/*"))

    def test_stamps(self):
        stamps = common.Stamps(self.tmp)
        self.assertEqual(stamps.check("a/b", {"v": 1}), (False, "not done"))
        stamps.mark("a/b", {"v": 1})
        self.assertEqual(stamps.check("a/b", {"v": 1}), (True, ""))
        done, why = stamps.check("a/b", {"v": 2})
        self.assertFalse(done)
        self.assertIn("v: 1 -> 2", why)

    def test_revcomp_and_fasta(self):
        self.assertEqual(common.revcomp("ACGTRYN"), "NRYACGT")
        path = os.path.join(self.tmp, "x.fna.gz")
        common.write_fasta(path, [("a", "ACGT"), ("b", "GG")], width=3)
        self.assertEqual(list(common.read_fasta(path)), [("a", "ACGT"), ("b", "GG")])
        self.assertEqual(list(common.read_fasta(path, wanted={"b"})), [("b", "GG")])


def _tool(name):
    return common.Config().tool(name, required=False)


@unittest.skipUnless(_tool("vsearch"), "vsearch not found")
class TestEvaluateRun(TempDir):
    """A made-up dataset and lotus3 output: true OTUs, variants, a split, chimeras, noise; a missed truth OTU."""

    def test_score(self):
        rng = random.Random(11)
        t1, t2, t3 = (random_seq(rng, 250) for _ in range(3))

        def sub(seq, positions):  # seq with a substitution at each position
            return "".join(("A" if b != "A" else "C") if i in positions else b for i, b in enumerate(seq))

        t1b = sub(t1, {100})  # t1's second copy, one difference
        ds = os.path.join(self.tmp, "ds")
        os.makedirs(os.path.join(ds, "truth"))
        samples = ["S1", "S2"]
        with open(os.path.join(ds, "dataset.json"), "w") as fh:
            json.dump(dict(samples=samples), fh)
        templates = [("T1", "sp1", t1, (50, 10)), ("T1b", "sp1", t1b, (40, 0)), ("T2", "sp2", t2, (30, 30)),
                     ("T3", "sp3", t3, (0, 1))]
        common.write_tsv(os.path.join(ds, "truth", "templates.tsv"), [
            dict(template=t, species=s, kind="prokaryote", group="Bacteria", domain="Bacteria")
            for t, s, _, _ in templates])
        common.write_tsv(os.path.join(ds, "truth", "template_counts.tsv"), [
            dict(template=t, S1=c[0], S2=c[1]) for t, _, _, c in templates], ["template", "S1", "S2"])
        common.write_fasta(os.path.join(ds, "truth", "inserts.fna"), [(t, s) for t, _, s, _ in templates])
        chim = t1[:120] + t2[120:]
        near_chim = sub(t2, {205, 215, 235, 245})  # a chimera of t2 and a close relative: 98.4% like t2
        common.write_fasta(os.path.join(ds, "truth", "chimeras.fna"), [("CS1_1", chim), ("CS1_2", near_chim)])
        run = os.path.join(self.tmp, "run")
        os.makedirs(run)
        noise = sub(t2, set(range(0, 250, 15)))  # ~93% like t2
        otus = [("OTU1", t1, (88, 9)),                    # TP: T1 (ties with its exact copy OTU3; larger)
                ("OTU2", t2[:230], (29, 31)),             # variant: exact, but OTU7 is larger and 99.2%
                ("OTU3", t1b, (2, 0)),                    # variant: T1b exact, T1's truth OTU held by OTU1
                ("OTU4", chim, (5, 0)),                   # chimera
                ("OTU5", noise, (1, 0)),                  # noise
                ("OTU6", near_chim, (4, 0)),              # chimera, though at 98.4% to T2 (checked before split)
                ("OTU7", sub(t2, {10, 60}), (300, 200)),  # TP: T2 at 99.2%, the largest
                ("OTU8", sub(t1, {20, 40, 60, 80}), (3, 0))]  # split: 98.4% to T1
        common.write_fasta(os.path.join(run, "OTU.fna"), [(o, s) for o, s, _ in otus])
        with open(os.path.join(run, "OTU.txt"), "w") as fh:
            fh.write("OTU\tS1\tS2\n" + "".join(f"{o}\t{c[0]}\t{c[1]}\n" for o, _, c in otus))
        truth = evaluate.Truth(ds, os.path.join(self.tmp, "cache"), _tool("vsearch"), 1, 0.97, "")
        self.assertEqual(len(truth.otus), 3)  # T1 and T1b one truth OTU
        score, rows = evaluate.score_run(truth, run, os.path.join(self.tmp, "work"), _tool("vsearch"), 1, 0.97)
        self.assertEqual((score["tp"], score["fp"], score["fn"]), (2, 6, 1))
        self.assertEqual({k: score["fp_" + k] for k in ("chimera", "variant", "split", "noise", "unexplained")},
                         dict(chimera=2, variant=2, split=1, noise=1, unexplained=0))
        status = {r["otu"]: r["status"] for r in common.read_tsv(os.path.join(self.tmp, "work", "otus.tsv"))}
        self.assertEqual((status["OTU1"], status["OTU7"], status["OTU2"]), ("TP", "TP", "variant"))
        self.assertEqual(score["fn_missed"], 1)
        # exact units T1, T1b, T2, T3: OTU1 is T1, OTU3 is T1b, OTU2 T2's first 230 bases (terminal gaps not counted)
        self.assertEqual(score["exact_tp"], 3)
        statuses = {r["truth_otu"]: r["status"] for r in rows}
        self.assertIn("missed", statuses.values())
        tables = evaluate.breakdowns(rows, score["group_fp"])
        self.assertEqual(sum(r["truth_otus"] for r in tables["recall_by_reads"]), 3)


class TestSimulateSample(TempDir):
    """One sample's molecules and reads, by each read simulator found (simulate_metagenomes, ART), and its clean
    twin's perfect reads."""

    def run_sample(self, simulator):
        rng = random.Random(12)
        templates = {}
        for i in range(3):
            insert = random_seq(rng, 253)
            templates[f"T{i}"] = dict(id=f"T{i}", species=f"sp{i}", insert=insert, forward=F_OLIGO,
                                      reverse=common.revcomp(R_OLIGO))
        simulate._init_worker(templates)
        reads, clean, mol = (os.path.join(self.tmp, simulator, x) for x in ("reads", "clean", "mol"))
        for d in (reads, clean, mol):
            os.makedirs(d)
        settings = dict(design.GLOBAL, chimera_rate=0.1, read_simulator=simulator)
        job = dict(sample="S01", depth=300, seed=5, weights=[("T0", 5.0), ("T1", 2.0), ("T2", 1.0)],
                   settings=settings, art=_tool("art"), tmp=os.path.join(self.tmp, simulator, "tmp"), reads=reads,
                   molecules=mol, clean_reads=clean)
        res = simulate.simulate_sample(job)
        if simulator == "protal":
            simulate.protal_reads(_tool("simulate_metagenomes"), settings, ["S01"], {"S01": res["fasta"]}, reads, 9,
                                  1, os.path.join(self.tmp, "reads.log"))
        self.assertEqual(res["reads"], 300)
        self.assertEqual(sum(res["counts"].values()) + sum(c["reads"] for c in res["chimeras"]), 300)
        self.assertEqual(sum(res["clean_counts"].values()), 300)
        for folder, ext in ((reads, simulate.READ_EXT[simulator]), (clean, simulate.READ_EXT["perfect"])):
            for k in (1, 2):
                with gzip.open(os.path.join(folder, f"S01_R{k}{ext}"), "rt") as fh:
                    self.assertEqual(sum(1 for _ in fh) // 4, 300)
        with gzip.open(os.path.join(clean, f"S01_R1{simulate.READ_EXT['perfect']}"), "rt") as fh:
            next(fh)
            self.assertTrue(next(fh).startswith(F_OLIGO))

    @unittest.skipUnless(_tool("simulate_metagenomes"), "simulate_metagenomes not found")
    def test_protal_reads(self):
        self.run_sample("protal")

    @unittest.skipUnless(_tool("art"), "ART not found")
    def test_art_reads(self):
        self.run_sample("art")


class TestSeeding(unittest.TestCase):
    """The seeding study's run numbers (as sdm 3.68 measures them for -min_derep_copies auto) and rule family."""

    def test_error_level_and_tail(self):
        import seeding
        rng = random.Random(5)
        seqs = [random_seq(rng, 150) for _ in range(120)]
        # 120 parents (1000 reads down to 881) over 2 samples, an error of the first (10 reads, under 1000/20) and a
        # second copy of the second (100 reads: neither an error nor a parent)
        uniques = [(f"p{i}", s, {0: 1000 - i - (1000 - i) // 2, 1: (1000 - i) // 2}) for i, s in enumerate(seqs)]
        error = seqs[0][:40] + ("A" if seqs[0][40] != "A" else "C") + seqs[0][41:]
        copy = seqs[1][:70] + ("A" if seqs[1][70] != "A" else "C") + seqs[1][71:]
        uniques += [("copy", copy, {0: 100}), ("error", error, {1: 10})]
        e = seeding.error_level(uniques)
        top = sum(1000 - i for i in range(100))
        self.assertEqual((e["parents"], e["wide_parents"], e["uniques"]), (100, 120, 122))
        self.assertAlmostEqual(e["one_substitution_per_read"], 10 / top)
        self.assertAlmostEqual(e["tail"], sum(1000 - i for i in range(100, 120)) / top)

    def test_family(self):
        import seeding
        self.assertEqual(seeding.family(8), [(8, 1), (4, 2), (3, 3)])
        self.assertEqual(seeding.family(2), [(2, 1), (1, 2), (1, 3)])
        self.assertTrue(seeding.passes(seeding.family(8), 3, 3))
        self.assertFalse(seeding.passes(seeding.family(8), 7, 1))


if __name__ == "__main__":
    unittest.main()
