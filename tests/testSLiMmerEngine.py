#Tests of the SLiMmer engine (--engine slimmer): the commands written for a tree, the fitness table, refused options,
#and the output step. Most tests run against tests/fake_slimmer.py, a stand-in that writes SLiMmer's files. The
#integration tests at the end need the real slimmer binary (SLIMMER=/path/to/slimmer, or slimmer on the PATH) and are
#skipped without it. Run from the repository root: python -m pytest tests/testSLiMmerEngine.py

import unittest, os, sys, re, json, csv, shutil, subprocess, tempfile, gzip
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)
from utils import engineOutputs, engineRunner, fitnessTable

FAKE = os.path.join(ROOT, "tests", "fake_slimmer.py")
STATIONARY = os.path.join(ROOT, "Examples", "Ex_1_Default_Simulation", "stationary_distributions.csv")
TREE = "((A:20,B:30):10,(C:15,D:25):25);\n"
YAML = """A:
    n: 80
B:
    v: 1.0e-4
C:
    ps:
        profile_positions:
            - 2
            - 3
        new_profile_nums:
            - 15
            - 40
"""


def real_slimmer():
    path = os.environ.get("SLIMMER") or shutil.which("slimmer")
    if path and subprocess.run([path, "--version"], capture_output=True, text=True).stdout.startswith("SLiMmer"):
        return path
    return None


def run_slimtree(workdir, args, slimmer):
    os.makedirs(workdir, exist_ok=True)
    with open(os.path.join(workdir, "tree.txt"), "w") as fh:
        fh.write(TREE)
    with open(os.path.join(workdir, "d.yaml"), "w") as fh:
        fh.write(YAML)
    return subprocess.run([sys.executable, os.path.join(ROOT, "SLiMTree.py"), "tree.txt", STATIONARY] + args +
                          ["--engine", "slimmer", "--slimmer", slimmer], cwd=workdir, capture_output=True, text=True)


def specs_of(workdir):
    run_dir = os.path.join(workdir, "slimmerRuns")
    specs = []
    for name in sorted(os.listdir(run_dir)):
        if name.endswith(".branch.json"):
            with open(os.path.join(run_dir, name)) as fh:
                specs.append(json.load(fh))
    return {s["pop_name"]: s for s in specs}


def option(cmd, name):
    return cmd[cmd.index(name) + 1] if name in cmd else None


class testEngineCommands(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        os.chmod(FAKE, 0o755)
        cls.tmp = tempfile.mkdtemp()
        cls.workdir = os.path.join(cls.tmp, "run")
        cls.result = run_slimtree(cls.workdir, ["-n", "50", "-b", "1", "-g", "30", "-v", "1e-3", "-c", "-S", "-P", "-k", "all",
                                                "-d", "d.yaml", "--jobs", "2", "--takeover_every", "6"], FAKE)
        cls.specs = specs_of(cls.workdir)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_run_succeeds(self):
        self.assertEqual(self.result.returncode, 0, self.result.stderr)
        self.assertEqual(len(self.specs), 7)

    def test_root_and_children(self):
        for pop, s in self.specs.items():
            cmd = s["command"]
            burn = int(option(cmd, "--burnin-gens"))
            self.assertEqual(int(option(cmd, "--gens")) + burn, s["end_dist"] - s["dist_from_start"])
            self.assertEqual(s["burn_in"], burn)
            self.assertEqual(s["takeover_every_requested"], 6)
            self.assertEqual(s["takeover_every_effective"], int(option(cmd, "--takeover-every")))
            if s["parent_pop_name"] is None:
                self.assertIsNotNone(option(cmd, "--ancestral"))
                self.assertIsNone(option(cmd, "--load-state"))
                self.assertEqual(burn, 50)   #-b 1 x -n 50
                self.assertEqual(s["takeover_every_effective"], 2)
            else:
                self.assertEqual(burn, 0)
                self.assertEqual(s["takeover_every_effective"], 6)
                self.assertIsNone(option(cmd, "--ancestral"))
                self.assertEqual(option(cmd, "--load-state"), self.specs[s["parent_pop_name"]]["state"])

    def test_branch_values(self):
        by_clade = {s["clade_name"]: s for s in self.specs.values()}
        self.assertEqual(option(by_clade["population_A"]["command"], "--N"), "80")
        self.assertEqual(option(by_clade["population_D"]["command"], "--N"), "50")
        self.assertEqual(option(by_clade["population_B"]["command"], "--mu"), "0.0001")
        self.assertEqual(option(by_clade["population_D"]["command"], "--mu"), "0.001")
        #Below N = 1,000 every branch reproduces diploid individuals (--slimmer_diploid auto)
        self.assertTrue(all("--diploid" in s["command"] for s in self.specs.values()))
        #Only C's profiles shift: its columns file differs from the others', at the shifted codons only
        columns = {c: option(s["command"], "--site-columns") for c, s in by_clade.items()}
        self.assertNotEqual(columns["population_C"], columns["population_D"])
        self.assertEqual(columns["population_A"], columns["population_D"])
        a = open(columns["population_A"]).read().split()
        c = open(columns["population_C"]).read().split()
        self.assertEqual([i for i in range(len(a)) if a[i] != c[i]], [2, 3])
        self.assertEqual((c[2], c[3]), ("15", "40"))

    def test_outputs_written(self):
        nuc = os.path.join(self.workdir, "nuc_FASTA")
        for clade, n in (("population_A", 80), ("population_B", 50), ("population_C", 50), ("population_D", 50)):
            with open(os.path.join(nuc, clade + "_nuc.fasta")) as fh:
                text = fh.read()
            self.assertEqual(len(re.findall(r"^>", text, flags=re.M)), 2 * n)   #-k all writes every copy
            self.assertRegex(text, r"^>Individual<p\d+:i0>, " + clade + ": \n[ACGT]{90}\n")
        for s in self.specs.values():
            for folder, suffix in (("substitutionCountingOutput", "_num_subs.txt"), ("selectionCalculationOutput", "_dNdS.txt"),
                                   ("polymorphicSites", "_polymorphisms.txt"), ("polymorphicSites", "_fixed_sites.txt")):
                self.assertTrue(os.path.exists(os.path.join(self.workdir, folder, s["clade_name"] + suffix)))

    def test_internal_states_deleted(self):
        for s in self.specs.values():
            self.assertEqual(os.path.exists(s["state"]), s["terminal"])

    def test_parameters_record_commands(self):
        with open(os.path.join(self.workdir, "tree_parameters.yaml")) as fh:
            text = fh.read()
        self.assertIn("substitution_count_method: nucleotide takeovers", text)
        self.assertIn("substitution_count_includes_root_burn_in: false", text)
        self.assertIn("dnds_classification: codon amino acids before and after each takeover check", text)
        self.assertIn("engine: slimmer", text)
        self.assertIn("slimmer_version: 1.7.1", text)
        self.assertEqual(text.count("--save-state"), 7)

    def test_table_matches_slim_script(self):
        #The table written for SLiMmer is the FIT_TABLE of the SLiM script for the same run
        workdir = os.path.join(self.tmp, "slim")
        os.makedirs(workdir)
        shutil.copy(os.path.join(self.workdir, "tree.txt"), workdir)
        sys.path.insert(0, ROOT)
        import random, SLiMTree, utils
        random.seed(3); np.random.seed(3)
        old_cwd, old_argv = os.getcwd(), sys.argv
        os.chdir(workdir)
        sys.argv = ["slim-tree", "tree.txt", STATIONARY, "-n", "50", "-g", "30"]
        try:
            st = SLiMTree.SLiMTree.__new__(SLiMTree.SLiMTree)
            params = st.process_fitness(st.read_input())
            clades = utils.cladeReader.cladeReader(params).get_clade_dict_list()
            st.write_slim_code(clades, params)
            params["slimmer_run_dir"] = os.path.join(workdir, "slimmerRuns")
            os.makedirs(params["slimmer_run_dir"])
            writer = utils.writeSLiMmer.writeSLiMmer(params)
            writer.write_shared_files()
        finally:
            os.chdir(old_cwd)
            sys.argv = old_argv
        with open(params["filenames"][0] + "_p1.slim") as fh:
            script = fh.read()
        letters = re.search(r'defineConstant\("AA_LETTERS", c\(([^)]*)\)\)', script).group(1).replace('"', "").split(", ")
        flat = [float(v) for v in re.search(r'defineConstant\("FIT_TABLE", c\(([^)]*)\)\)', script).group(1).split(", ")]
        n_prof = int(re.search(r'defineConstant\("N_PROF", (\d+)\)', script).group(1))
        rows = {}
        with open(writer.table_file) as fh:
            for line in fh:
                parts = line.strip().split(",")
                rows[parts[0]] = [float(v) for v in parts[1:]]
        self.assertEqual(list(rows.keys()), letters)
        self.assertEqual([v for aa in letters for v in rows[aa]], flat)
        cols = writer.columns_file(params["fitness_profile_nums"])
        cols = [int(v) for v in open(cols).read().split()]
        self.assertEqual(cols[0], n_prof - 2)
        self.assertEqual(cols[-1], n_prof - 1)
        self.assertEqual(cols[1:-1], [int(p) for p in params["fitness_profile_nums"][1:-1]])


class testRefusedOptions(unittest.TestCase):

    def test_refused(self):
        tmp = tempfile.mkdtemp()
        try:
            for i, extra in enumerate((["-w"], ["-B"], ["--stop_model", "gene"], ["-sr", "0.3"])):
                res = run_slimtree(os.path.join(tmp, str(i)), extra, FAKE)
                self.assertNotEqual(res.returncode, 0)
                self.assertIn("--engine slimmer does not support", res.stderr)
        finally:
            shutil.rmtree(tmp)

    def test_descent_needs_history_support(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.chmod(FAKE, 0o755)
            res = run_slimtree(tmp, ["-N", "-g", "20", "--dnds-method", "descent"], FAKE)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("needs SLiMmer 1.8.0 or later", res.stderr)
            res = subprocess.run([sys.executable, os.path.join(ROOT, "SLiMTree.py"), "tree.txt", STATIONARY,
                                  "--dnds_method", "both"], cwd=tmp, capture_output=True, text=True)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("require --engine slimmer", res.stderr)

    def test_old_slimmer_refused(self):
        tmp = tempfile.mkdtemp()
        try:
            old = os.path.join(tmp, "old_slimmer")
            with open(old, "w") as fh:
                fh.write("#!/bin/sh\necho SLiMmer 1.6.0\n")
            os.chmod(old, 0o755)
            res = run_slimtree(os.path.join(tmp, "run"), [], old)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("needs SLiMmer 1.7.0 or later", res.stderr)
        finally:
            shutil.rmtree(tmp)


class testScaledStart(unittest.TestCase):

    def test_starting_fixed_scaled_root(self):
        #A scaled-start root replays its takeover log from the fixed line at scale-up (params.json), not the ancestor
        tmp = tempfile.mkdtemp()
        anc = os.path.join(tmp, "ancestral.fasta"); params = os.path.join(tmp, "p.params.json")
        open(anc, "w").write(">ancestral\nATGAAATAA\n")
        spec = {"parent_state": None, "ancestral_file": anc, "params_file": params}
        self.assertEqual(engineOutputs.starting_fixed(spec), "ATGAAATAA")
        json.dump({"lineage_info": [{"start_fixed": "ATGAAGTAA"}]}, open(params, "w"))
        self.assertEqual(engineOutputs.starting_fixed(spec), "ATGAAGTAA")
        shutil.rmtree(tmp)

    def test_scaled_start_root(self):
        #--slimmer_start scaled adds the scaled start to the root only, and the burn-in at full size becomes 0.5 N
        #generations unless -b is given
        tmp = tempfile.mkdtemp()
        try:
            for name, extra, root_gens in (("default_b", [], 25 + 0), ("given_b", ["-b", "2"], 100)):
                workdir = os.path.join(tmp, name)
                res = run_slimtree(workdir, ["-n", "50", "-g", "30", "--slimmer_start", "scaled", "--slimmer_start_N", "10",
                                             "--slimmer_start_burnin", "40"] + extra, FAKE)
                self.assertEqual(res.returncode, 0, res.stderr)
                specs = specs_of(workdir)
                for s in specs.values():
                    cmd = s["command"]
                    if s["parent_pop_name"] is None:
                        self.assertEqual(option(cmd, "--start"), "scaled")
                        self.assertEqual(option(cmd, "--start-N"), "10")
                        self.assertEqual(option(cmd, "--start-burnin"), "40.0")
                        self.assertEqual(option(cmd, "--burnin-gens"), str(root_gens))
                        self.assertEqual(option(cmd, "--gens"), "0")
                    else:
                        self.assertIsNone(option(cmd, "--start"))
        finally:
            shutil.rmtree(tmp)

    def test_scaled_start_options_checked(self):
        tmp = tempfile.mkdtemp()
        try:
            res = run_slimtree(os.path.join(tmp, "a"), ["-n", "50", "--slimmer_start_N", "10"], FAKE)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("need --slimmer_start scaled", res.stderr)
            res = run_slimtree(os.path.join(tmp, "b"), ["-n", "50", "--slimmer_start", "scaled", "--slimmer_start_N", "7"], FAKE)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("must be at least 2 and divide", res.stderr)
        finally:
            shutil.rmtree(tmp)


class testOutputStep(unittest.TestCase):

    def test_descent_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            spec = dict(selection_dir=tmp, params_file=os.path.join(tmp, "params.json"), generations=120,
                        burn_in=100, clade_name="A", pop_name="p2", dn_denom=20, ds_denom=5)
            li = dict(Dn_start=2.5, Ds_start=0.75, Dn=1.25, Ds=0.5)
            params = dict(divergence_state=True, lineage_info=[li])

            def write():
                with open(spec["params_file"], "w") as f:
                    json.dump(params, f)
                engineOutputs.write_descent(spec)
                with open(os.path.join(tmp, "A_descent_dNdS.tsv")) as f:
                    return next(csv.DictReader(f, delimiter="\t"))

            row = write()
            self.assertEqual(row["generations"], "20")
            self.assertEqual([float(row[x]) for x in ("dN", "dS", "omega")], [0.0625, 0.1, 0.625])
            li["Dn"] = -0.25
            row = write()
            self.assertEqual((row["dN"], row["omega"]), ("-0.0125", "NA"))
            li.update(Dn=1, Ds=0)
            self.assertEqual(write()["omega"], "NA")
            spec["ds_denom"] = 0
            self.assertEqual(write()["dS"], "NA")
            for value in (None, float("inf"), "1", True):
                li["Dn"] = value
                with self.assertRaisesRegex(ValueError, "invalid descent value Dn"):
                    write()
            del li["Dn"]
            with self.assertRaisesRegex(ValueError, "invalid descent value Dn"):
                write()
            params["divergence_state"] = False
            with self.assertRaisesRegex(ValueError, "divergence-state"):
                write()

    def test_eidos_float(self):
        for x, s in ((0.24, "0.24"), (1 / 3, "0.333333"), (1e-7, "1.0e-07"), (1.0, "1.0"), (0.0, "0.0"),
                     (123456789.0 / 7, "1.76367e+07"), (1e-5 / 3, "3.33333e-06")):
            self.assertEqual(engineOutputs.eidos_float(x), s)

    def test_genetic_code(self):
        from Bio.Seq import Seq
        for codon, aa in engineOutputs.GENETIC_CODE.items():
            self.assertEqual(aa, str(Seq(codon).translate()).replace("*", "X"))

    def test_classify_takeovers(self):
        #Codon 1 changes twice in one generation (GCT -> GAG: A to E, counted twice as nonsynonymous, as SLiM-Tree's
        #rule counts each position against the codon after all of that generation's changes); codon 2 goes to a stop
        #(skipped); codon 0 is not counted
        start = "ATG" + "GCT" + "TGG" + "TAA"
        events = [(3, 4, "C", "A"), (3, 5, "T", "G"), (7, 8, "G", "A"), (9, 0, "A", "C")]
        n, dn, ds, subs, end = engineOutputs.classify_takeovers(start, events, [0, 1, 1, 0])
        self.assertEqual((n, dn, ds), (4, 2, 0))
        self.assertEqual(subs, ["1A:E", "1A:E"])
        self.assertEqual(end, "CTG" + "GAG" + "TGA" + "TAA")

    def test_burn_in_replayed_without_counting(self):
        #The end of burn-in is inclusive. The first counted change is synonymous only
        #when classified against GAA, the fixed codon left by the uncounted change.
        events = [(5, 0, "A", "G"), (6, 2, "A", "G")]
        self.assertEqual(engineOutputs.classify_takeovers("AAA", events, [1], burn_in=5),
                         (1, 0, 1, ["0E:E"], "GAG"))
        self.assertEqual(engineOutputs.classify_takeovers("AAA", events, [1], burn_in=6),
                         (0, 0, 0, [], "GAG"))
        self.assertEqual(engineOutputs.classify_takeovers("AAA", events, [1], burn_in=0),
                         (2, 1, 1, ["0K:E", "0E:E"], "GAG"))
        simultaneous = [(6, 0, "A", "G"), (6, 2, "A", "G")]
        self.assertEqual(engineOutputs.classify_takeovers("AAA", simultaneous, [1], burn_in=5),
                         (2, 2, 0, ["0K:E", "0K:E"], "GAG"))

    def test_log_must_match(self):
        with self.assertRaises(ValueError):
            engineOutputs.classify_takeovers("ATGTAA", [(1, 1, "C", "A")], [1, 1])


@unittest.skipIf(real_slimmer() is None, "slimmer 1.7.0 or later not found (set SLIMMER)")
class testRealSlimmer(unittest.TestCase):

    def test_descent_across_splits(self):
        if engineRunner.slimmer_version(real_slimmer()) < engineRunner.MIN_SLIMMER_VERSION_DESCENT:
            self.skipTest("SLiMmer 1.8.0 required")
        for method, extra in (("both", ["-d", "d.yaml"]), ("descent", ["-N"]), ("descent", ["-N", "-c"])):
            with self.subTest(method=method, extra=extra), tempfile.TemporaryDirectory() as tmp:
                res = run_slimtree(tmp, ["--dnds_method", method, "-n", "40", "-b", "4", "-g", "40",
                                         "-v", "0.003", "--jobs", "2"] + extra, real_slimmer())
                self.assertEqual(res.returncode, 0, res.stderr)
                specs = specs_of(tmp)
                self.assertEqual(len(specs), 7)
                rows = {}
                for pop, spec in specs.items():
                    cmd = spec["command"]
                    self.assertIn("--divergence-state", cmd)
                    self.assertEqual(cmd.count("--count-codons"), 1)
                    self.assertEqual("--takeover-log" in cmd, method == "both" or "-c" in extra)
                    prefix = os.path.join(spec["selection_dir"], spec["clade_name"])
                    self.assertEqual(os.path.exists(prefix + "_dNdS.txt"), method == "both")
                    if "-c" in extra:
                        self.assertTrue(os.path.exists(os.path.join(spec["subs_dir"], spec["clade_name"] + "_num_subs.txt")))
                    with open(spec["params_file"]) as f:
                        li = json.load(f)["lineage_info"][0]
                    with open(prefix + "_descent_dNdS.tsv") as f:
                        row = next(csv.DictReader(f, delimiter="\t"))
                    rows[pop] = row
                    for key in ("Dn", "Ds", "Dn_start", "Ds_start"):
                        self.assertEqual(float(row[key]), li[key])
                    self.assertEqual((float(row["N_sites"]), float(row["S_sites"])), (spec["dn_denom"], spec["ds_denom"]))
                    if method == "both":
                        with open(prefix + "_dNdS.txt") as f:
                            for field, denom in (("Tn", "N_sites"), ("Ts", "S_sites")):
                                parts = f.readline().split()
                                self.assertEqual((int(parts[1]), parts[3]), (li[field], row[denom]))
                    if spec["parent_pop_name"] is None:
                        self.assertEqual(int(row["generations"]), 0)
                        self.assertEqual((li["Dn"], li["Ds"], row["omega"]), (0, 0, "NA"))
                        self.assertGreater(li["Dn_start"] + li["Ds_start"], 0)
                for pop, spec in specs.items():
                    parent = spec["parent_pop_name"]
                    if parent is not None:
                        for name in ("Dn", "Ds"):
                            start = name + "_start"
                            self.assertAlmostEqual(float(rows[pop][start]),
                                                   float(rows[parent][start]) + float(rows[parent][name]), places=6)

    def test_small_tree(self):
        #A small tree with many takeovers: the run completes, the log replays onto the saved fixed sequence (checked by
        #the output step), and SLiMmer's own Tn and Ts equal the dN/dS counts SLiM-Tree writes from the log
        tmp = tempfile.mkdtemp()
        try:
            workdir = os.path.join(tmp, "run")
            #With 40 codons the random total often falls below the 20-event coverage check.
            #Use a longer sequence and keep the same threshold and per-branch equality checks.
            res = run_slimtree(workdir, ["-n", "40", "-b", "5", "-g", "160", "-v", "5e-3", "-c", "-S", "-k", "5",
                                         "-d", "d.yaml"], real_slimmer())
            self.assertEqual(res.returncode, 0, res.stderr)
            total = 0
            for s in specs_of(workdir).values():
                with open(os.path.join(workdir, "slimmerRuns", s["pop_name"] + ".params.json")) as fh:
                    text = fh.read()
                tn = int(float(re.search(r'"Tn": ([0-9.e+]+)', text).group(1)))
                ts = int(float(re.search(r'"Ts": ([0-9.e+]+)', text).group(1)))
                with open(os.path.join(workdir, "selectionCalculationOutput", s["clade_name"] + "_dNdS.txt")) as fh:
                    m = re.match(r"dN: (\d+) / \S+ = \S+\ndS: (\d+) /", fh.read())
                self.assertEqual((tn, ts), (int(m.group(1)), int(m.group(2))))
                if s["parent_pop_name"] is None:
                    self.assertEqual((tn, ts), (0, 0))
                    self.assertTrue(engineOutputs.read_takeover_log(s["takeover_log"]))
                total += tn + ts
            self.assertGreater(total, 20)
        finally:
            shutil.rmtree(tmp)

    def test_score_genotypes(self):
        #slimmer --score against the sum of FIT_TABLE values over codons, on the genotype cases of
        #tests/wf_validation/test_genotypes.py: premature stops, start loss, read-through, a change among terminal stops,
        #a second gene's start codon and a stop in non-coding sequence
        tmp = tempfile.mkdtemp()
        try:
            workdir = os.path.join(tmp, "run")
            res = run_slimtree(workdir, ["-n", "40", "-b", "1", "-g", "30", "-G", "2", "-C", "0.8"], real_slimmer())
            self.assertEqual(res.returncode, 0, res.stderr)
            run_dir = os.path.join(workdir, "slimmerRuns")
            spec = [s for s in specs_of(workdir).values() if s["parent_pop_name"] is None][0]
            table = {}
            with open(os.path.join(run_dir, "fitness_table.csv")) as fh:
                for line in fh:
                    parts = line.strip().split(",")
                    table[parts[0]] = [float(v) for v in parts[1:]]
            cols = [int(v) for v in open(option(spec["command"], "--site-columns")).read().split()]
            anc = engineOutputs.read_fasta_sequence(os.path.join(run_dir, "ancestral.fasta"))
            n_prof = len(table["A"])
            starts = [i for i, c in enumerate(cols) if c == n_prof - 2]
            ends = [i for i, c in enumerate(cols) if c == n_prof - 1]
            noncoding = [i for i, c in enumerate(cols) if c == n_prof - 3]
            self.assertEqual((len(starts), len(ends)), (2, 2))
            self.assertTrue(noncoding)

            def put(seq, codon, triplet):
                return seq[:3 * codon] + triplet + seq[3 * codon + 3:]
            cases = {"ancestral": anc,
                     "premature_stop": put(anc, starts[0] + 3, "TAG"),
                     "two_stops": put(put(anc, starts[0] + 3, "TAG"), ends[0] - 1, "TGA"),
                     "start_loss": put(anc, starts[0], "CTG"),
                     "read_through": put(anc, ends[0], "TGG"),
                     "terminal_stop_change": put(anc, ends[0], "TGA" if anc[3 * ends[0]:3 * ends[0] + 3] != "TGA" else "TAA"),
                     "second_gene_start": put(anc, starts[1], "ATA"),
                     "noncoding_stop": put(anc, noncoding[0], "TAA")}
            fasta = os.path.join(tmp, "cases.fasta")
            with open(fasta, "w") as fh:
                for name, seq in cases.items():
                    fh.write(">" + name + "\n" + seq + "\n")
            out = subprocess.run([real_slimmer(), "--mu", "1e-6", "--codons", str(len(cols)), "--fitness-table",
                                  os.path.join(run_dir, "fitness_table.csv"), "--site-columns", option(spec["command"], "--site-columns"),
                                  "--ancestral", os.path.join(run_dir, "ancestral.fasta"), "--score", fasta],
                                 capture_output=True, text=True)
            self.assertEqual(out.returncode, 0, out.stderr)
            scores = dict((l.split("\t")[0], float(l.split("\t")[1])) for l in out.stdout.strip().split("\n"))
            for name, seq in cases.items():
                aas = engineOutputs.translate(seq)
                expected = sum(table[aas[i]][cols[i]] for i in range(len(cols)))
                self.assertAlmostEqual(scores[name], expected, places=9, msg=name)
            self.assertLess(scores["premature_stop"], scores["ancestral"])
            self.assertEqual(scores["noncoding_stop"], scores["ancestral"])
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
