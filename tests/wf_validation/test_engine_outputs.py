"""The SLiMmer engine's output writers (utils/engineOutputs.py) against the files SLiM-Tree's own Eidos code writes.

A small tree is generated through SLiM-Tree's real pipeline and run in SLiM, with two events appended to the script:
one logs every change of each population's recorded fixed sequence (in the SLiMmer takeover-log format) and one
dumps each population at the end of its branch as a SLiMmer state file. engineOutputs then writes its files from
those, and they must match SLiM's: substitution counts, dN/dS files and fixed sites exactly, polymorphisms up to the
order of the alleles, tip samples (-k all) as the same multiset of sequences, and the consensus exactly.

Needs SLiM 5 (WFV_SLIM, default `slim`); skipped when it cannot run. About 10 seconds.
"""

import os, random, re, shutil, subprocess, sys
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
STATIONARY = os.path.join(ROOT, "Examples", "Ex_1_Default_Simulation", "stationary_distributions.csv")
SLIM = os.environ.get("WFV_SLIM", "slim")


def slim_available():
    try:
        return subprocess.run([SLIM, "-version"], capture_output=True, text=True).returncode == 0
    except OSError:
        return False


pytestmark = pytest.mark.skipif(not slim_available(), reason="SLiM 5 not available (set WFV_SLIM)")

LOG_EVENT = """
{first}:{end} late() {{
	f = sim.getValue("fixations_{pop}");
	prev = sim.getValue("prev_{pop}");
	idx = which(f != prev);
	for (i in idx) writeFile("{log}", paste(community.tick, i, c("A","C","G","T")[prev[i]], c("A","C","G","T")[f[i]], sep="\\t"), append=T);
	sim.setValue("prev_{pop}", f);
}}
{first} early() {{
	sim.setValue("prev_{pop}", sim.getValue("fixations_{pop}"));
	writeFile("{log}", "generation\\tposition\\told\\tnew", append=F);
}}
{end} late() {{
	nucs = c("A","C","G","T");
	lines = c("#slimmer-state 2", "N " + {pop}.individualCount + " codons {codons} generation " + community.tick, "model table",
		"columns " + paste(rep(0, {codons}), sep=" "), "ancestral " + sim.chromosome.ancestralNucleotides(),
		"fixed " + paste(nucs[sim.getValue("fixations_{pop}")], sep=""), "K " + size({pop}.haplosomes));
	for (g in {pop}.haplosomes) lines = c(lines, "1 " + g.nucleotides());
	writeFile("{state}", lines);
}}
"""


def run_tree(workdir, sample_size):
    import SLiMTree, utils
    from utils import writeSLiMmer
    os.makedirs(workdir)
    with open(os.path.join(workdir, "tree.txt"), "w") as fh:
        fh.write("(A:20,(B:15,C:10):12);\n")
    args = ["tree.txt", STATIONARY, "-n", "20", "-b", "5", "-g", "20", "-v", "1e-2", "-r", "0.01", "-c", "-S", "-P",
            "-k", sample_size]
    random.seed(11)
    np.random.seed(11)
    old_cwd, old_argv = os.getcwd(), sys.argv
    os.chdir(workdir)
    sys.argv = ["slim-tree"] + args
    try:
        st = SLiMTree.SLiMTree.__new__(SLiMTree.SLiMTree)
        params = st.read_input()
        redo = True
        while redo:
            params = st.process_fitness(params)
            clades = utils.cladeReader.cladeReader(params)
            clade_list = clades.get_clade_dict_list()
            redo = clades.redo_random
        st.write_slim_code(clade_list, params)
    finally:
        os.chdir(old_cwd)
        sys.argv = old_argv

    dump = os.path.join(workdir, "dump")
    os.makedirs(dump)
    script = params["filenames"][0] + "_p1.slim"
    with open(script, "a") as fh:
        for c in clade_list:
            pop = c["pop_name"]
            fh.write(LOG_EVENT.format(first=int(c["dist_from_start"]) + 1, end=int(c["end_dist"]), pop=pop,
                                      codons=params["genome_length"], log=os.path.join(dump, pop + ".takeovers.tsv"),
                                      state=os.path.join(dump, pop + "_lin0.state")))
    res = subprocess.run([SLIM, script], cwd=workdir, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]

    #engineOutputs' files for the same populations, in a separate tree of folders
    mine = os.path.join(workdir, "engine")
    folders = {k: os.path.join(mine, k) for k in ("nuc_FASTA", "aa_FASTA", "sel", "subs", "poly")}
    for d in folders.values():
        os.makedirs(d)
    params["slimmer_run_dir"] = dump
    writer = writeSLiMmer.writeSLiMmer(params)
    writer.write_shared_files()
    for c in clade_list:
        pop = c["pop_name"]
        spec = {"pop_name": pop, "clade_name": c["clade_name"], "terminal": bool(c["terminal_clade"]), "seed": 5,
                "state": os.path.join(dump, pop + "_lin0.state"), "takeover_log": os.path.join(dump, pop + ".takeovers.tsv"),
                "parent_state": None if c["parent_pop_name"] is None else os.path.join(dump, c["parent_pop_name"] + "_lin0.state"),
                "ancestral_file": writer.ancestral_file, "counted_codons_file": writer.counted_file,
                "burn_in": params["burn_in"] if c["parent_pop_name"] is None else 0,
                "sample_size": sample_size, "count_subs": True, "calculate_selection": True, "polymorphisms": True,
                "dn_denom": c["dn_denom"], "ds_denom": c["ds_denom"],
                "nuc_dir": folders["nuc_FASTA"], "aa_dir": folders["aa_FASTA"], "selection_dir": folders["sel"],
                "subs_dir": folders["subs"], "poly_dir": folders["poly"]}
        utils.engineOutputs.write_branch_outputs(spec)
    return workdir, mine, clade_list


def read(path):
    with open(path) as fh:
        return fh.read()


def fasta_records(path):
    text = read(path)
    heads = re.findall(r"^>(.*)$", text, flags=re.M)
    seqs = [s for s in text.split("\n") if s and not s.startswith(">")]
    return heads, seqs


def polymorphism_sets(text):
    out = {}
    for line in text.strip("\n").split("\n"):
        if not line:
            continue
        pos, rest = line.split(": ", 1)
        items = rest.strip().split(" ")
        out[int(pos)] = sorted(zip(items[0::2], items[1::2]))
    return out


@pytest.fixture(scope="module")
def all_samples(tmp_path_factory):
    return run_tree(str(tmp_path_factory.mktemp("engine_outputs") / "all"), "all")


def test_substitution_files_match(all_samples):
    workdir, mine, clades = all_samples
    total = 0
    for c in clades:
        name = c["clade_name"]
        assert read(os.path.join(mine, "subs", name + "_num_subs.txt")) == read(os.path.join(workdir, "substitutionCountingOutput", name + "_num_subs.txt"))
        assert read(os.path.join(mine, "sel", name + "_dNdS.txt")) == read(os.path.join(workdir, "selectionCalculationOutput", name + "_dNdS.txt"))
        total += int(read(os.path.join(mine, "subs", name + "_num_subs.txt")))
    assert total > 10   #the test must see takeovers to mean anything


def test_polymorphism_files_match(all_samples):
    workdir, mine, clades = all_samples
    for c in clades:
        name = c["clade_name"]
        assert read(os.path.join(mine, "poly", name + "_fixed_sites.txt")) == read(os.path.join(workdir, "polymorphicSites", name + "_fixed_sites.txt"))
        assert polymorphism_sets(read(os.path.join(mine, "poly", name + "_polymorphisms.txt"))) == \
            polymorphism_sets(read(os.path.join(workdir, "polymorphicSites", name + "_polymorphisms.txt")))


def test_tip_samples_match(all_samples):
    workdir, mine, clades = all_samples
    for c in clades:
        if not c["terminal_clade"]:
            continue
        name = c["clade_name"]
        for folder, suffix in (("nuc_FASTA", "_nuc.fasta"), ("aa_FASTA", "_aa.fasta")):
            h1, s1 = fasta_records(os.path.join(mine, folder, name + suffix))
            h2, s2 = fasta_records(os.path.join(workdir, folder, name + suffix))
            assert sorted(s1) == sorted(s2)
            assert sorted(h1) == sorted(h2)   #every individual label pK:iJ appears twice, with the clade name


def test_consensus_matches(tmp_path_factory):
    workdir, mine, clades = run_tree(str(tmp_path_factory.mktemp("engine_outputs") / "consensus"), "consensus")
    for folder, name in (("nuc_FASTA", "nuc.fasta"), ("aa_FASTA", "AA.fasta")):
        mine_records = sorted(read(os.path.join(mine, folder, name)).split(">"))
        slim_records = sorted(read(os.path.join(workdir, folder, name)).split(">"))
        assert mine_records == slim_records
