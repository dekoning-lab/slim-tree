"""SLiM-Tree's local SLiM scripts (one SLiM run for the whole tree) against its HPC scripts (one SLiM run per branch).

The two must start a branch and count substitutions the same way:
- A branch of T generations is T Wright-Fisher generations, the first bred from the parent's last generation. In local
  mode every individual of a new branch's first generation must therefore be a migrant's offspring (addSubpopSplit's
  clone draw would add a round of drift), and the parent must be gone afterwards. HPC scripts load the parent and set
  the size, which does this by construction.
- Each takeover is recorded in the generation it happens, on its own branch. After the takeover check, at every tick
  where a branch's population exists, no site may be fixed for a base other than the recorded one. A takeover in a
  branch's last generation would otherwise be lost on a tip and counted by each child of an internal branch.

The tree is generated through SLiM-Tree's real pipeline, small and with a high mutation rate so that takeovers happen
in most generations. HPC scripts run in sequence through a stand-in sbatch. Needs SLiM 5 (WFV_SLIM, default `slim`);
skipped when it cannot run. About 30 seconds.
"""

import os, random, shutil, stat, subprocess, sys
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
STATIONARY = os.path.join(ROOT, "Examples", "Ex_1_Default_Simulation", "stationary_distributions.csv")
SLIM = os.environ.get("WFV_SLIM", "slim")
TREE = "((A:20,B:20):15,C:35);\n"


def slim_available():
    try:
        return subprocess.run([SLIM, "-version"], capture_output=True, text=True).returncode == 0
    except OSError:
        return False


pytestmark = pytest.mark.skipif(not slim_available(), reason="SLiM 5 not available (set WFV_SLIM)")

#Sites fixed in the population for a base other than the recorded one. Put right after the branch's takeover check:
#events of one tick run in the order they are defined, so it runs after the check and before anything later in the tick
#(a non-WF split in local mode, the end of an HPC script)
RECORD_CHECK = """
{first}:{last} late() {{
	f = sim.getValue("fixations_{pop}");
	m = matrix({pop}.haplosomes.nucleotides(NULL, NULL, "integer"), nrow = size({pop}.haplosomes), byrow = T);
	fixed = apply(m, 1, "max(applyValue) == min(applyValue);");
	missed = sum(fixed & (c(m[0,]) != f));
	writeFile("{out}", paste("{branch}", community.tick, missed), append = T);
}}
"""

#Local mode: the branch's first generation is bred from the parent, which then goes
SPLIT_CHECK = """
{tick} late() {{
	writeFile("{out}", paste("{branch}", "size", {pop}.individualCount, "migrants", sum({pop}.individuals.migrant)), append = T);
}}
{next} early() {{
	writeFile("{out}", paste("{branch}", "parent_left", sum(sim.subpopulations.id == {parent_id})), append = T);
}}
"""


def write_tree(workdir, seed, extra):
    import SLiMTree, utils
    os.makedirs(workdir)
    with open(os.path.join(workdir, "tree.txt"), "w") as fh:
        fh.write(TREE)
    args = ["tree.txt", STATIONARY, "-n", "20", "-b", "5", "-g", "20", "-v", "1e-2", "-c"] + extra
    random.seed(seed)
    np.random.seed(seed)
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
    return params, clade_list


def insert_after_check(script, first, last, pop, text):
    with open(script) as fh:
        code = fh.read()
    head = "\n%d:%dlate () {" % (first, last)
    blocks = []
    at = code.find(head)
    while at >= 0:
        end = code.index("\n}\n", at) + 3
        if 'sim.getValue("fixations_%s")' % pop in code[at:end]:   #sister branches share a tick range in local mode
            blocks.append(end)
        at = code.find(head, end)
    assert len(blocks) == 1, (head, pop)
    with open(script, "w") as fh:
        fh.write(code[:blocks[0]] + text + code[blocks[0]:])


def run_local(workdir, seed, extra=()):
    params, clades = write_tree(workdir, seed, list(extra))
    out = os.path.join(workdir, "checks.txt")
    script = params["filenames"][0] + "_p1.slim"
    for c in clades:
        first, last = int(c["dist_from_start"]) + 1, int(c["end_dist"])
        insert_after_check(script, first, last, c["pop_name"], RECORD_CHECK.format(first=first, last=last, pop=c["pop_name"], out=out,
                                                                    branch=c["pop_name"]))
        if c["parent_pop_name"] is not None and "-w" not in extra:
            with open(script, "a") as fh:
                fh.write(SPLIT_CHECK.format(tick=first, next=first + 1, pop=c["pop_name"], out=out, branch=c["pop_name"],
                                            parent_id=int(c["parent_pop_name"][1:])))
    res = subprocess.run([SLIM, script], cwd=workdir, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    return params, clades, read_checks(out)


def run_hpc(workdir, seed, extra=()):
    params, clades = write_tree(workdir, seed, ["-hpc", "-p", "test", "-t", "1:00:00"] + list(extra))
    out = os.path.join(workdir, "checks.txt")
    for c in clades:   #every HPC script calls its population p1; it is loaded in dist+1 and its generations made in dist+2..end+1
        insert_after_check(params["filenames"][0] + "_" + c["pop_name"] + ".slim", int(c["dist_from_start"]) + 2,
                           int(c["end_dist"]) + 1, "p1", RECORD_CHECK.format(first=int(c["dist_from_start"]) + 1,
                                                                       last=int(c["end_dist"]) + 1, pop="p1", out=out,
                                                                       branch=c["pop_name"]))
    #stand-ins: sbatch runs the job script at once (so the jobs run in tree order), slim is the SLiM under test
    bin_dir = os.path.join(workdir, "bin")
    os.makedirs(bin_dir)
    failed = os.path.join(workdir, "failed_jobs.txt")
    for name, body in (("sbatch", '#!/bin/sh\nsh "$1" || echo "$1" >> "%s"\n' % failed),
                       ("slim", '#!/bin/sh\nexec "%s" "$@"\n' % shutil.which(SLIM))):
        path = os.path.join(bin_dir, name)
        with open(path, "w") as fh:
            fh.write(body)
        os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)
    env = dict(os.environ, PATH=bin_dir + os.pathsep + os.environ["PATH"])
    res = subprocess.run(["sh", params["filenames"][0] + "_p1.sh"], cwd=workdir, env=env, capture_output=True, text=True)
    assert res.returncode == 0 and not os.path.exists(failed), res.stderr[-2000:]
    return params, clades, read_checks(out)


def read_checks(path):
    with open(path) as fh:
        return [line.split() for line in fh.read().split("\n") if line]


def assert_recorded(params, clades, checks, min_subs=15):
    seen = {c["pop_name"]: 0 for c in clades}
    for row in checks:
        if row[1].isdigit():
            seen[row[0]] += 1
            assert row[2] == "0", "branch %s, tick %s: %s fixed site(s) not recorded" % tuple(row)
    total = 0
    for c in clades:   #every generation of every branch was looked at
        assert seen[c["pop_name"]] >= int(c["end_dist"]) - int(c["dist_from_start"]), c["pop_name"]
        with open(os.path.join(params["filenames"][5], c["clade_name"] + "_num_subs.txt")) as fh:
            branch_count = int(fh.read())
            if c["parent_pop_name"] is None:
                assert branch_count == 0   #this root only runs the burn-in
            total += branch_count
    print("substitutions counted:", total)
    assert total >= min_subs   #the test must see takeovers to mean anything


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_local_branch_starts_bred_from_parent(tmp_path, seed):
    params, clades, checks = run_local(str(tmp_path / "local"), seed)
    sizes = {c["pop_name"]: int(c["population_size"]) for c in clades}
    rows = [r for r in checks if not r[1].isdigit()]
    assert len(rows) == 2 * (len(clades) - 1)
    for r in rows:
        if r[1] == "size":
            assert int(r[2]) == sizes[r[0]] and r[4] == r[2], r   #all of the first generation are migrants' offspring
        else:
            assert r[1:] == ["parent_left", "0"], r


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("mode", ["local", "hpc"])
def test_every_takeover_recorded_on_its_branch(tmp_path, mode, seed):
    assert_recorded(*(run_local if mode == "local" else run_hpc)(str(tmp_path / mode), seed))


@pytest.mark.parametrize("mode", ["local", "hpc"])
def test_every_takeover_recorded_on_its_branch_nonwf(tmp_path, mode):
    assert_recorded(*(run_local if mode == "local" else run_hpc)(str(tmp_path / mode), 1, ["-w"]), min_subs=5)
