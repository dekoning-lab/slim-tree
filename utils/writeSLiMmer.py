#Writer for the SLiMmer engine (--engine slimmer). Each branch of the tree is one SLiMmer run: the root starts from the
#ancestral sequence and every other branch loads its parent's end-of-branch population from a state file. This module
#writes SLiMmer's inputs into slimmerRuns/ and one command per branch; utils/engineRunner.py runs them and
#utils/engineOutputs.py writes SLiM-Tree's usual output files from each branch's state file and takeover log.
#
#Files in slimmerRuns/ (written here):
#  fitness_table.csv    the FIT_TABLE the SLiM scripts use (utils/fitnessTable.py): rows "aa,v1,..,vP", stop row X
#  columns_K.txt        PROFILE_OF_CODON (the table column of every codon) for each distinct profile assignment
#  counted_codons.txt   DNDS_CODONS, 0 or 1 per codon
#  ancestral.fasta      the root sequence
#  matrix_K.csv         each distinct -m mutation matrix (absolute rates per generation, rows and columns ACGT)
#  POP.cmd              the command and seed of branch POP
#  POP.branch.json      what the runner and the output step need for branch POP
#Written by SLiMmer: POP_lin0.state.gz (end-of-branch population), POP.takeovers.tsv, POP.params.json and POP.log.

import os, sys, json, math, random, shlex
import numpy as np
from utils import fitnessTable

#SLiM codon numbers: codon index = 16 x first base + 4 x second + third, bases in the order A, C, G, T
NUCS = "ACGT"

def slim_codon_to_triplet(codon_num):
    c = int(codon_num)
    return NUCS[c // 16] + NUCS[(c // 4) % 4] + NUCS[c % 4]


#SLiMmer engine runs use --diploid (SLiM's individual-level model) below this population size, haploid reproduction
#of the 2N copies above it (the two differ by order 1/N^2 in the variance of copy fitness)
DIPLOID_BELOW_N = 1000


class writeSLiMmer:

    def __init__(self, start_params):
        self.start_params = start_params
        self.run_dir = start_params["slimmer_run_dir"]
        self.binary = start_params.get("slimmer") or "slimmer"
        self.neutral = start_params["neutral_evolution"]
        self.column_files = {}
        self.matrix_files = {}


    #Write every input file and command; returns the branch specifications in run order (parents before children)
    def write_branches(self, clade_dict_list):
        os.makedirs(self.run_dir, exist_ok=True)
        self.write_shared_files()

        children = {}
        for clade in clade_dict_list:
            if clade["parent_pop_name"] is not None:
                children.setdefault(clade["parent_pop_name"], []).append(clade["pop_name"])

        specs = []
        for clade in clade_dict_list:
            spec = self.branch_spec(clade, children.get(clade["pop_name"], []))
            with open(os.path.join(self.run_dir, clade["pop_name"] + ".cmd"), "w") as f:
                f.write("# " + clade["clade_name"] + ", seed " + str(spec["seed"]) + ", " + str(spec["generations"]) +
                        " generations\n" + " ".join(shlex.quote(a) for a in spec["command"]) + "\n")
            with open(spec["spec_file"], "w") as f:
                json.dump(spec, f, indent=1)
            specs.append(spec)
        return specs


    #Files every branch shares: the fitness table, the counted codons and the root sequence
    def write_shared_files(self):
        sp = self.start_params
        self.ancestral_file = os.path.join(self.run_dir, "ancestral.fasta")
        with open(self.ancestral_file, "w") as f:
            f.write(">ancestral\n" + "".join(slim_codon_to_triplet(c) for c in sp["ancestral_sequence"]) + "\n")

        self.counted_file = os.path.join(self.run_dir, "counted_codons.txt")
        with open(self.counted_file, "w") as f:
            f.write("\n".join(str(v) for v in fitnessTable.dnds_codons(sp)) + "\n")

        self.table_file = None
        if not self.neutral:
            aa_letters, columns = fitnessTable.fitness_columns(sp)
            self.n_prof = len(columns[aa_letters[0]])
            self.table_file = os.path.join(self.run_dir, "fitness_table.csv")
            with open(self.table_file, "w") as f:
                for aa in aa_letters:
                    f.write(aa + "," + ",".join(repr(v) for v in columns[aa]) + "\n")


    #The columns file for one profile assignment (one file per distinct assignment)
    def columns_file(self, fitness_profile_nums):
        cols = fitnessTable.profile_of_codon(self.start_params, fitness_profile_nums, self.n_prof)
        key = tuple(cols)
        if key not in self.column_files:
            path = os.path.join(self.run_dir, "columns_" + str(len(self.column_files) + 1) + ".txt")
            with open(path, "w") as f:
                f.write("\n".join(str(c) for c in cols) + "\n")
            self.column_files[key] = path
        return self.column_files[key]


    #The matrix file for one -m matrix (one file per distinct matrix)
    def matrix_file(self, mutation_matrix):
        mat = np.asarray(mutation_matrix[0], dtype=float)
        key = mat.tobytes()
        if key not in self.matrix_files:
            path = os.path.join(self.run_dir, "matrix_" + str(len(self.matrix_files) + 1) + ".csv")
            with open(path, "w") as f:
                for row in mat:
                    f.write(",".join(repr(float(v)) for v in row) + "\n")
            self.matrix_files[key] = path
        return self.matrix_files[key]


    #Whether a branch of population size n runs with --diploid
    def diploid(self, n):
        mode = self.start_params.get("slimmer_diploid", "auto")
        if mode == "on":
            return True
        if mode == "off":
            return False
        return int(n) < DIPLOID_BELOW_N


    def state_file(self, pop_name):
        return os.path.join(self.run_dir, pop_name + "_lin0.state.gz")


    #One branch: its command and everything the runner and the output step need
    def branch_spec(self, clade, child_pops):
        sp = self.start_params
        pop = clade["pop_name"]
        n = int(clade["population_size"])
        generations = int(clade["end_dist"]) - int(clade["dist_from_start"])
        seed = random.randint(1, 2**31 - 1)
        prefix = os.path.join(self.run_dir, pop)
        method = sp.get("dnds_method", "takeover")
        descent = clade["calculate_selection"] and method in ("descent", "both")
        takeovers = clade["count_subs"] or (clade["calculate_selection"] and method != "descent")

        burn_in = int(sp.get("burn_in", 0)) if clade["parent_pop_name"] is None else 0
        requested_interval = int(sp.get("takeover_every", 1))
        #The root ends at burn-in (distance from the tree root to itself is zero).
        #Include a check on that boundary so a child cannot inherit a stale fixed line.
        check_interval = math.gcd(requested_interval, burn_in)

        cmd = [self.binary, "--N", str(n), "--codons", str(int(sp["genome_length"])), "--gens", str(generations - burn_in),
               "--burnin-gens", str(burn_in), "--seed", str(seed), "--r", repr(float(clade["recombination_rate"]))]
        if clade["jukes_cantor"]:
            cmd += ["--mu", repr(float(clade["mutation_rate"]))]
        else:
            cmd += ["--mutation-matrix", self.matrix_file(clade["mutation_matrix"])]
        if self.neutral:
            cmd += ["--neutral"]
        else:
            cmd += ["--fitness-table", self.table_file, "--site-columns", self.columns_file(clade["fitness_profile_nums"])]
        if clade["parent_pop_name"] is None:
            cmd += ["--ancestral", self.ancestral_file]
            parent_state = None
            #Scaled start (--slimmer_start scaled): a smaller population is equilibrated before the root's generations
            if sp.get("slimmer_start", "monomorphic") == "scaled":
                cmd += ["--start", "scaled"]
                if sp.get("slimmer_start_N") is not None:
                    cmd += ["--start-N", str(int(sp["slimmer_start_N"]))]
                if sp.get("slimmer_start_burnin") is not None:
                    cmd += ["--start-burnin", repr(float(sp["slimmer_start_burnin"]))]
        else:
            parent_state = self.state_file(clade["parent_pop_name"])
            cmd += ["--load-state", parent_state]
        if self.diploid(n):
            cmd += ["--diploid"]
        if takeovers:
            cmd += ["--takeover-log", prefix + ".takeovers.tsv", "--takeover-every", str(check_interval)]
        if descent:
            cmd += ["--divergence-state"]
        if takeovers or descent:
            cmd += ["--count-codons", self.counted_file]
        cmd += ["--save-state", prefix, "--state-gz", "--out", prefix]
        if not sp["output_gens"]:
            cmd += ["--quiet"]

        fn = sp["filenames"]
        return {
            "pop_name": pop,
            "parent_pop_name": clade["parent_pop_name"],
            "clade_name": clade["clade_name"],
            "children": child_pops,
            "terminal": bool(clade["terminal_clade"]),
            "dist_from_start": int(clade["dist_from_start"]),
            "end_dist": int(clade["end_dist"]),
            "generations": generations,
            "burn_in": burn_in,
            "takeover_every_requested": requested_interval if takeovers else None,
            "takeover_every_effective": check_interval if takeovers else None,
            "population_size": n,
            "seed": seed,
            "command": cmd,
            "spec_file": prefix + ".branch.json",
            "log_file": prefix + ".log",
            "params_file": prefix + ".params.json",
            "state": self.state_file(pop),
            "parent_state": parent_state,
            "ancestral_file": self.ancestral_file,
            "takeover_log": prefix + ".takeovers.tsv" if takeovers else None,
            "counted_codons_file": self.counted_file,
            "genome_length": int(sp["genome_length"]),
            "sample_size": str(clade["sample_size"]),
            "count_subs": bool(clade["count_subs"]),
            "calculate_selection": bool(clade["calculate_selection"]),
            "dnds_method": method if clade["calculate_selection"] else None,
            "polymorphisms": bool(clade["polymorphisms"]),
            "dn_denom": clade.get("dn_denom", sp.get("dn_denom")),
            "ds_denom": clade.get("ds_denom", sp.get("ds_denom")),
            "nuc_dir": fn[7], "aa_dir": fn[8], "selection_dir": fn[4], "subs_dir": fn[5], "poly_dir": fn[6],
            "keep_states": bool(sp.get("keep_states", False)),
            "hpc": {"partition": clade.get("partition"), "time": clade.get("time"), "memory": clade.get("memory"),
                    "slurm_dir": fn[3]} if sp["high_performance_computing"] else None,
        }
