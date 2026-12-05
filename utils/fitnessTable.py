#The fitness table that both simulation engines use (SLiM through writeSLiM, SLiMmer through writeSLiMmer).
#
#Every codon looks up FIT_TABLE[aa_index * N_PROF + PROFILE_OF_CODON[codon]]. The columns are the fitted profiles,
#the neutral column (all values equal, stops included) used by non-coding codons, and, with the site stop model, two
#boundary columns: one for each gene's start codon (ATG optimal) and one for its terminal stop codon (any stop optimal).
#Every other state at a boundary codon is worse than the optimum by the stop penalty delta. Values are per-copy
#log-fitness contributions; only differences within a column matter.

import numpy as np
from utils import calculateSelectionDenominators


#Stop model of a run ("site" unless --stop_model gene)
def stop_model(start_params):
    return start_params.get("stop_model", "site")


#Per-copy log-fitness gap of the site stop model: S_stop / (4 N_ref - 2), with N_ref the population size the profiles
#were fitted at (the same convention as calculateFitnesses.ratio_func)
def stop_penalty_delta(start_params):
    return float(start_params.get("stop_penalty", 100.0)) / (4.0 * start_params["population_size"] - 2.0)


#The amino-acid order and the table's columns: returns (aa_letters, columns), where columns[aa] is the list of that
#amino acid's values, one per FIT_TABLE column ("X" is the stop row)
def fitness_columns(start_params):
    fitness_profiles = start_params["fitness_profiles"]
    aa_letters = list(fitness_profiles.keys())
    columns = {aa: [float(v) for v in fitness_profiles[aa]] for aa in aa_letters}
    if (stop_model(start_params) == "site"):
        delta = stop_penalty_delta(start_params)
        for aa in aa_letters:
            columns[aa] = columns[aa] + [1.0 if aa == "M" else 1.0 - delta, 1.0 if aa == "X" else 1.0 - delta]
    return aa_letters, columns


#FIT_TABLE as one flat list, amino acid by amino acid (row-major: aa_index * N_PROF + column)
def flat_table(aa_letters, columns):
    return [v for aa in aa_letters for v in columns[aa]]


#Codon indices of each gene's start codon and terminal stop codon
def gene_boundaries(start_params):
    coding = np.asarray(start_params["coding_seqs"]).reshape(-1, 2)
    return [int(s) for s in coding[:, 0]], [int(e) for e in coding[:, 1]]


#PROFILE_OF_CODON for one profile assignment: the assignment itself, except that with the site stop model each gene's
#start and terminal stop codon use the two boundary columns (the last two)
def profile_of_codon(start_params, fitness_profile_nums, n_prof):
    out = [int(p) for p in fitness_profile_nums]
    if (stop_model(start_params) == "site"):
        starts, ends = gene_boundaries(start_params)
        for s in starts:
            out[s] = n_prof - 2
        for e in ends:
            out[e] = n_prof - 1
    return out


#DNDS_CODONS as 0 or 1 per codon: the codons that dN/dS counts (calculateSelectionDenominators.selection_sites), which
#are the codons strictly inside a gene, or every codon in neutral runs
def dnds_codons(start_params):
    genome_length = int(start_params["genome_length"])
    sites = start_params.get("selection_sites")
    if (sites is None):
        sites = calculateSelectionDenominators.selection_sites(start_params["coding_seqs"], genome_length,
                                                                start_params["neutral_evolution"])
    out = [0] * genome_length
    for s in sites:
        out[int(s)] = 1
    return out
