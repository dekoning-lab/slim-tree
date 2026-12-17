# SLiM-Tree

SLiM-Tree automates forward-time population genetics simulations over phylogenetic timescales under realistic models of sequence-fitness relationships. It generates and runs [SLiM](https://messerlab.org/slim/) scripts from a Newick phylogenetic tree, producing substitution histories and polymorphisms across a whole clade without the simplifying assumptions of standard phylogenetic models (infinite sites, mutation-limited evolution, no polymorphism, etc.).

## Requirements

Before installing SLiM-Tree, ensure the following are available on your system:

- **Python 3.8+**
- **SLiM 5.x** — [messerlab.org/slim](https://messerlab.org/slim/). Generated scripts use the SLiM 5 haplosome API and do not run on SLiM 4. Validated on SLiM 5.2.
- **R** with packages: `dplyr`, `BB`, `data.table`, `optparse`, `seqinr`, `doParallel`, `Rfast`
- **Java and C** — only required when computing fitness effects from protein structure

## Installation

```bash
git clone git@github.com:dekoning-lab/slim-tree.git 
cd slim-tree
git checkout main
pip install .
```

This installs the `slim-tree` command globally.

## Quick start

```bash
slim-tree my_tree.txt stationary_distributions.csv
```

- `my_tree.txt` — Newick tree with branch lengths **in generations** (**in ticks** for non-WF runs, `-w`; see [Non-WF models](#non-wf-models--w))
  If your tree has branch lengths in **substitutions per site**, use `-s` to convert them: a branch of length T becomes T/μ generations, with μ = `-v`. The tree's own branch lengths are used unless you give `--tree_length` (see [Trees in substitutions per site](#trees-in-substitutions-per-site--s)).
- `stationary_distributions.csv` — codon stationary distributions (61 codons × N profiles)


```bash
slim-tree my_tree.txt stationary_distributions.csv -s -n 100 -v 2.5e-6
```

## Output

All output is written relative to the input tree file location:

- `slimScripts/` — generated `.slim` scripts (one per population); with `--engine slimmer`, `slimmerRuns/` instead (see [Simulation engines](#simulation-engines---engine))
- `nuc_FASTA/` — nucleotide FASTA sequences at each tip
- `aa_FASTA/` — amino acid FASTA sequences at each tip
- `<tree_name>_parameters.yaml` — record of all parameters used

## Options

```
positional arguments:
  input_tree                    Newick tree file; branch lengths must be in generations
                                (ticks for non-WF models, -w)
                                (use -s if they are in substitutions per site)
  codon_stationary_distributions
                                CSV of codon stationary distributions (61 rows × N columns,
                                no header, codon names as row index)

optional arguments:
  -h, --help                    show this help message and exit
  -fd FILE                      CSV of amino acid fitness values; if omitted, fitnesses are
                                computed from the stationary distributions
  -s, --substitutions           convert branch lengths from substitutions per site to
                                generations (ticks for non-WF models): T/mu by default
  --tree_length FLOAT           with -s: rescale the branch lengths to sum to this total
                                (substitutions per site) first; default: as given
  --branch_calibration {descent,takeover}
                                with -s: descent (default) uses T/mu; takeover uses the
                                earlier approximation T(1 + 4Nv - 10.32N^2v^2)/v
  -n INT                        starting population size (default: 100)
  -b INT                        burn-in multiplier × population size (default: 10);
                                generations, or ticks for non-WF
  -v FLOAT                      per-site mutation rate (default: 2.5e-6)
  -r FLOAT                      recombination rate (default: 2.5e-8)
  -m FILE                       4×4 mutation rate matrix CSV (A,C,G,T order, no header,
                                diagonal = 0); overrides -v
  -g INT                        genome length in codons (default: 300)
  -G INT                        number of genes (default: 1)
  -C FLOAT                      coding ratio — fraction of genome that is coding (default: 1.0)
  -f FILE                       ancestral sequence FASTA (nucleotides); requires -fd
  -k INT|all|consensus          sample size per tip, in gene copies (two per individual);
                                'all' = entire population,
                                'consensus' = consensus sequence (default: all)
  -sr FLOAT                     split ratio for non-WF models — fraction of parent
                                population going into first daughter (default: 0.5)
  -d FILE                       YAML file to override parameters on specific branches
                                (see Branch-specific parameters below)
  -w, --nonWF                   use a non-Wright-Fisher model
  -N, --neutral_evolution       run neutral evolution (no fitness effects)
  --stop_model {site,gene}      how stop codons affect fitness (default: site; see Stop codons)
  --stop_penalty FLOAT          site model: scaled stop penalty S_stop (default: 100)
  --null_cost FLOAT             gene model: cost s_hom of no functional copy (default: 1)
  --null_dominance FLOAT        gene model: dominance h of a null allele (default: 0.5)
  -c, --count_subs              count substitutions per branch (slows simulation)
  -o, --output_gens             output sequences every 100 generations (ticks for non-WF)
  -B, --backup                  save simulation checkpoints (increases disk/time usage)
  -P, --polymorphisms           record polymorphic sites at each branch end
  -S, --calculate_selection     compute dN/dS by counting synonymous and non-synonymous
                                fixed substitutions
  --dnds_method {takeover,descent,both}
                                enable -S and choose counts (default takeover)
                                descent and both require --engine slimmer, version 1.8.0+
  -hpc, --high_performance_computing
                                generate Slurm job scripts instead of running locally
  -p PARTITION                  Slurm partition name (required with -hpc)
  -t TIME                       maximum Slurm wall time, e.g. 12:00:00 (required with -hpc)
  -M MEMORY                     memory to request per Slurm job, e.g. 16g or 32000M
                                (optional; omit to use the cluster default)

SLiMmer engine (see Simulation engines below):
  --engine {slim,slimmer}       simulation engine (default: slim)
  --slimmer PATH                the slimmer binary (default: slimmer on the PATH)
  --jobs INT                    branches run at once without -hpc (default: 1)
  --slimmer_diploid {auto,on,off}
                                reproduction of diploid individuals (on) or of the 2N copies
                                (off); auto (default): individuals below N = 1,000
  --takeover_every INT          generations between checks for fixed changes (default: 1)
  --slimmer_start {monomorphic,scaled}
                                how the root starts (default: monomorphic, as with SLiM)
  --slimmer_start_N INT         scaled start: size of the smaller population
  --slimmer_start_burnin FLOAT  scaled start: its run, in units of its size
  --keep_states                 keep the state files of internal branches
```

### Branches

A branch of length T runs T generations (ticks for non-WF models), in local and HPC mode alike. In a Wright–Fisher model the first generation of a branch is bred from the last generation of its parent branch: its parents are drawn from the parent population by fitness, at the new branch's size, with mutation and recombination as in any other generation. (Local scripts found the daughter population by migration from the parent; HPC scripts load the parent's population and set its size.) In a non-WF model the parent's individuals are divided among its children (`-sr`). With the default check every generation, each observed nucleotide takeover is counted once on its branch.

**Root burn-in and branch counts.** During the root burn-in, both engines update the last recorded fixed base at each nucleotide site. The branch outputs from `-c` and `-S` exclude all observations through the final burn-in generation (tick for non-WF). A root that only equilibrates the population therefore reports zero. Its daughters inherit the final fixed sequence and count from their first generation. Earlier versions included the root burn-in in that root's files. When pooling old files, inspect the root separately.

**What `-S` counts by default.** Both engines record nucleotide takeovers at the counted coding sites. Each changed nucleotide receives its classification from the amino acids of the fixed codon before and after the check. Endpoints involving a stop are skipped. For example, if AAA (Lys) becomes GAG (Glu) in a single check, both nucleotide differences are counted as nonsynonymous. If the intermediate codon GAA or AAG is observed at a separate check, the two counts are one nonsynonymous and one synonymous. The two endpoint sequences alone do not give the mutational history. The run's parameters YAML records the count method, classification and burn-in policy; the branch count files retain their existing format. `--engine slimmer -S` uses the takeover log. Use [`--dnds_method both`](#counting-along-lines-of-descent) to compare this with mutation counts along lines of descent on the same simulated tree.

**Change from earlier versions.** Local mode founded a daughter with `addSubpopSplit`, which first draws its founders from the parent as clones and then breeds them with equal fitness: one generation more drift at every split than HPC mode. HPC mode did not check a branch's last generation for takeovers, so a takeover there was lost on a tip and counted by each child of an internal node.

### Trees in substitutions per site (`-s`)

Without `-s`, branch lengths are generations (ticks for non-WF models). With `-s`, they are expected substitutions per site and SLiM-Tree converts them before the run:

- **Default (`--branch_calibration descent`).** A branch of length T becomes T/μ generations. μ is the per-site mutation rate: `-v`, or with `-m` the mean rate of mutation away from a base (the sum of the 12 off-diagonal entries divided by 4, which equals `-v` for the Jukes–Cantor matrix that `-v` gives). A line of descent accumulates neutral substitutions at μ per generation at any θ, so a neutral sequence sampled after T/μ generations has diverged by T substitutions per site. Population size does not enter.
- **`--tree_length L`.** Rescales the branch lengths so that they sum to L substitutions per site (the root branch included, if the tree has one), keeping their proportions, then converts as above. Without it the tree's own scale is kept.
- **`--branch_calibration takeover`.** Uses T × (1 + 4Nv − 10.32N²v²)/v generations instead, the takeover-based approximation that `-s` used before. It approaches T/μ when 4Nv is small, and it is undefined once 1 + 4Nv − 0.645(4Nv)² ≤ 0.
- **Non-WF models.** Generations are multiplied by the generation time in ticks. The takeover calibration is evaluated at the effective size per generation (8K/11).
- Every number after a colon is a branch length, including integers and numbers in scientific notation. Support values and internal node names are left alone.

**Change from earlier versions.** `-s` used to rescale every tree so that its branch lengths summed to 30 and then multiply them by (1 + 4Nv − 10.32N²v²)/(3v). Every tree therefore came out with a total length of about 10 substitutions per site, whatever its branch lengths were, and with `-m` the rate used was the mean single-target rate, a third of the rate away. To reproduce that output with `-v`, add `--tree_length 10 --branch_calibration takeover`.

### Stop codons

**Profile values are log-fitness contributions.** Fitness is multiplicative across sites. Each codon whose amino acid differs from the ancestor's multiplies a haplosome's selection factor by exp(f_new − f_ancestral), where f are the fitted profile values.

**Site model (`--stop_model site`, the default).** A stop codon is one more state at each site, scored like any amino acid. It is a *phenomenological* finite-state model, not a mechanistic model of nonsense-mediated decay or loss of function.
- **Interior coding sites.** The stop value is the site's lowest amino-acid value minus S_stop/(4N − 2). S_stop is `--stop_penalty` (default 100), and N is the population size the profiles are fitted at (`-n`).
  - A stop is therefore worse than every amino acid at the site by at least S_stop in population-scaled units. A copy with a stop has relative fitness e^(−δ), where δ ≥ S_stop/(4N − 2) depends on the amino acid replaced. Two copies give e^(−2δ).
  - The value is computed once per run. Branches with other population sizes (`-d`) keep it, just as they keep the amino-acid values.
- **Start and terminal stop codons.** Each gene's start codon has ATG as the optimum, and any change costs S_stop. Its terminal stop codon has all three stops equally fit, and read-through to a sense codon costs S_stop.
- **Non-coding sites** stay neutral, stops included.
- **No gene-level effects.** A stop's cost does not depend on its position in the gene.
- **Stops essentially never fix at S_stop = 100, but they do segregate.** At high θ a noticeable fraction of genomes carry a premature stop (about 20% at θ = 0.6 for a 300-codon gene). Such sequences are part of the output and should not be filtered out.
- **User-supplied fitness files (`-fd`).** The stop value is recomputed from the 20 amino-acid values. The table actually applied is saved as `applied_fitness_table.csv`.

**Gene model (`--stop_model gene`, opt-in).** A gene is a null allele in a haplosome if its start codon or terminal stop codon has changed, or if it carries a premature stop.
- **Gene factor.** Each gene multiplies fitness by 1, 1 − h·s_hom or 1 − s_hom for two, one or no functional copies (`--null_dominance` h, `--null_cost` s_hom).
- **The null copy stays under profile selection.** Its codons keep their profile values, and the stop keeps its site value (the site's lowest amino-acid value), so a premature stop has a gene effect plus a small site effect. A knockout can therefore never raise fitness.
- **This cost doesn't scale.** Its absolute costs are not preserved when N changes at fixed θ.
- **Supplied stop values** (`-fd`) must not exceed a site's lowest amino-acid value.

### Non-WF models (`-w`)

> **Non-WF runs are calibrated to a specific life cycle.** SLiM-Tree corrects selection strength in non-WF runs with a factor derived for the life cycle below (`utils/nonWFLifeCycle.py`). If you change that life cycle (offspring numbers, age structure, which individuals face survival, how density is regulated), re-derive the factor; the values below no longer apply.

**Life cycle.** Each tick, every individual is the first parent of b offspring (b = 1), each with a random second parent. Then parents and offspring face survival together: an individual with fitness w survives with probability w·K/Σw, where K is the population size (`-n`). Fitness is multiplicative across sites, as in Wright–Fisher runs. This normalization keeps the expected population size at K whatever the mean fitness (soft selection), and leaves relative fitness unchanged.

**Assumptions** behind the values below:
- every individual faces survival every tick, with no age effects;
- there is no fecundity selection;
- mates are drawn at random;
- selection is genic (multiplicative per copy) and weak;
- K is large and roughly constant.

**Consequences, in general form.** With φ = b/(1 + b), the fraction of survivors that are newborns:

| Quantity | General form | b = 1 |
|---|---|---|
| Generation time | (1 + b)/b ticks | 2 ticks |
| Neutral substitutions per site per tick | μ·b/(1 + b) | μ/2 |
| Effective size per tick | 4K(1 + b)²/(b(4b + 7)) | 16K/11 |
| Effective size per generation | 4K(1 + b)/(4b + 7) | 8K/11 |
| Neutral diversity | 4μK·4(1 + b)/(4b + 7) | (8/11)·4Kμ |
| Selection scale applied (K / Ne per tick) | b(4b + 7)/(4(1 + b)²) | 11/16 |

**Derivation.**
- **Coalescence.** Two gene copies coalesce in one tick with probability [2φ(1 − φ) + φ²(4b − 1)/(4b)]/(2K):
  - an adult and a newborn: 1/(2K);
  - two newborns: 1/(2K), unless both copies come from their first parents, in which case they coalesce only if the newborns are siblings;
  - two adults: never.
- **Selection.** Survival selection changes an allele's frequency by s·p(1 − p) per tick, so scaled selection is 4·Ne_tick·s. The fitness profiles are fitted for 4Kf, so SLiM-Tree multiplies selection coefficients by K/Ne_tick. As b grows, the life cycle approaches Wright–Fisher and the scale tends to 1.

**Checks.**
- *Neutral, b = 1:* substitutions were 0.496 ± 0.005 μ per tick (predicted 0.5). Diversity relative to Wright–Fisher was 0.713 ± 0.007 (predicted 0.727).
- *General b:* Neutral runs with b = 1, 2 and 3 (the generated script's reproduction callback edited to give b offspring; 10 replicates each). Substitution rates were 0.497, 0.655 and 0.738 μ per tick (predicted 0.500, 0.667, 0.750). Diversity was 0.718, 0.783 and 0.827 of 4Kμ (predicted 0.727, 0.800, 0.842). The predicted dependence on b holds, but all six values are 1–2% below prediction at K = 100. For rates, the Wright–Fisher suite shows the same deficit, so that is the measurement. For diversity it is probably the small-population effects the derivation leaves out, such as census fluctuation and self-mating.
- *Site profiles:* `tests/wf_validation` (`--model nonWF`) checks that site profiles reproduce their stationary distributions. On SLiM 5.2 with b = 1, all 25 scored checks pass. Without the correction, scaled selection would be 16/11 of what the profiles intend.

**Practical consequences:**
- **Time units: non-WF branch lengths are in ticks.** All times in a non-WF run are in ticks: branch lengths, the burn-in (`-b` × K ticks) and the `-o` output interval. One generation is (1 + b)/b ticks (2 for b = 1), so a branch of t ticks accrues the neutral divergence of t·b/(1 + b) generations. The default burn-in of 10K ticks is therefore 5K generations. With `-s`, SLiM-Tree converts substitutions to ticks: T/μ generations times the generation time; with `--branch_calibration takeover` it evaluates that approximation at the effective size per generation (8K/11) and multiplies by the generation time.
- **θ.** With the same `-n` and `-v`, non-WF neutral diversity is 8/11 of the Wright–Fisher value.
- **Run record.** Each run prints these values and records them in `<tree>_parameters.yaml` (`nonWF_*` keys).

## Branch-specific parameters

The `-d` flag accepts a YAML file that overrides simulation parameters on specific branches. Each top-level key must match a branch name in the Newick tree:

```yaml
A:
  n: 200
B:
  n: 600
  v: 0.000001
```

**In local mode** (no `-hpc`), only population size (`n` / `population_size`) may be changed per branch.

**In HPC mode** (`-hpc`), the following additional keys are supported:

| Key | Full name | Description |
|---|---|---|
| `n` | `population_size` | Population size |
| `v` | `mutation_rate` | Per-site mutation rate |
| `m` | `mutation_matrix` | 4×4 mutation rate matrix file |
| `r` | `recombination_rate` | Recombination rate |
| `k` | `sample_size` | Sample size at branch end |
| `sr` | `split_ratio` | Split ratio for non-WF branching |
| `ps` | `profile_shift` | Shift to a different fitness profile mid-tree |

> **Note:** Fitness profile shifts (`ps`) require `-hpc`. They are not supported in local mode, except with `--engine slimmer` (see [Simulation engines](#simulation-engines---engine)).

## dN/dS output (`-S`)

With `-S` alone or `--dnds_method takeover`, each branch gets a file in `selectionCalculationOutput/` with its dN, dS and the amino-acid changes that fixed. dN and dS follow Goldman & Yang (1994, *MBE*): they are K_a and K_s, the numbers of nonsynonymous substitutions per nonsynonymous site and of synonymous substitutions per synonymous site. The substitutions are the ones that fixed in the simulation, and the numbers of sites come from the model.

- **Counts.** At every tick the script finds nucleotide sites whose fixed state has changed in the population, and classes each change as synonymous or nonsynonymous from the codon's fixed state before and after. Changes to or from a stop codon are not counted.
- **Sites.** Each codon has three sites. They are split into synonymous and nonsynonymous sites in proportion to the mutational opportunity Σ π_i μ_ij for synonymous and for nonsynonymous single-nucleotide changes between sense codons, summed over the counted codons. π_i is a codon's frequency in its site's stationary distribution, as given in the input file, and μ_ij is the mutation rate. These proportions are Goldman & Yang's ρ_s^∞ and ρ_a^∞, so the numbers of sites per codon are 3ρ_s^∞ and 3ρ_a^∞.
- **Counted codons.** Only codons strictly inside a gene are used. Each gene's start codon and terminal stop codon, and all non-coding codons, are left out of both the counts and the numbers of sites. With `-N` every codon is used.
- **Branches.** With the SLiMmer engine or on an HPC run, a branch with its own fitness profiles or mutation matrix gets its own numbers of sites.

Each file gives the count, the number of sites and their quotient, in the form `dS: 12 / 221.4 = 0.0542`. dN/dS is the quotient of the two values. It equals the mutation–selection dN/dS of Spielman & Wilke (2015, *MBE*), with observed counts in place of expected rates. dS and dN are distances, so they grow with branch length: when synonymous changes are neutral, dS is expected to be close to the mutation rate per site times the number of generations.

The numbers of sites assume that codons are at the stationary distributions in the input file. That holds less well after a change of population size, on a branch after a profile shift, or with a mutation matrix (`-m`) that differs from the one implied by the stationary distributions.

### Counting along lines of descent

Use `--engine slimmer` with [SLiMmer 1.8.0 or later](https://github.com/dekoning-lab/SLiMmer/pull/13) for the two new modes. For example, on a tree in substitutions per site, run

```bash
slim-tree tree.nwk stationary_distributions.csv --engine slimmer \
  -s --branch_calibration descent --dnds_method both
```

`--dnds_method` (also `--dnds-method`) enables `-S`. Both counters use the same counted codons and branch-specific site denominators. Files are written under `selectionCalculationOutput/`.

| Method | Per-branch output | Measurement |
|---|---|---|
| `takeover` (default on both engines) | `<clade>_dNdS.txt` | Integer counts and fixed-codon changes |
| `descent` | `<clade>_descent_dNdS.tsv` | Changes in mean mutation counts along nucleotide lines of descent |
| `both` | Both files | One simulation per branch, with both counters active |

SLiMmer classifies each mutation in the haplotype where it occurs and skips changes involving a stop. Counters follow their nucleotide through recombination. Each distinct haplotype carries a representative history. The version 3 state preserves these histories across splits, so variants segregating in the parent can contribute as their frequencies change in its descendants. Tracking histories costs memory and state-file space and may change the random draws. Use `both` for paired comparisons.

Each TSV has a header and one row.

- `clade` and `generations` identify the branch and its duration excluding burn-in.
- `Dn_start` and `Ds_start` are the post-burn-in population means at the start. `Dn` and `Ds` are end minus start, weighted by haplotype copy count. A daughter starts at its parent's start plus its change. Root burn-in contributes zero to the root increment.
- `N_sites` and `S_sites` are the same numbers of sites used for takeovers. `dN` and `dS` divide the corresponding changes by these denominators. Zero sites give `NA`. `omega` is dN/dS when dN is nonnegative and dS is positive, and `NA` otherwise.

A short branch can have a negative increment when a common inherited history is lost. Keep these signed changes when pooling comparable replicates. Compute the ratio after pooling the components. A list of fixed codon changes applies only to takeovers.

`--branch_calibration` controls the number of generations with `-s`. It is independent of the counter choice. `-c` always counts nucleotide takeovers, including with `--dnds_method descent`. `--takeover_every` affects only takeover checks.

For a neutral comparison, run `SLIMMER=/path/to/slimmer python tests/wf_validation/check_descent.py --replicates 128` from the repository root. This holds the per-nucleotide mutation exposure Gμ at 0.6 on each branch and varies θ. Under `-N` and Jukes–Cantor mutation, all 64 codons can occur. Of 576 equally likely directed changes at equilibrium, 392 are sense-to-sense nonsynonymous and 134 are synonymous. For L codons the script compares raw counts with 3LGμ times 392/576 or 134/576. This accounts for skipped stops when testing absolute counts. It reports standard errors across independent trees.

## Simulation engines (`--engine`)

By default (`--engine slim`) SLiM-Tree writes SLiM scripts and runs them in SLiM. With `--engine slimmer` it runs each branch of the tree with SLiMmer, a separate Wright–Fisher simulator for SLiM-Tree's model that stores the population as distinct sequences with counts, which makes large populations affordable. SLiMmer is not part of this repository; the engine needs SLiMmer 1.7.0 or later (1.7.1 or later for `--slimmer_start scaled`, 1.8.0 or later for descent counts) on the `PATH` or given with `--slimmer`.

```bash
slim-tree my_tree.txt stationary_distributions.csv -n 10000 -c -S --engine slimmer --slimmer_start scaled --slimmer_start_N 2000 --jobs 4
```

**Burn-in.** From a monomorphic start, diversity takes about 10 N generations to settle, but mean fitness takes about 4 × 4N/θ generations, much longer than SLiM-Tree's default burn-in at low θ. With `--slimmer_start scaled` the root first runs a smaller population (same θ, ρ and 4Ns) long enough for both, scales it up to N, and then runs a short burn-in at full size; at large N this is far cheaper than a full-size burn-in. It saves time only when the smaller population is smaller than N: the default smaller size is N itself up to N = 10,000, so below that set `--slimmer_start_N` (1,000 or more). It is opt-in, so runs without it behave as before.

**Calibrating the scaled start with several replicate populations.** SLiM-Tree runs one population, so it cannot check convergence by comparing replicates. SLiMmer can do that on its own: `--burnin auto` runs the smaller populations of four or more replicates until their mean log-fitness and diversity, pooled over the replicates, stop changing (within `--burnin-tol`, default 1%). To calibrate, run it once with the root's settings, read how long the smaller population ran, and pass that to SLiM-Tree:

```bash
slimmer --N 10000 --codons 300 --mu 2.5e-6 --r 2.5e-8 --profiles stationary_distributions.csv \
        --start scaled --start-N 1000 --burnin auto --replicates 64 --threads 8 --out calibrate
# calibrate.params.json: start_generations (generations at start_N); divide by start_N
slim-tree my_tree.txt stationary_distributions.csv -n 10000 --engine slimmer --slimmer_start scaled \
        --slimmer_start_N 1000 --slimmer_start_burnin <start_generations / 1000>
```

Use the same `-n`, `-g`, `-v` (or `-m`), `-r` and stationary distributions (`--neutral` for `-N`). The calibration is approximate: SLiMmer computes fitnesses from the stationary distributions with its own defaults (profile assignment and stop handling), not SLiM-Tree's exact fitness table, so treat the length it finds as a guide and round it up.

Read the verdict under `burnin_auto` in `calibrate.params.json` before using the length. `passed` means the change was below the tolerance with 95% confidence. With too few replicates the check cannot resolve the tolerance, and SLiMmer stops at the default length or later and says so; then add replicates or loosen `--burnin-tol` rather than use that length. A trial on ARC (N = 10,000 from 1,000, 300 codons, θ = 0.1, 8 cores): with 8 or 32 replicates at the default 1% tolerance the check could not resolve it. With 64 replicates (109 s) it passed at 800,000 generations, twice the default length, so `--slimmer_start_burnin 800`; with 32 replicates and `--burnin-tol 0.02` (55 s) it passed at the same length. At half the default length mean log-fitness was still changing by −2.4% ± 0.4% between the last two thirds, and at the default length by −0.4% ± 0.4%. Each replicate also runs 0.5 N generations at full size after the check, which adds to the cost at large N.

**Existing options with the engine.** All other options mean what they do with SLiM. A few differ in detail:

- `-b`: with the monomorphic start, the root's burn-in is `-b` × N generations, as with SLiM. With `--slimmer_start scaled`, `-b` × N is the burn-in at full size after the scale-up (default 0.5 N).
- `-o`: SLiMmer writes its progress to `slimmerRuns/POP.log` for each branch; it does not output sequences every 100 generations.
- `-c`, `-S`: cheap with the engine (a check of the fixed line, not a scan of every genome); `--takeover_every` thins it further.
- `-hpc`, `-p`, `-t`, `-M`: one Slurm job per branch; `-d` can set `partition`, `time` and `memory` per branch. The job scripts load no modules: they call the slimmer binary and the Python that ran SLiM-Tree by absolute path, so both must sit on a filesystem the compute nodes see and run there as they are. A slimmer built with a module compiler (for example a newer gcc) needs that compiler's libstdc++ at run time; link it in with `-static-libstdc++ -static-libgcc`, or the jobs fail with `GLIBCXX_... not found`. Build with `-march=x86-64-v2` rather than `-march=native` when login and compute nodes differ.
- `-k`: as with SLiM, a number samples that many gene copies, two per individual, so `-k 4` writes four records per tip.
- `--slimmer_start`, `--slimmer_start_N`, `--slimmer_start_burnin` apply to the root only and cannot be set per branch in `-d`.

**How it runs.** Each branch is one SLiMmer process. The root starts from the ancestral sequence and runs the burn-in plus the root branch; every other branch loads its parent's population from the state file the parent saved, and runs `end − start` generations of its branch. At a split, the daughter's first generation is bred from the parent's last generation, drawn by fitness at the daughter's size, as in both SLiM modes (local scripts found the daughter by migration from the parent; HPC scripts load the parent and set the size). The fitness table is the one the SLiM scripts use (the fitted profiles, the neutral column and the two stop-model boundary columns), written to `slimmerRuns/fitness_table.csv` and used as given.

**Output.** SLiM-Tree writes the usual files (`nuc_FASTA/`, `aa_FASTA/`, `substitutionCountingOutput/`, `selectionCalculationOutput/`, `polymorphicSites/`) in the same formats, from each branch's state file, parameter record and requested logs. By default substitutions are counted by the same rule as the SLiM scripts: a nucleotide site whose recorded fixed base differs from the base every copy carries, checked every generation (`--takeover_every` thins the checks). `slimmerRuns/` holds the inputs, one `.cmd` file per branch with its command and seed, SLiMmer's logs and the state files of the tips; the state files of internal branches are deleted once their children have run, unless `--keep_states`. The parameters file records the SLiMmer version and every command.

**Options.**

| Option | Description |
|---|---|
| `--engine {slim,slimmer}` | Simulation engine (default `slim`) |
| `--slimmer PATH` | The slimmer binary (default `slimmer` on the `PATH`) |
| `--jobs J` | Branches run at once without `-hpc` (default 1) |
| `--slimmer_diploid {auto,on,off}` | Reproduction of diploid individuals as in SLiM (`on`), or of the 2N copies directly (`off`). `auto` (default) uses individuals on branches with N below 1,000, where the two differ measurably, and copies above |
| `--takeover_every G` | Generations between checks for fixed changes with `-c` or `-S` (default 1). If the interval does not divide the root burn-in, the root uses their greatest common divisor so its fixed sequence is checked exactly at the boundary. Daughter branches use the requested interval. Requested and effective intervals are recorded in each branch JSON file |
| `--slimmer_start {monomorphic,scaled}` | How the root population starts. `monomorphic` (default): every copy is the ancestral sequence, then the `-b` burn-in, as with SLiM. `scaled`: a smaller population with the same θ, ρ and 4Ns is equilibrated first and scaled up to N, followed by a burn-in of 0.5 N generations at full size unless `-b` is given. Recommended with this engine when N is above about 10,000, or with `--slimmer_start_N` below N |
| `--slimmer_start_N n` | Size of that smaller population; must divide `-n` (default: the largest such size at or below 10,000). Keep it at 1,000 or more |
| `--slimmer_start_burnin x` | Its run, in units of n generations (default: max(100, 40/θ), or 20 if neutral) |
| `--keep_states` | Keep the state files of internal branches |

With `-hpc`, each branch is one Slurm job that runs SLiMmer, writes its branch's output files and submits its children. With the SLiMmer engine, `-d` accepts every key in the table under [Branch-specific parameters](#branch-specific-parameters) except `sr`, with or without `-hpc`, so per-branch mutation rates, matrices, recombination rates, sample sizes and profile shifts also work locally.

**Not supported with `--engine slimmer`:** non-WF models (`-w`, `-sr`), the gene stop model (`--stop_model gene`) and backups (`-B`). SLiM-Tree stops with a message if one of them is given.

## Examples

The `Examples/` directory contains 11 worked examples (Ex_11 uses the SLiMmer engine). Each folder has an input tree and a command showing the flags used. Run any example from inside its folder:

```bash
cd Examples/Ex_1_Default_Simulation
slim-tree ex1_tree.txt stationary_distributions.csv
```

## Post-processing

The `DataPostProcessing/` directory contains scripts for downstream analysis of SLiM-Tree output, including branch length estimation and dN/dS calculations.

## Testing

Unit tests for the script writers and input handling are in `tests/` (`python -m pytest tests`). `tests/testSLiMmerEngine.py` tests the SLiMmer engine against a stand-in binary, and against the real one when `SLIMMER` names it. `tests/wf_validation/test_engine_outputs.py` checks the engine's output files against the ones the SLiM scripts write (needs SLiM 5), `tests/wf_validation/test_hpc_local_agree.py` checks that the local and HPC SLiM scripts start branches and count substitutions the same way (needs SLiM 5), and `suite.py --engine slimmer` runs the validation suite with SLiMmer. `tests/wf_validation/` checks that Wright–Fisher and non-WF simulations reproduce weak-mutation theory for substitution rates and stationary codon distributions; see its README.
