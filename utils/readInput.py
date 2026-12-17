#Script which reads user input for slim-tree and writes to dictionary which is returned to main slim-tree

import argparse, sys, os, yaml, pandas, copy, shutil
import numpy as np
from utils import convertTree, nonWFLifeCycle

#Options that only the SLiMmer engine uses
ENGINE_OPTIONS = ["engine", "slimmer", "jobs", "slimmer_diploid", "takeover_every", "keep_states", "slimmer_run_dir",
                  "slimmer_start", "slimmer_start_N", "slimmer_start_burnin"]

class readInput:
    def __init__(self):
        pass
        
    #Run all commands to get the input from the user
    def process_input(self):
        args = self.read_user_input()
        if(not self.check_arguments(args)):
            sys.exit(1)
            
        self.param_dict = self.make_param_dict(args)
        self.param_dict["filenames"] = self.process_filenames(args.input_tree, args.backup, args.high_performance_computing, args.calculate_selection, args.count_subs, args.polymorphisms)
        if (args.engine == "slimmer"):
            self.param_dict["slimmer_run_dir"] = self.make_slimmer_run_dir(args.input_tree)

        if args.substitutions:
            with open(args.input_tree, 'r') as f:
                tree_str = f.read()
            #Total per-site rate of mutation away from a base: -v, or with -m the mean over the four bases (the sum of
            #the 12 off-diagonal rates divided by 4), which equals -v for the Jukes-Cantor matrix SLiM-Tree writes for -v
            if args.mutation_matrix is not None:
                mu = float(args.mutation_matrix[0].sum().sum()) / 4
            else:
                mu = args.mutation_rate
            calibration = self.param_dict["branch_calibration"]
            #Non-WF branch lengths are in ticks: convert with the effective population size per generation and scale
            #generations to ticks (utils/nonWFLifeCycle.py)
            if self.param_dict["nonWF"]:
                self.param_dict["input_tree_string"] = convertTree.substitutions_to_generations(
                    tree_str, args.population_size * nonWFLifeCycle.ne_per_generation_ratio(), mu,
                    ticks_per_generation = nonWFLifeCycle.generation_time(), tree_length = args.tree_length,
                    calibration = calibration)
            else:
                self.param_dict["input_tree_string"] = convertTree.substitutions_to_generations(
                    tree_str, args.population_size, mu, tree_length = args.tree_length, calibration = calibration)
            print("Branch lengths: substitutions per site converted to " + ("ticks" if self.param_dict["nonWF"] else "generations") +
                  (" with T/mu" if calibration == "descent" else " with the takeover calibration") +
                  ("" if args.tree_length is None else ", after rescaling the tree to a total length of " +
                   format(args.tree_length, "g") + " substitutions per site") + ".")

        #Say how stop codons are treated (see README, "Stop codons")
        if not self.param_dict["neutral_evolution"]:
            if self.param_dict["stop_model"] == "site":
                print("Stop codons: site model, penalty S_stop = " + format(self.param_dict["stop_penalty"], "g") +
                      " (per-copy log-fitness gap " + format(self.param_dict["stop_penalty"] / (4.0 * args.population_size - 2.0), ".4g") +
                      " below each site's worst amino acid, calibrated at N = " + str(args.population_size) + ").")
            else:
                print("Stop codons: gene model (null alleles; fitness factors 1, 1 - h*s_hom, 1 - s_hom with h = " +
                      format(self.param_dict["null_dominance"], "g") + ", s_hom = " + format(self.param_dict["null_cost"], "g") + ").")

        #Non-WF runs differ from Wright-Fisher runs with the same -n and -v; say how (see README, "Non-WF models")
        if self.param_dict["nonWF"]:
            print("Non-WF model: one generation = " + format(nonWFLifeCycle.generation_time(), "g") + " ticks; Ne per generation = " +
                  format(nonWFLifeCycle.ne_per_generation_ratio(), ".4g") + " x population size" +
                  ("" if self.param_dict["neutral_evolution"] else "; selection coefficients scaled by " +
                   format(nonWFLifeCycle.selection_scale(), ".4g")) +
                  ". These values assume SLiM-Tree's non-WF life cycle (utils/nonWFLifeCycle.py).")
        
        


    #Read input parameters from the user
    def read_user_input(self):

        #Set up starting parameters dictionary
        self.starting_parameters = {}

        #Parse for arguments given by the user
        parser = argparse.ArgumentParser(description='Wrapper program to make slim scripts from a newick formatted' +
                                'phylogeny with realistic fitness effects using either fitness profiles or structure-based fitness effects.')
        
        #Main tree that is a required argument
        parser.add_argument('input_tree', type = str, help = 'newick formatted tree file with branch lengths in generations (ticks for non-WF models)')
        
        #Table of possible stationary distributions - which we convert to fitness effects, can also input fitness effects
        parser.add_argument('codon_stationary_distributions', type = str, help = 'file containing a series of stationary codon ' +
                                'distributions from which to calculate fitness. Type null if neutral evolution (-N) flag')
        parser.add_argument('-fd', '--aa_fitness_distributions', type = str, help = 'file containing a amino acid fitnesses')
                
        #High performance computing parameters - allows for computation using Slurm
        parser.add_argument('-hpc','--high_performance_computing', action='store_true', default=False, help = 'boolean flag to turn on ' +
                                'slim-tree high performance computing. Slurm is required')
        parser.add_argument('-p', '--partition', type = str, help = 'partition to run Slurm o n - required if using high performance computing')
        parser.add_argument('-t', '--time', type = str, help = 'maximum time to run each simulation for - suggested time is the maximum ' +
                                'time available for a partition - required if using high performance computing')
        parser.add_argument('-M', '--memory', type = str, help = 'memory to request per Slurm job, e.g. 16g or 32000M - required if using high performance computing')

        #Simulation parameters
        parser.add_argument('-w', '--nonWF', action='store_true', default=False, help = 'boolean flag to specify that a non-wright-fisher ' +
                                'model should be used in lieu of a wright-fisher model.')
        
               
        #Arguments for specifying population parameters
        parser.add_argument('-n','--population_size', help = 'starting population size for the simulation, default = 100', type = int, default = 100)
        parser.add_argument('-b','--burn_in_multiplier', type=int, default = 10, help = 'value to multiply population size by ' +
                                    'for burn in (generations; ticks for non-WF models), default = 10')
        parser.add_argument('-r','--recombination_rate', help = 'recombination rate, default = 2.5e-8', type=float, default = 2.5e-8)
        parser.add_argument('-v','--mutation_rate', help = 'starting mutation rate for the simulation, default = 2.5e-6', type=float, default = 2.5e-6)
        parser.add_argument('-m', '--mutation_matrix',  type = self.make_mutation_matrix, help = 'CSV file specifying a 4 by 4 mutation ' +
                                    'rate matrix specifying rates from nucleotide to nucleotide. Nucleotides should be in alphabetical order (A, C, G, T) with no headers. Diagonal must be 0. If mutation rate matrix is supplied, mutation rate will be ignored')
        
        
        #Specify population parameters for specific branches
        parser.add_argument('-d','--tree_data_file', nargs = 1, type=str, help = 'file to change the population size ' +
                                    'for specific branches using YAML formatting. When using HPC, other parameters may also be changed.')
                
        
        #Genome parameters
        parser.add_argument('-g','--genome_length', help = 'length of the genome - amino acids, default = 300', type=int, default = 300)
        parser.add_argument('-G', '--gene_count', type = int, default = 1, help = "number of genes to be simulated by the model, default = 1")
        parser.add_argument('-C', '--coding_ratio', type = float, default = 1.0, help = "ratio of the genome which is coding, default = 1.0")
        
        
        #Fitness profile calculations
        parser.add_argument('-f', '--fasta_file', type = str, default = None, help = 'fasta file containing ancestral sequence (amino acids), replaces random creation of ancestral sequence. Fitness profiles for each amino acid are required')
        
        
        #Tree parameters
        parser.add_argument('-k','--sample_size', help = 'size of sample obtained from each population at a  tree tip at the end of the simulations.' +
                                    'Input \'all\' for the every member of the tree tip samples and consensus for the consensus sequence of the ' + 
                                    'population at each tip. default = all', type=str, default = 'all')
        parser.add_argument('-sr', '--split_ratio', help = 'proportion of a population that goes into the first daughter branch at a tree ' +
                                    'branching point in non-wright fisher models. must be ratio between 0 and 1.0. default = 0.5', 
                                    type = float, default = 0.5)


	      #Flags to turn on and off simulation functions
        parser.add_argument('-c','--count_subs', action='store_true', default=False, help = 'boolean flag to turn on substitution counting. ' +
                                    'This will slow down simulations')
        parser.add_argument('-o','--output_gens', action='store_true', default=False, help = 'boolean flag to output every 100th generation (tick for non-WF models). ' +
                                    'This can be helpful in tracking simulation progression')
        parser.add_argument('-B','--backup', action='store_true', default=False, help = 'boolean flag to turn on backups of the simulations, ' +
                                    'allowing a restart of simulations if required. This will increase space and time complexity')
        parser.add_argument('-P', '--polymorphisms', action='store_true', default=False, help = 'boolean flag to turn on the creation of file ' +
                                    'specifying all polymorphic and fixed states at the end of a branch')
        parser.add_argument('-S', '--calculate_selection', action='store_true', default=False, help = 'boolean flag that turns on calculations ' +
                                    'of selection by counting synonymous and non-synonymous fixed substitutions')
        parser.add_argument('--dnds_method', '--dnds-method', choices = ['takeover', 'descent', 'both'], default = None,
                            help = 'enable -S and choose the dN/dS counter. Default: takeover. Descent and both need ' +
                                   '--engine slimmer with SLiMmer 1.8.0 or later. Independent of --branch_calibration.')
        parser.add_argument('-N', '--neutral_evolution', action='store_true', default=False, help = 'boolean flag to run neutral evolution ' +
                                    'instead of fitness based evolution')
        parser.add_argument('--stop_model', choices = ['site', 'gene'], default = 'site', help = 'how stop codons affect fitness: ' +
                                    '"site" (default) scores a stop as one more state at each site, worse than every amino acid there by ' +
                                    'the scaled penalty --stop_penalty, with dedicated profiles for each gene\'s start and terminal stop codon; ' +
                                    '"gene" makes a gene with a changed start/stop codon or a premature stop a null allele (see --null_cost)')
        parser.add_argument('--stop_penalty', type = float, default = 100.0, help = 'site stop model: population-scaled per-copy penalty ' +
                                    'S_stop = (4N - 2) x log-fitness gap between a stop and the worst amino acid at a site (default 100)')
        parser.add_argument('--null_cost', type = float, default = 1.0, help = 'gene stop model: fitness cost s_hom of having no ' +
                                    'functional copy of a gene, between 0 and 1 (default 1, lethal)')
        parser.add_argument('--null_dominance', type = float, default = 0.5, help = 'gene stop model: dominance h of a null allele; ' +
                                    'one functional copy multiplies fitness by 1 - h x s_hom (default 0.5)')
        parser.add_argument('-s', '--substitutions', action='store_true', default=False, help = 'boolean flag to indicate that the input tree ' +
                                    'has branch lengths in substitutions per site; slim-tree will convert them to generations (ticks for non-WF ' +
                                    'models) before running the simulation. By default each branch of length T becomes T/mu generations, ' +
                                    'with mu the per-site mutation rate (-v, or the mean rate away from a base with -m), and the ' +
                                    'branch lengths are used as given')
        parser.add_argument('--tree_length', '--tree-length', type = float, default = None, help = 'with -s: rescale the ' +
                                    'branch lengths so that they sum to this total, in substitutions per site, before converting them ' +
                                    '(default: use the branch lengths as given)')
        parser.add_argument('--branch_calibration', '--branch-calibration', choices = ['descent', 'takeover'], default = None,
                                    help = 'with -s: how substitutions per site become generations. descent (default): T/mu, the ' +
                                    'time for a line of descent to accumulate T substitutions per site. takeover: SLiM-Tree\'s ' +
                                    'earlier approximation, T x (1 + 4Nv - 10.32 N^2 v^2)/v')


        #Simulation engine (see README, "Simulation engines")
        parser.add_argument('--engine', choices = ['slim', 'slimmer'], default = 'slim', help = 'simulation engine: slim (default) ' +
                                    'writes and runs SLiM scripts; slimmer runs each branch as one SLiMmer process (Wright-Fisher only)')
        parser.add_argument('--slimmer', type = str, default = 'slimmer', help = 'SLiMmer engine: path of the slimmer binary ' +
                                    '(default: slimmer on the PATH)')
        parser.add_argument('--jobs', type = int, default = 1, help = 'SLiMmer engine: branches run at once without HPC, default = 1')
        parser.add_argument('--slimmer_diploid', '--slimmer-diploid', choices = ['auto', 'on', 'off'], default = 'auto',
                                    help = 'SLiMmer engine: individual-level (diploid) reproduction as in SLiM: auto (default) uses it on ' +
                                    'branches whose population size is below 1,000 and reproduces the 2N copies directly above that')
        parser.add_argument('--takeover_every', '--takeover-every', type = int, default = 1, help = 'SLiMmer engine with -c or -S: ' +
                                    'generations between checks for fixed changes (default 1, every generation as with SLiM)')
        parser.add_argument('--slimmer_start', '--slimmer-start', choices = ['monomorphic', 'scaled'], default = 'monomorphic',
                                    help = 'SLiMmer engine: how the root population starts. monomorphic (default): every copy is the ' +
                                    'ancestral sequence, as with SLiM, then the -b burn-in. scaled: a smaller population with the same ' +
                                    'theta, rho and 4Ns is equilibrated first and scaled up to N, then a short burn-in at full size ' +
                                    '(0.5 N generations unless -b is given); recommended for large N')
        parser.add_argument('--slimmer_start_N', '--slimmer-start-N', type = int, default = None, help = 'SLiMmer engine with ' +
                                    '--slimmer_start scaled: size of the smaller population; must divide -n (default: SLiMmer\'s, the ' +
                                    'largest such size at or below 10,000); 1,000 or more is recommended')
        parser.add_argument('--slimmer_start_burnin', '--slimmer-start-burnin', type = float, default = None, help = 'SLiMmer engine ' +
                                    'with --slimmer_start scaled: length of the smaller population\'s run in units of its size ' +
                                    '(default: SLiMmer\'s, max(100, 40/theta), or 20 if neutral)')
        parser.add_argument('--keep_states', '--keep-states', action = 'store_true', default = False, help = 'SLiMmer engine: keep the ' +
                                    'population state files of internal branches (slimmerRuns/) instead of deleting them once used')


        #Get arguments from user
        arguments = parser.parse_args()
        if arguments.dnds_method is not None:
            arguments.calculate_selection = True
        
        return (arguments)
        
    
        
    #Command to make string version of mutation matrix from csv file
    def make_mutation_matrix(self, mutation_matrix):
        mut_mat = pandas.read_csv(mutation_matrix, header = None)
        nrow = mut_mat.shape[0]
        ncol = mut_mat.shape[1]

        #Check that mutational matrices is 4 by 4
        if (nrow != 4 or ncol != 4):
            print("Mutational matrices must be 4 by 4. Representing mutations from " +
                "nucleotide to nucleotide.", file=sys.stderr)
            sys.exit(1)

        
        mut_mat.columns = ["A","C","G","T"]
        mut_mat = mut_mat.to_numpy()

        #Check to make sure that mutations from nucleotide to itself are 0
        diag_sum = sum(np.diag(mut_mat))

        if(diag_sum != 0):
            print("All mutations from a nucleotide to itself must be 0.", file=sys.stderr)
            sys.exit(1)


        #Make and return string of the mutational matrix
        mut_mat_str = "matrix(c(" + np.array2string(mut_mat.flatten(), separator=', ', max_line_width = None, floatmode = 'maxprec')[1:-1] + "), ncol = 4, byrow = T)"
        return (mut_mat, mut_mat_str)
        
        
   #Go through arguments and make sure that the user hasn't provided any arguments that cannot be processed     
    def check_arguments (self, arguments):
        
        arguments_pass = True
        if (getattr(arguments, "dnds_method", None) in ("descent", "both") and getattr(arguments, "engine", "slim") != "slimmer"):
            print("--dnds_method descent and both require --engine slimmer. Closing program.", file=sys.stderr)
            arguments_pass = False
    
        #Check to see if user has selected high performance computing. If using ensure that time and partition are given
        hpc = arguments.high_performance_computing
        if (hpc and (arguments.partition == None or arguments.time == None)):
            print("When using high performance computing, partition and time data must be provided. Closing program.", file=sys.stderr)
            arguments_pass = False

        #Options the SLiMmer engine does not support
        if (getattr(arguments, "engine", "slim") == "slimmer"):
            refused = []
            if (arguments.nonWF):
                refused.append("-w (non-WF models)")
            if (any(a == "-sr" or a.startswith("--split_ratio") or a.startswith("-sr=") for a in sys.argv[1:])):
                refused.append("-sr (non-WF split ratio)")
            if (arguments.stop_model == "gene"):
                refused.append("--stop_model gene")
            if (arguments.backup):
                refused.append("-B (backups)")
            if (refused):
                print("--engine slimmer does not support " + ", ".join(refused) + ". Use --engine slim for these. Closing program.",
                      file=sys.stderr)
                arguments_pass = False
            if (arguments.slimmer_start != "scaled" and (arguments.slimmer_start_N is not None or arguments.slimmer_start_burnin is not None)):
                print("--slimmer_start_N and --slimmer_start_burnin need --slimmer_start scaled. Closing program.", file=sys.stderr)
                arguments_pass = False
            if (arguments.slimmer_start_N is not None and (arguments.slimmer_start_N < 2 or arguments.population_size % arguments.slimmer_start_N)):
                print("--slimmer_start_N must be at least 2 and divide the population size (-n). Closing program.", file=sys.stderr)
                arguments_pass = False
            elif (arguments.slimmer_start_N is not None and arguments.slimmer_start_N < 1000):
                print("Warning: --slimmer_start_N below 1,000 leaves the scaled-up population slightly less diverse than " +
                      "one equilibrated at full size (about 1% at 250-500). 1,000 or more is recommended.", file=sys.stderr)
            if (arguments.jobs < 1 or arguments.takeover_every < 1):
                print("--jobs and --takeover_every must be at least 1. Closing program.", file=sys.stderr)
                arguments_pass = False

        #Options for converting a tree in substitutions per site (-s)
        if (not getattr(arguments, "substitutions", False) and (getattr(arguments, "tree_length", None) is not None or
                                                               getattr(arguments, "branch_calibration", None) is not None)):
            print("--tree_length and --branch_calibration only apply with -s (branch lengths in substitutions per site). " +
                  "Closing program.", file=sys.stderr)
            arguments_pass = False
        if (getattr(arguments, "tree_length", None) is not None and arguments.tree_length <= 0):
            print("--tree_length must be positive. Closing program.", file=sys.stderr)
            arguments_pass = False

        #Check the stop-model parameters
        if (arguments.stop_penalty < 0):
            print("--stop_penalty must not be negative. Closing program.", file=sys.stderr)
            arguments_pass = False
        if (not 0 <= arguments.null_cost <= 1 or not 0 <= arguments.null_dominance <= 1):
            print("--null_cost and --null_dominance must be between 0 and 1. Closing program.", file=sys.stderr)
            arguments_pass = False

        #Check to make sure gene count and coding ratio are valid
        if (arguments.gene_count <= 0 or arguments.gene_count > arguments.genome_length):
            print("Number of genes must be greater than 0 and less than the length of the genome. Closing program.", file=sys.stderr)
            arguments_pass = False;

        if (arguments.coding_ratio <= 0 or arguments.coding_ratio > 1.0):
            print("Coding ratio must be greater than 0 and less than or equal to 1. Please re-enter as a ratio (0, 1]. Closing program.", file=sys.stderr)
            arguments_pass = False;


        #Ensure that if users the user has only one gene present if using a fasta file
        if (arguments.fasta_file != None and (arguments.coding_ratio != 1.0 or arguments.gene_count != 1)):
            print("When specifying an ancestral sequence with a fasta file, the sequence of only one fully coding gene should be provided. " +
                    "Closing program.", file=sys.stderr)
            arguments_pass = False;            
            
        return(arguments_pass)
      
      
        
    
        
    
    #Read input tree to make output file names
    def process_filenames(self, tree_name, backup, hpc, calculate_selection, count_subs, polymorphisms):
    
        # Find where data needs to be output to, set up documents and folders accordingly accordingly
        output_file_start = os.getcwd() + '/' + os.path.splitext(os.path.basename(tree_name))[0]
        split_starting_output = output_file_start.split('/')
        
        #Find names of directories
        output_files_directory = "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/slimScripts"
        
        #Make output file directories
        try:
            os.mkdir(output_files_directory)
        # Catch recreation of folder, allow user to specify whether files should be overwritten
        except OSError:
            cont = input ("The required directories already exits, program files will be overwritten, continue (y/n)?")
            while(cont != "y"):
                if(cont == "n"):
            	    sys.exit(0)
                cont = input("Continue? Please enter y or n")
            
            shutil.rmtree(output_files_directory)
            os.mkdir(output_files_directory)
            
        #nuc
        nuc_FASTA_files_directory = "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/nuc_FASTA"
        try:
           os.mkdir(nuc_FASTA_files_directory)
        except OSError:
            shutil.rmtree(nuc_FASTA_files_directory)
            print("using the same nuc_FASTA folder", file=sys.stderr)
            os.mkdir(nuc_FASTA_files_directory)
        
        #aa
        aa_FASTA_files_directory = "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/aa_FASTA"
        try:
           os.mkdir(aa_FASTA_files_directory)
        except OSError:
            shutil.rmtree(aa_FASTA_files_directory)
            print("using the same aa_FASTA folder", file=sys.stderr)
            os.mkdir(aa_FASTA_files_directory)
 
        #Set up where files will be output to 
        output_filename = output_files_directory + "/" + split_starting_output[-1]
        
        filenames = [output_filename, output_file_start, None, None, None, None, None,
                     nuc_FASTA_files_directory, aa_FASTA_files_directory]
        
        #Make backup folder
        if(backup):
            backup_files_directory = "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/backupFiles"
            try:
                os.mkdir(backup_files_directory)
            except OSError:
                shutil.rmtree(backup_files_directory)
                print("using same backup folder", file=sys.stderr)
                os.mkdir(backup_files_directory)
            
            filenames [2] = backup_files_directory
        
        #Make folder for output and err files
        if(hpc):
            slurm_directory =  "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/slurmOutput"
            try:
                os.mkdir(slurm_directory)
            except OSError:
                shutil.rmtree(slurm_directory)
                print("using same slurm folder", file=sys.stderr)
                os.mkdir(slurm_directory)
            filenames [3] = slurm_directory
            
        #Make folder for selection denominators
        if(calculate_selection):
            slurm_directory =  "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/selectionCalculationOutput"
            try:
                os.mkdir(slurm_directory)
            except OSError:
                shutil.rmtree(slurm_directory)
                print("using same selection folder", file=sys.stderr)
                os.mkdir(slurm_directory)
            filenames [4] = slurm_directory
        
        #Make folder for substitution counting
        if(count_subs):
            slurm_directory =  "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/substitutionCountingOutput"
            try:
                os.mkdir(slurm_directory)
            except OSError:
                shutil.rmtree(slurm_directory)
                print("using same substitution counting folder", file=sys.stderr)
                os.mkdir(slurm_directory)
            filenames [5] = slurm_directory
        
        #Make folder for polymorphic sites
        if(polymorphisms):
            slurm_directory =  "/".join(split_starting_output[0:(len(split_starting_output)-1)]) + "/polymorphicSites"
            try:
                os.mkdir(slurm_directory)
            except OSError:
                shutil.rmtree(slurm_directory)
                print("using same polymorphisms folder", file=sys.stderr)
                os.mkdir(slurm_directory)
            filenames [6] = slurm_directory
        
        return filenames
    
    
    
    #SLiMmer engine: the folder for its input files, commands, state files and logs (slimmerRuns, beside slimScripts)
    def make_slimmer_run_dir(self, tree_name):
        output_file_start = os.getcwd() + '/' + os.path.splitext(os.path.basename(tree_name))[0]
        run_dir = "/".join(output_file_start.split('/')[:-1]) + "/slimmerRuns"
        if (os.path.isdir(run_dir)):
            shutil.rmtree(run_dir)
            print("using the same slimmerRuns folder", file=sys.stderr)
        os.mkdir(run_dir)
        return run_dir


    #Read through user input and process into a dictionary of starting parameters
    def make_param_dict(self, arguments):
    
        # Set up the starting parameters
        param_dict = copy.deepcopy(vars(arguments))
        if param_dict.get("dnds_method") is None:
            param_dict.pop("dnds_method", None)
        
        #Figure out burn in time
        param_dict["burn_in"] = arguments.burn_in_multiplier * arguments.population_size

        #SLiMmer engine with the scaled start: the smaller population is equilibrated first, so the burn-in at full size
        #defaults to 0.5 N generations unless -b is given
        if (getattr(arguments, "engine", "slim") == "slimmer" and getattr(arguments, "slimmer_start", "monomorphic") == "scaled"
                and not any(a == "-b" or a.startswith("--burn_in_multiplier") or (a.startswith("-b") and a[2:].isdigit())
                            for a in sys.argv[1:])):
            param_dict["burn_in"] = int(round(0.5 * arguments.population_size))
        del param_dict["burn_in_multiplier"]
      
        #Figure out if jukes_cantor
        param_dict["jukes_cantor"] = arguments.mutation_matrix == None

        #Tree conversion options are kept only with -s; T/mu is the default calibration
        if (getattr(arguments, "substitutions", False)):
            param_dict["branch_calibration"] = arguments.branch_calibration or "descent"
        else:
            param_dict.pop("tree_length", None)
            param_dict.pop("branch_calibration", None)

        
        return(param_dict)
       
        
        
    #Save input given by user to a file so that it can be viewed/remembered after running the simulation
    def save_input(self, param_dict):
        
        param_dict_dump = copy.deepcopy(param_dict)
        file_start = param_dict_dump["filenames"][1]
        
        # If this is a jukes cantor model add theta to dictionary
        if (param_dict_dump["jukes_cantor"]):
            param_dict_dump["theta"] = 4*param_dict_dump["mutation_rate"]*param_dict_dump["population_size"]
        else: #If not a jukes cantor model, get human readable matrix and find average mutation rate and average theta
            param_dict_dump["mean_mutation_rate"] = float(param_dict_dump["mutation_matrix"][0].sum().sum()) /12   #Takes average of 4 by 4 matrix and removes the diagonals from estimation
            param_dict_dump["mutation_matrix"] = param_dict_dump["mutation_matrix"][1]
            param_dict_dump["average_theta"] = 4*param_dict_dump["mean_mutation_rate"]*param_dict_dump["population_size"]
            param_dict_dump.pop("mutation_rate")
            
        method = param_dict_dump.get("dnds_method", "takeover")
        if param_dict_dump.get("count_subs") or (param_dict_dump.get("calculate_selection") and method != "descent"):
            param_dict_dump["substitution_count_method"] = "nucleotide takeovers"
            param_dict_dump["substitution_count_includes_root_burn_in"] = False
        if param_dict_dump.get("calculate_selection"):
            if method != "descent":
                param_dict_dump["dnds_classification"] = "codon amino acids before and after each takeover check"
            if method in ("descent", "both"):
                param_dict_dump["descent_classification"] = "change in population mean counts of sense-to-sense mutations along nucleotide lines of descent"
                param_dict_dump["descent_includes_root_burn_in"] = False

        #Record the population size the stop penalty is calibrated at (site stop model)
        if (not param_dict_dump["neutral_evolution"] and param_dict_dump["stop_model"] == "site"):
            param_dict_dump["stop_penalty_reference_N"] = param_dict_dump["population_size"]

        #Non-WF models: record what SLiM-Tree's non-WF life cycle implies (utils/nonWFLifeCycle.py)
        if (param_dict_dump["nonWF"]):
            param_dict_dump["nonWF_offspring_per_tick"] = nonWFLifeCycle.OFFSPRING_PER_TICK
            param_dict_dump["nonWF_generation_time_ticks"] = nonWFLifeCycle.generation_time()
            param_dict_dump["nonWF_Ne_per_generation_over_population_size"] = nonWFLifeCycle.ne_per_generation_ratio()
            if (not param_dict_dump["neutral_evolution"]):
                param_dict_dump["nonWF_selection_scale"] = nonWFLifeCycle.selection_scale()
            if (param_dict_dump["jukes_cantor"]):
                param_dict_dump["nonWF_theta_per_generation"] = param_dict_dump["theta"] * nonWFLifeCycle.ne_per_generation_ratio()

        #Engine options are recorded only when the SLiMmer engine is used
        if (param_dict_dump.get("engine", "slim") == "slim"):
            for key in ENGINE_OPTIONS:
                param_dict_dump.pop(key, None)

        #Remove filenames from data for datafile
        param_dict_dump.pop("filenames")
        
        # Save starting parameters for later reference
        parameter_file = open(file_start + "_parameters.yaml", 'w')
        yaml.dump(param_dict_dump,parameter_file)
        parameter_file.close()
       
        
    
    #Return the dictionary of starting parameters
    def get_params(self):
        return(self.param_dict)
        
        



if __name__ == '__main__':
    input_reader = readInput()
    input_reader.process_input()


       
