#Program to take in a tree in Newick file and output SLiM code to run a simulation from that tree

import utils
import os, sys, shlex, yaml

class SLiMTree:

    #Main script to run other commands
    def __init__(self):

        start_params = self.read_input()
        
        run_random_process = True
        
        #While loop prevents anscestral sequence from having the amino acid which is to be shifted to in case of a fitness shift
        while(run_random_process):
            start_params = self.process_fitness(start_params)
        
            #Get the data for each clade in the tree
            clades = utils.cladeReader.cladeReader(start_params)
            clade_dict_list = clades.get_clade_dict_list()
            run_random_process = clades.redo_random
                        

        #SLiMmer engine: one SLiMmer run per branch (utils/writeSLiMmer.py, utils/engineRunner.py)
        if(start_params.get("engine", "slim") == "slimmer"):
            self.run_slimmer_engine(clade_dict_list, start_params)
            return

        #Write and run the slim code
        self.write_slim_code(clade_dict_list, start_params)
        
        
        # Start the SLiM code to run
        if(start_params["high_performance_computing"]):
            os.system("sbatch \"" + start_params["filenames"][0] + "_p1.sh\"")
        else:
           os.system("slim \"" + start_params["filenames"][0] + "_p1.slim\"")


    #Read the input from the user
    def read_input(self):
    
        #Read and process input from user commands
        input_reader = utils.readInput.readInput()
        input_reader.process_input()
        start_params = input_reader.get_params()
        
        
        #Save input to file
        input_reader.save_input(start_params)
        return(start_params)
        
        
        
        
    #Process fitnesses from the starting parameters
    def process_fitness(self, start_params):
        
        fitness_finder = utils.findFitness.findFitness(start_params["codon_stationary_distributions"], start_params["neutral_evolution"])
        
        #If neutral evolution don't need to process the fitnesses, just get the ancestral_sequence
        if (start_params["neutral_evolution"]):
            start_params["ancestral_sequence"] = fitness_finder.find_ancestral_neutral(start_params["genome_length"])
            start_params["coding_seqs"] = utils.findCoding.findCoding(start_params["genome_length"]).get_coding_regions()
            
            #All neutral so fitness profile nums are also neutral
            start_params["fitness_profile_nums"] = [0] * start_params["genome_length"]
            start_params["scaling_value"] = 1
        
        else:
            #Read in the stationary distributions, processes fitness profiles and find ancestral sequences
            if(start_params["aa_fitness_distributions"] != None):
                fitness_finder.process_existing_fitness_file(start_params["aa_fitness_distributions"])
            else:
                fitness_finder.find_optimal_fitnesses(start_params["population_size"], start_params["high_performance_computing"], start_params["filenames"][1])

            #Stop-codon values for the chosen stop model (README, "Stop codons")
            fitness_finder.apply_stop_model(start_params["stop_model"], start_params["stop_penalty"], start_params["population_size"],
                                            os.path.dirname(start_params["filenames"][1]))

            start_params["fitness_profiles"], start_params["min_fitness"]  = fitness_finder.process_fitness_dists()
            
            
            #Get coding regions and find the ancestral sequence and assign fitness profiles to coding regions
            if(start_params["fasta_file"] == None):
                start_params["coding_seqs"] = utils.findCoding.findCoding(start_params["genome_length"], start_params["coding_ratio"],
                            start_params["gene_count"]).get_coding_regions()
                start_params["fitness_profile_nums"] = fitness_finder.define_fitness_profiles(True,
                        start_params["coding_seqs"], start_params["genome_length"])
                start_params["ancestral_sequence"] = fitness_finder.find_ancestral(start_params["coding_seqs"], 
                            start_params["fitness_profile_nums"])
            else:
                start_params["ancestral_sequence"], start_params["genome_length"] = fitness_finder.find_ancestral_fasta(start_params["fasta_file"])
                start_params["coding_seqs"] = utils.findCoding.findCoding(start_params["genome_length"]).get_coding_regions()

                #The site stop model scores each gene's first and last codon against ATG and the stop codons, so the supplied
                #ancestral sequence must start with ATG and end with a stop codon (SLiM codon numbers 14 and 48/50/56)
                codons = start_params["ancestral_sequence"]
                if (start_params["stop_model"] == "site" and (codons[0] != "14" or codons[-1] not in ("48", "50", "56"))):
                    print("With the site stop model, the ancestral sequence (-f) must start with ATG and end with a stop codon. Exiting.",
                          file=sys.stderr)
                    sys.exit(1)

                start_params["fitness_profile_nums"] = fitness_finder.define_fitness_profiles(False,
                        start_params["coding_seqs"], start_params["genome_length"])
                
                
                
            # Find the scaling factor for mostly neutral fitnesses
            start_params["scaling_value"] = fitness_finder.find_fitness_scaling(start_params["fitness_profile_nums"], 
                        start_params["coding_ratio"] != 1)
        
        start_params["stat_mat"] = fitness_finder.get_stationary_mat()
                            
                            
        #If dN/dS is being calculated find the denominators
        if(start_params["calculate_selection"]):
            #Only codons inside genes count: start and terminal stop codons and non-coding codons are left out
            start_params["selection_sites"] = utils.calculateSelectionDenominators.selection_sites(start_params["coding_seqs"],
                        start_params["genome_length"], start_params["neutral_evolution"])
            sel_denom = utils.calculateSelectionDenominators.calculateSelectionDenominators(start_params["stat_mat"],
                        start_params["fitness_profile_nums"], start_params["mutation_rate"], start_params["mutation_matrix"],
                        start_params["selection_sites"])
            start_params["dn_denom"] = sel_denom.get_dn()
            start_params["ds_denom"] = sel_denom.get_ds()
            
        
        start_params["fitness_finder"] = fitness_finder
        
        return(start_params)


  
    #Write the SLiMmer inputs and commands, record them in the parameters file, then run the branches (or submit the
    #root's Slurm job with -hpc)
    def run_slimmer_engine(self, clade_dict_list, start_params):
        minimum = (utils.engineRunner.MIN_SLIMMER_VERSION_SCALED if start_params.get("slimmer_start") == "scaled"
                   else utils.engineRunner.MIN_SLIMMER_VERSION)
        if start_params.get("dnds_method") in ("descent", "both"):
            minimum = utils.engineRunner.MIN_SLIMMER_VERSION_DESCENT
        version = utils.engineRunner.require_slimmer(start_params["slimmer"], minimum)
        specs = utils.writeSLiMmer.writeSLiMmer(start_params).write_branches(clade_dict_list)

        parameter_file = start_params["filenames"][1] + "_parameters.yaml"
        with open(parameter_file) as f:
            recorded = yaml.safe_load(f) or {}
        recorded["slimmer_version"] = version
        recorded["slimmer_commands"] = {s["pop_name"] + " (" + s["clade_name"] + ")": " ".join(shlex.quote(a) for a in s["command"])
                                        for s in specs}
        with open(parameter_file, "w") as f:
            yaml.dump(recorded, f)

        if(start_params["high_performance_computing"]):
            root_script = utils.engineRunner.write_hpc(specs, os.path.dirname(os.path.abspath(__file__)))
            os.system("sbatch \"" + root_script + "\"")
        else:
            utils.engineRunner.run_local(specs, start_params["jobs"], start_params["output_gens"])


    #Using the dictionary of the data from the clades, write slim code to represent the phylogeny
    def write_slim_code (self, clade_dict_list, start_params):

        #Open SLiM writer based on tool type and write the initialize statement
        if(start_params["high_performance_computing"]):
            slim_writer = utils.writeSLiMHPC.writeSLiMHPC(start_params)
        else:
            slim_writer = utils.writeSLiM.writeSLiM(start_params)

        #Write a script for each clade which will be run sequentially
        if (start_params["nonWF"]):
            #If this is a non-Wright-Fisher model, use a different write_subpop function
            for clade in clade_dict_list:
                slim_writer.write_subpop_nonwf(clade);
        else:            
            for clade in clade_dict_list:
                slim_writer.write_subpop(clade)

        if(not start_params["high_performance_computing"]):
            slim_writer.close_file()




def main():
    SLiMTree()

if __name__=='__main__':
    main()
