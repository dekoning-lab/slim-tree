
import unittest
from unittest import mock
from utils import readInput
from contextlib import redirect_stderr
import os, io
import numpy
import builtins
import copy
import filecmp


class testReadInput(unittest.TestCase):

    def setUp(self):
        self.input_reader = readInput.readInput()
        self.test_file_path = os.path.dirname(os.path.realpath(__file__))  + "/testFiles"
        
        
        #Set arguments to defaults with test tree
        class arguments:
            def __init__(self, file_path):
                self.input_tree = file_path + "/test_tree.txt"
                self.codon_stationary_distributions = file_path + "/table_stationary_distributions"
                self.aa_fitness_distributions = None
                self.high_performance_computing = False
                self.partition = 'apophis'
                self.time = '12:00:00'
                self.memory = None
                self.nonWF = True
                self.population_size = 100
                self.burn_in_multiplier = 10
                self.recombination_rate = 2.5e-8
                self.mutation_rate = 2.5e-6
                self.mutation_matrix = None
                self.tree_data_file = None
                self.gene_count = 1
                self.genome_length = 500
                self.coding_ratio = 1.0
                self.fasta_file = None
                self.sample_size = 'all'
                self.split_ratio = 0.5
                self.count_subs = False
                self.output_gens = False
                self.backup = False
                self.polymorphisms = False
                self.stop_model = 'site'
                self.stop_penalty = 100.0
                self.null_cost = 1.0
                self.null_dominance = 0.5
                self.calculate_selection = False
                self.neutral_evolution = False
            
       
        self.arguments = arguments(self.test_file_path)
    
    
    def test_make_mutation_matrix(self):
       
        #Check that mutation matrices with different values can be run
        diff_vals = self.input_reader.make_mutation_matrix(self.test_file_path + "/mut_mat_different.csv")
        self.assertEqual(diff_vals[0].tolist(), 
        [[0.0e+00, 3.5e-03, 3.0e-02, 2.5e-02],[4.0e-04, 0.0e+00, 3.0e-02, 2.5e-03], [4.0e-04, 3.5e-03, 0.0e+00, 2.5e-04], [4.0e-04, 3.5e-03, 3.0e-02, 0.0e+00]])
       
        self.assertEqual(diff_vals[1], 
        'matrix(c(0.     , 0.0035 , 0.03   , 0.025  , 0.0004 , 0.     , 0.03   , 0.0025 ,\n 0.0004 , 0.0035 , 0.     , 0.00025, 0.0004 , 0.0035 , 0.03   , 0.     ), ncol = 4, byrow = T)')
       
       
        #Check that mutation matrices with same values can be processed
        same_vals = self.input_reader.make_mutation_matrix(self.test_file_path + "/mut_mat_same.csv")
        self.assertEqual(same_vals[0].tolist(), 
        [[0.0e+00, 3.5e-07, 3.5e-07, 3.5e-07],[3.5e-07, 0.0e+00,3.5e-07, 3.5e-07], [3.5e-07, 3.5e-07, 0.0e+00, 3.5e-07], [3.5e-07, 3.5e-07, 3.5e-07, 0.0e+00]])
       
        self.assertEqual(same_vals[1], 
        'matrix(c(0.0e+00, 3.5e-07, 3.5e-07, 3.5e-07, 3.5e-07, 0.0e+00, 3.5e-07, 3.5e-07,\n 3.5e-07, 3.5e-07, 0.0e+00, 3.5e-07, 3.5e-07, 3.5e-07, 3.5e-07, 0.0e+00), ncol = 4, byrow = T)')
       
        #Check that system correctly closes when mutational matrix is not 4 by 4
        with self.assertRaises(SystemExit) as cm:
            with redirect_stderr(io.StringIO()) as serr:
                self.input_reader.make_mutation_matrix(self.test_file_path + "/mut_mat_3by4.csv")

        self.assertEqual(cm.exception.code, 1)
        self.assertEqual(serr.getvalue(), 'Mutational matrices must be 4 by 4. Representing mutations from nucleotide to nucleotide.\n')
        serr.close()
        
        
        with self.assertRaises(SystemExit) as cm1:
            with redirect_stderr(io.StringIO()) as serr1:
                self.input_reader.make_mutation_matrix(self.test_file_path + "/mut_mat_4by3.csv")
            
        self.assertEqual(cm1.exception.code, 1)
        self.assertEqual(serr1.getvalue(), 'Mutational matrices must be 4 by 4. Representing mutations from nucleotide to nucleotide.\n')
        serr1.close()
        
        # Check that the system closes correctly when mutations to self are not 0
        with self.assertRaises(SystemExit) as cm2:
            with redirect_stderr(io.StringIO()) as serr2:
                self.input_reader.make_mutation_matrix(self.test_file_path + "/mut_mat_nonzero.csv")
            
        self.assertEqual(cm2.exception.code, 1)
        self.assertEqual(serr2.getvalue(), 'All mutations from a nucleotide to itself must be 0.\n')
        serr2.close()


    def test_check_arguments(self):
                
                
        #Test to make sure return is true when arguments good without hpc
        return_val = self.input_reader.check_arguments(self.arguments)
        self.assertTrue(return_val)
        
        #Stop-model parameters must be in range
        self.arguments.stop_penalty = -1.0
        with redirect_stderr(io.StringIO()):
            self.assertFalse(self.input_reader.check_arguments(self.arguments))
        self.arguments.stop_penalty = 100.0
        self.arguments.null_cost = 1.5
        with redirect_stderr(io.StringIO()):
            self.assertFalse(self.input_reader.check_arguments(self.arguments))
        self.arguments.null_cost = 1.0

        #Tree conversion options need -s, and the tree length must be positive
        self.arguments.tree_length = 10.0
        with redirect_stderr(io.StringIO()) as serr:
            self.assertFalse(self.input_reader.check_arguments(self.arguments))
        self.assertIn("only apply with -s", serr.getvalue())
        self.arguments.substitutions = True
        self.assertTrue(self.input_reader.check_arguments(self.arguments))
        self.arguments.tree_length = 0.0
        with redirect_stderr(io.StringIO()):
            self.assertFalse(self.input_reader.check_arguments(self.arguments))
        self.arguments.tree_length = None
        self.arguments.substitutions = False
        self.arguments.branch_calibration = "takeover"
        with redirect_stderr(io.StringIO()):
            self.assertFalse(self.input_reader.check_arguments(self.arguments))
        self.arguments.branch_calibration = None

        #Test to make sure return is true when arguments good with fasta_file
        self.arguments.fasta_file = "my_fasta.fa"
        return_val = self.input_reader.check_arguments(self.arguments)
        self.assertTrue(return_val)
        self.arguments.fasta_file = None
        
        #Test to make sure return is true when arguments good with hpc
        self.arguments.high_performance_computing = True
        return_val = self.input_reader.check_arguments(self.arguments)
        self.assertTrue(return_val)

        # Test that arguments with hpc close if time and partition are not included
        self.arguments.partition = 'apophis'
        self.arguments.time = None
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), 'When using high performance computing, partition and time data must be provided. Closing program.\n')
        serr.close()
        

        self.arguments.partition = None
        self.arguments.time ='10:00:00'
        with redirect_stderr(io.StringIO()) as serr2:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr2.getvalue(), 'When using high performance computing, partition and time data must be provided. Closing program.\n')
        serr2.close()
        
        #Test that program does not run if gene count incorrect
        self.arguments.high_performance_computing = False
        self.arguments.gene_count = -0.05
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), "Number of genes must be greater than 0 and less than the length of the genome. Closing program.\n")
        serr.close()
        
        self.arguments.gene_count = 501
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), "Number of genes must be greater than 0 and less than the length of the genome. Closing program.\n")
        serr.close()
        
        
        #Test that program does not run if coding ratio incorrect
        self.arguments.gene_count = 1
        self.arguments.coding_ratio = -0.05
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), "Coding ratio must be greater than 0 and less than or equal to 1. Please re-enter as a ratio (0, 1]. Closing program.\n")
        serr.close()
        
        self.arguments.gene_count = 1.1
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), "Coding ratio must be greater than 0 and less than or equal to 1. Please re-enter as a ratio (0, 1]. Closing program.\n")
        serr.close()
        
        
        #Test the program if there is a fasta file
        self.arguments.fasta_file = "my_fasta.fa"
        self.arguments.gene_count = 1
        self.arguments.coding_ratio = 0.5
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), "When specifying an ancestral sequence with a fasta file, the sequence of only one fully coding gene should be provided. Closing program.\n")
        serr.close()

        
        self.arguments.gene_count = 2
        self.arguments.coding_ratio = 1.0
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertFalse(return_val)
            
        self.assertEqual(serr.getvalue(), "When specifying an ancestral sequence with a fasta file, the sequence of only one fully coding gene should be provided. Closing program.\n")
        serr.close()
        
        
        self.arguments.gene_count = 1
        self.arguments.coding_ratio = 1.0
        with redirect_stderr(io.StringIO()) as serr:
            return_val = self.input_reader.check_arguments(self.arguments)
        self.assertTrue(return_val)
            
        serr.close()


    def test_process_filenames(self):
        
        tree_name = "tests/testFiles/test_tree"
        
        #Test process with new directories, no backup, ensure folders created
        processed_output = self.input_reader.process_filenames(tree_name + ".txt", False, False, False, False, False)
        correct_output = [self.test_file_path + "/slimScripts/test_tree", self.test_file_path + "/test_tree", None, None, None, None, None,
                          self.test_file_path + "/nuc_FASTA", self.test_file_path + "/aa_FASTA"]
        self.assertTrue(processed_output == correct_output)
        self.assertTrue(os.path.exists(self.test_file_path + "/slimScripts/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/aa_FASTA/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/nuc_FASTA/"))
        
        #Test process with existing directories, no backup
        with mock.patch.object(builtins, 'input', lambda _: 'y'):
            with redirect_stderr(io.StringIO()) as serr:
                processed_output2 = self.input_reader.process_filenames(tree_name + ".txt", False, False, False, False, False)
 
            serr_correct = serr.getvalue() == "using the same nuc_FASTA folder\nusing the same aa_FASTA folder\n"
            serr.close()
            correct = processed_output2 == correct_output and serr_correct
            assert correct
        
        
        #Remove directories to test with a backup
        os.rmdir(self.test_file_path + "/slimScripts/")
        os.rmdir(self.test_file_path + "/aa_FASTA/")
        os.rmdir(self.test_file_path + "/nuc_FASTA/") 

        #Test process with new directories, include backup, ensure folders created
        processed_output3 = self.input_reader.process_filenames(tree_name + ".txt", True, False, False, False, False)
        correct_output2 = [self.test_file_path + "/slimScripts/test_tree", self.test_file_path + "/test_tree", self.test_file_path + "/backupFiles", None, None, None, None,
                           self.test_file_path + "/nuc_FASTA", self.test_file_path + "/aa_FASTA"]
        self.assertTrue(processed_output3 == correct_output2)
        self.assertTrue(os.path.exists(self.test_file_path + "/slimScripts/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/aa_FASTA/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/nuc_FASTA/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/backupFiles/"))
        
        
        # Remove directories to test with a backup
        os.rmdir(self.test_file_path + "/slimScripts/")
        os.rmdir(self.test_file_path + "/aa_FASTA/")
        os.rmdir(self.test_file_path + "/nuc_FASTA/") 
        # os.rmdir(self.test_file_path + "/backupFiles/") 
        
        # Test process with new directories, include hpc, ensure folders created
        processed_output5 = self.input_reader.process_filenames(tree_name + ".txt", False, True, False, False, False)
        correct_output6 = [self.test_file_path + "/slimScripts/test_tree", self.test_file_path + "/test_tree", None, self.test_file_path + "/slurmOutput", None, None, None,
                           self.test_file_path + "/nuc_FASTA", self.test_file_path + "/aa_FASTA"]
        self.assertTrue(processed_output5 == correct_output6)
        self.assertTrue(os.path.exists(self.test_file_path + "/slimScripts/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/aa_FASTA/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/nuc_FASTA/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/slurmOutput/"))
        
        
        # Test process with existing directories, no backup
        with mock.patch.object(builtins, 'input', lambda _: 'y'):
            with redirect_stderr(io.StringIO()) as serr:
                processed_output4 = self.input_reader.process_filenames(tree_name + ".txt", True, True, False, False, False)
 
            serr_correct = serr.getvalue() == "using the same nuc_FASTA folder\nusing the same aa_FASTA folder\nusing same backup folder\nusing same slurm folder\n"
            serr_val = serr.getvalue()
            serr.close()
            correct = processed_output4 == [self.test_file_path + "/slimScripts/test_tree",
                                self.test_file_path + "/test_tree", self.test_file_path + "/backupFiles", self.test_file_path + "/slurmOutput", None, None, None,
                                self.test_file_path + "/nuc_FASTA", self.test_file_path + "/aa_FASTA"] and serr_correct
            assert correct
            
            
        os.rmdir(self.test_file_path + "/slimScripts/")
        os.rmdir(self.test_file_path + "/aa_FASTA/")
        os.rmdir(self.test_file_path + "/nuc_FASTA/") 
        
        
        #Test making folders for selection denominators, substitution counting and polymorphic sites
        processed_output6 = self.input_reader.process_filenames(tree_name + ".txt", False, False, True, True, True)
        correct_output7 = [self.test_file_path + "/slimScripts/test_tree", self.test_file_path + "/test_tree", None, None,
                self.test_file_path + "/selectionCalculationOutput", self.test_file_path + "/substitutionCountingOutput",
                self.test_file_path + "/polymorphicSites",
                self.test_file_path + "/nuc_FASTA", self.test_file_path + "/aa_FASTA"]
        self.assertTrue(processed_output6 == correct_output7)
        self.assertTrue(os.path.exists(self.test_file_path + "/slimScripts/"))
        self.assertTrue(os.path.exists(self.test_file_path + "/selectionCalculationOutput"))
        self.assertTrue(os.path.exists(self.test_file_path + "/substitutionCountingOutput"))
        self.assertTrue(os.path.exists(self.test_file_path + "/polymorphicSites"))
        
        # Remove directories
        os.rmdir(self.test_file_path + "/slimScripts")
        os.rmdir(self.test_file_path + "/aa_FASTA/")
        os.rmdir(self.test_file_path + "/nuc_FASTA/")
        os.rmdir(self.test_file_path + "/backupFiles/")
        os.rmdir(self.test_file_path + "/slurmOutput/")
        os.rmdir(self.test_file_path + "/selectionCalculationOutput")
        os.rmdir(self.test_file_path + "/substitutionCountingOutput")
        os.rmdir(self.test_file_path + "/polymorphicSites")
        
    def test_make_param_dict(self):
        
        #Set up comparison dict
        dict_arguments = copy.deepcopy (vars(self.arguments))
        dict_arguments["burn_in"] = self.arguments.burn_in_multiplier * self.arguments.population_size
        del dict_arguments["burn_in_multiplier"]
        dict_arguments["jukes_cantor"] = self.arguments.mutation_matrix == None
    
        
        # Check with default settings
        self.assertTrue(self.input_reader.make_param_dict(self.arguments) == dict_arguments)
            
        
        #Check with different burn in multiplier
        self.arguments.burn_in_multiplier = 50
        dict_arguments["burn_in"] = 50 * self.arguments.population_size
        self.assertTrue(self.input_reader.make_param_dict(self.arguments) == dict_arguments)
            
       
        #Check with different population size
        self.arguments.population_size = 1000
        dict_arguments["burn_in"] = self.arguments.burn_in_multiplier *1000
        dict_arguments["population_size"] = 1000
        self.assertTrue(self.input_reader.make_param_dict(self.arguments) == dict_arguments)
         
        
        #Check with a mutation_matrix
        self.arguments.mutation_matrix = ([[0.0e+00, 3.5e-07, 3.0e-06, 2.5e-05],
                    [4.0e-08, 0.0e+00, 3.0e-06, 2.5e-05], 
                    [4.0e-08, 3.5e-07, 0.0e+00, 2.5e-05], 
                    [4.0e-08, 3.5e-07, 3.0e-06, 0.0e+00]])
       
        dict_arguments["jukes_cantor"] = False
        dict_arguments["mutation_matrix"] = self.arguments.mutation_matrix
        self.assertTrue(self.input_reader.make_param_dict(self.arguments) == dict_arguments)

        #Tree conversion options: dropped without -s; with -s the calibration defaults to descent (T/mu)
        self.arguments.tree_length = None
        self.arguments.branch_calibration = None
        self.assertNotIn("branch_calibration", self.input_reader.make_param_dict(self.arguments))
        self.assertNotIn("tree_length", self.input_reader.make_param_dict(self.arguments))
        self.arguments.substitutions = True
        param_dict = self.input_reader.make_param_dict(self.arguments)
        self.assertEqual(param_dict["branch_calibration"], "descent")
        self.assertIsNone(param_dict["tree_length"])
        self.arguments.branch_calibration = "takeover"
        self.assertEqual(self.input_reader.make_param_dict(self.arguments)["branch_calibration"], "takeover")
        
        
        
    def test_save_input(self):
        #Make parameter dict and file outputs - already tested
        param_dict = self.input_reader.make_param_dict(self.arguments)
        param_dict["filenames"] = self.input_reader.process_filenames("tests/testFiles/test_tree.txt", False, False, False, False, False)
        param_dict["input_tree"] = "test_tree.txt"
        param_dict["codon_stationary_distributions"] = "table_stationary_dists_full.csv"
        param_dict["fitness_profile_nums"] =  [50, 6, 12, 35, 1, 5, 30, 42, 6, 50]
        param_dict["scaling_value"] = None


        #Test default
        self.input_reader.save_input(param_dict)
        self.assertTrue(filecmp.cmp(self.test_file_path + "/test_tree_parameters.yaml",self.test_file_path + "/correct_parameters.yaml"))
            
        # Test with different mutation rate
        old_mu = param_dict["mutation_rate"]
        param_dict["mutation_rate"] = 1.0e-4
        self.input_reader.save_input(param_dict)
        self.assertTrue(filecmp.cmp(self.test_file_path + "/test_tree_parameters.yaml",self.test_file_path + "/correct_parameters_change_mu.yaml"))
        param_dict["mutation_rate"] = old_mu
        
        
        # Test with different population size
        old_pop = param_dict["population_size"]
        param_dict["population_size"] = 50
        self.input_reader.save_input(param_dict)
        self.assertTrue(filecmp.cmp(self.test_file_path + "/test_tree_parameters.yaml",self.test_file_path + "/correct_parameters_change_pop.yaml"))
        param_dict["population_size"] = old_pop
        
        # Test with mutation matrix - same value
        param_dict["mutation_matrix"] =  [numpy.array([[0.0e+00, 3.5e-06, 3.5e-06, 3.5e-06],
                    [3.5e-06, 0.0e+00, 3.5e-06, 3.5e-06], 
                    [3.5e-06, 3.5e-06, 0.0e+00, 3.5e-06], 
                    [3.5e-06, 3.5e-06, 3.5e-06, 0.0e+00]]), 
                    'matrix(c(0.0, 3.5e-06, 3.5e-06, 3.5e-06, 3.5e-06, 0.0, 3.5e-06, 3.5e-06, 3.5e-06, 3.5e-06, 0.0, 3.5e-06, 3.5e-06, 3.5e-06, 3.5e-06, 0.0), ncol = 4, byrow = T)']
        param_dict["jukes_cantor"] = False
        self.input_reader.save_input(param_dict)
        self.assertTrue(filecmp.cmp(self.test_file_path + "/test_tree_parameters.yaml",self.test_file_path + "/correct_parameters_same_mu_matrix.yaml"))
        
        
        # Test with mutation matrix - different values
        param_dict["mutation_matrix"] =  [numpy.array([[0.0e+00, 2.5e-06, 3.5e-06, 3.5e-04],
                    [6.5e-06, 0.0e+00, 3.5e-03, 1.5e-06], 
                    [0.5e-06, 9.0e-06, 0.0e+00, 3.5e-02], 
                    [3.5e-07, 5.5e-02, 3.0e-06, 0.0e+00]]), 
                    'matrix(c(0.0, 2.5e-06, 3.5e-06, 3.5e-04, 6.5e-06, 0.0, 3.5e-03, 1.5e-06, 0.5e-06, 9.0e-06, 0.0, 3.5e-02, 3.5e-07, 3.5e-06, 3.0e-06, 0.0), ncol = 4, byrow = T)']
        param_dict["jukes_cantor"] = False
        self.input_reader.save_input(param_dict)
        self.assertTrue(filecmp.cmp(self.test_file_path + "/test_tree_parameters.yaml",self.test_file_path + "/correct_parameters_diff_mu_matrix.yaml"))
        
        
        
        # Remove directories
        os.rmdir(self.test_file_path + "/slimScripts")
        os.rmdir(self.test_file_path + "/aa_FASTA/")
        os.rmdir(self.test_file_path + "/nuc_FASTA/")
        os.remove(self.test_file_path + "/test_tree_parameters.yaml")
