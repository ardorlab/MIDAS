## Import Block ##
import os
import logging
from pathlib import Path
from shutil import rmtree
from copy import deepcopy
from multiprocessing import Pool
from itertools import repeat
import csv
import ast
import pickle
import time

from midas.utils import optimizer_tools as optools
from midas.utils import LWR_fuelcyclecost
from midas.utils import LWR_averageenrichment
from midas.utils import termination_criteria as TC
from midas.algorithms import genetic_algorithm as GA
from midas.algorithms import bayesian_optimization as BO
from midas.algorithms import simulated_annealing as SA
from midas.algorithms import parallel_simulated_annealing as PSA
from midas.codes import parcs342, parcs343
from midas.codes import ipwr_lut
from midas.codes import trace50p5
from midas.codes import polaris624
from midas.codes import surrogatemodel
import midas_data
# from midas.codes import surrogatemodel
from midas.codes import surrogatemodel_BK
from surmodel import multicycle
from tests.regression.listsum import listsum
## for surrogate retrain 
from surmodel.trainmodelRPF import trainmodelrpf
from surmodel.trainmodelcore import traincoremodel_update
import gc
import midas_data
import joblib
## Classes ##
class Optimizer():
    """
    #!TODO: write docstring.
    
    Written by Nicholas Rollins. 09/23/2024
    """
    def __init__(self, inp_lines):
        self.input = inp_lines
        self.termination_criteria = TC.Termination_Criteria()

    def build_optimizer(self):
        """
        Assembles all the pieces of the optimization and create the
        algorithm object.
        
        Written by Brian Andersen. 01/07/2019
        SA added by Johnny Klemes. 03/22/2020
        RL added by G. K. Delipe.  03/24/2023
        Updated by Nicholas Rollins. 09/11/2024
        BO added by Cole Howard. 10/21/2024
        """
        methodology = self.input.methodology
        num_gene_combos = self.calculate_number_gene_combinations(self.input.genome)
        
        self.population = optools.Population(self.input.population_size, num_gene_combos)
        self.generation = optools.Generation(self.input.num_generations, num_gene_combos)
        self.fitness    = optools.Fitness()
        if self.input.code_interface == "parcs342":
            self.eval_func = parcs342.evaluate #assign, don't execute.
        elif self.input.code_interface == "parcs343":
            self.eval_func = parcs343.evaluate
        elif self.input.code_interface in ["ipwr_database", "ipwr_database_legacy"]:
            self.eval_func = ipwr_lut.evaluate
        elif self.input.code_interface == "trace50p5":
            self.eval_func = trace50p5.evaluate
        elif self.input.code_interface == "polaris624":
            self.eval_func = polaris624.evaluate
        elif self.input.code_interface == "listsum":
            self.eval_func = listsum.evaluate
        ## test surrogate 
        elif self.input.code_interface == "surrogate":
            if self.input.calculation_type == 'multi_cycle':
                self.eval_func = multicycle.evaluate
            else:
                self.eval_func = surrogatemodel_BK.evaluate
        # getattr(globals()[self.input.code_interface],'evaluate') this command can be used to avoid a list of if else statements. The requirement is that the option matches the intended class.
        
        else:
            raise ValueError(f"Could not identify eval_func for code type '{self.input.code_interface}'. This is highly irregular.")
        
        if methodology == 'genetic_algorithm':
            self.algorithm = GA.Genetic_Algorithm(self.input)
        elif methodology == 'bayesian_optimization':
            self.algorithm = BO.Bayesian_Optimization(self.input)
        elif methodology == 'simulated_annealing' and self.input.num_procs == 1:
            self.algorithm = SA.Simulated_Annealing(self.input)
        elif methodology == 'simulated_annealing' and self.input.num_procs > 1:
            self.algorithm = PSA.Parallel_Simulated_Annealing(self.input, self.eval_func)
        #!TODO: Add the other algorithms back in.
        return
    
    def calculate_number_gene_combinations(self, genome):
        """
        Calculates number of possible gene combinations for inputs.

        parameters:
            genome_map: From the input file data dictionary under the keys: 
            [decision_variables][parameters]. 
        
        Written by Brian Andersen. 1/7/2019
        Updated by Nicholas Rollins. 09/24/2024
        """
        number_changes = 0
        for gene in genome:
            number_changes += len(genome[gene]['map'])  
        return number_changes
    
    def generate_solution(self,name,chromosome=None):
        """
        Function for creating new solutions/indiviuals/particles in the optimization space.
        
        Written by Nicholas Rollins. 09/27/2024
        """
        #generate blank solution object
        soln = optools.Solution(self.input, f"{name}")
        #copy objectives and constraints from input
        soln.parameters = deepcopy(self.input.objectives)
        for key in soln.parameters.keys():
            soln.parameters[key]['value'] = None #placeholder to be filled by objective function.
        
        core_parameters = [self.input.nrow, self.input.ncol, self.input.num_assemblies,
                            self.input.symmetry, self.input.calculation_type]        
        if chromosome:
            soln.chromosome = chromosome
        else: #generate random chromosome
            soln.chromosome = soln.generate_initial(self.input.calculation_type, core_parameters,\
                                                    self.input.genome, self.input.batches) #'batches' is None when not applicable.

        return soln
    
    def get_initial_population(self, i):
        """
        Function for retrieving individuals from the inital population provided in a csv file.
        If no initial population is provided then the chromosomes will default to None and the intial population will be randomly generated.

        Written by Jake Mikouchi 10/13/2025
        """
        chromosome = None # returns none if no initial population is provided
        # check if initial population file is provided
        if self.input.initial_population: 
            # read csv
            with open(self.input.initial_population, 'r', newline='') as csvfile:
                init_pop_holder = csv.reader(csvfile)
                init_pop_holder = [indiv for indiv in init_pop_holder]
            # ensures no reading errors
            if i < len(init_pop_holder):
                chromosome = init_pop_holder[i]
            
            # check validity of provided solutions
            if chromosome:
                #TODO add check for other variable types besides assemblies
                if self.input.fa_options and not self.input.batches: # fresh fuel chromosome
                    assembly_types = list(self.input.fa_options['fuel'].keys())
                    for gene in chromosome: 
                        if gene not in assembly_types: 
                            raise ValueError(f"Gene '{gene}' in initial solution {i+1} is not defined in YAML file. Check provided solutions. ")
                elif self.input.fa_options and self.input.batches: # equilibrium core chromosome
                    assembly_types = list(self.input.fa_options['fuel'].keys())
                    batch_types = list(self.input.batches.keys())
                    # convert strings to tuples
                    for j in range(len(chromosome)):
                        try:
                            chromosome[j] =  ast.literal_eval(chromosome[j])
                        except:
                            raise ValueError(f'Error in provided chromosome at index {j}, {chromosome[j]}. Check if chromosome structure is correct. ')
                    for gene in chromosome: 
                        if gene[0] not in batch_types: 
                            raise ValueError(f"Batch name '{gene[0]}' in initial solution {i+1} is not defined in YAML file. Check provided solutions. ")
                        if isinstance(gene[1],str) and gene[1] not in assembly_types:
                            raise ValueError(f"Ammebly type '{gene[1]}' in initial solution {i+1} is not defined in YAML file. Check provided solutions. ")
        return chromosome

    def main(self, restart=False):
        """
        Primary execution logic for the Optimizer class. The intention is for all 
        optimization jobs, regardless of algorithm, calculation type, or code model, 
        to use this function.
        
        Written by Nicholas Rollins. 09/27/2024
        """
    ## Initialize logging for the present file
        logger = logging.getLogger("MIDAS_logger")
        if not restart:
    ## Create results directory and/or clear old
            cwd = Path(os.getcwd())
            results_dir = cwd.joinpath(self.input.results_dir_name)
            if os.path.exists(results_dir):
                logger.debug("Overwriting existing results directory...")
                rmtree(results_dir)
                os.makedirs(results_dir)
            else:
                os.makedirs(results_dir)
            ## cleaning retrain data if any
            if os.path.exists(midas_data.__path_to_store_retrain_data__):
                rmtree(midas_data.__path_to_store_retrain_data__)
        
    ## Delete old results file, if necessary, to avoid confusion
            # this step is useful since the new results file won't be written until after Generation 0 is completed.
            if os.path.exists(midas_data.__odir__ + "/optimizer_results.csv"):
                logger.debug("Removing existing 'optimizer_results.csv' results file...")
                os.remove(midas_data.__odir__ + "/optimizer_results.csv")
            
    ## Initialize beginning population
            self.population.current = []
            namedir = []
            if self.input.methodology == 'simulated_annealing' and self.input.num_procs > 1:
                # for parallel simulated annealing the initial population is the size of the buffer
                logger.info("Generating initial population of %s individuals...", self.input.buffer_size)
                for i in range(self.input.buffer_size):
                    chromosome = self.get_initial_population(i) 
                    self.population.current.append(self.generate_solution(f'Gen_0_Indv_{i}', chromosome))
            else:
                logger.info("Generating initial population of %s individuals...", self.input.population_size)
                for i in range(self.population.size):
                    chromosome = self.get_initial_population(i) 
                    self.population.current.append(self.generate_solution(f'Gen_0_Indv_{i}', chromosome))
                    namedir.append(f'Gen_0_Indv_{i}')
            if self.input.code_interface == "surrogate":
                import multiprocessing as mp
                mp.set_start_method('spawn', force=True) ### NOTE: do not use this for debug mode!!!!!
                from surmodel.paralel_MLmodel import init_worker, init_worker_updated
                chunksize = max(1, self.population.size // (self.input.num_procs * 4))
                xsdict = joblib.load(midas_data.__path_xs_pickle__)#,mmap_mode='r')
                ### set pool once 
                pool = Pool(processes=self.input.num_procs, initializer=init_worker)
            else:
                pool = Pool(processes=self.input.num_procs) #initialize parallel execution

            if self.input.methodology == 'simulated_annealing'and self.input.num_procs == 1:
                logger.info(f"Initial Temperature: {self.input.initial_temperature}")
            
    ## Evaluate fitness
            logger.info("Calculating fitness for generation %s...", self.generation.current)
            ## Execute and parse objective/constraint values
            if self.input.code_interface == "surrogate":
                ### initial with PARCRs running first 
                if self.generation.current in self.input.parcs_steps:
                    self.eval_func = parcs343.evaluate
                    print('Run parcs initially ', self.generation.current )
                    # if 'pool' in locals():
                    #        pool.close()
                    #        pool.join()
                    #        del pool
                    #        gc.collect()
                    #        pool = Pool(processes=self.input.num_procs)
                    self.population.current= pool.starmap(self.eval_func, zip(self.population.current, repeat(self.input)))
                    temppop = self.population.current
                    surrogatemodel_BK.extract_data(namedir,self.input, xsdict) ## extract data after PARCs done
                    # # temparcs = self.population.current
                    if self.generation.current in self.input.retrain_steps:
                        trainmodelrpf(self.input.if_calibrate)
                        traincoremodel_update(self.input.if_calibrate)
                        if self.input.keep_retraindata==False: ## delete retrain data after retrainning
                            rmtree(midas_data.__path_to_store_retrain_data__)
                        ## update pool 
                        if 'pool' in locals():
                           pool.close()
                           pool.join()
                           del pool
                           gc.collect()
                           pool = Pool(processes=self.input.num_procs, initializer=init_worker_updated)
                        # ## for printing out fitness value at this step 
                        self.eval_func = surrogatemodel_BK.evaluate
                        surrogate_sol = pool.starmap(self.eval_func, zip(temppop, repeat(self.input), repeat(xsdict)), chunksize=chunksize)
                        for soln in surrogate_sol:
                            soln.fitness_value = self.fitness.calculate(soln.parameters)
                        for i in range(len(temppop)):
                            soln = surrogate_sol[i]
                            soln_result_list = [str(self.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
                            for param in soln.parameters.keys():
                                if param == 'av_fuelenrichment': #reformat this parameter prior to printing
                                    soln_result_list.append('{0:.3f}'.format(100*soln.parameters[param]['value'])) #convert w.t. to wo%
                                else:
                                    soln_result_list.append('{0:.3f}'.format(soln.parameters[param]['value']))
                            for gene in soln.chromosome:
                                soln_result_list.append(str(gene))
                            ## write to output file
                            with open("optimizer_results_at_retrain.csv", 'a') as csvfile:
                                csvwriter = csv.writer(csvfile, delimiter=',')
                                csvwriter.writerow(soln_result_list)
                    self.eval_func = surrogatemodel_BK.evaluate ## reset
                else:
                    self.population.current = pool.starmap(self.eval_func, zip(self.population.current, repeat(self.input), repeat(xsdict)), chunksize=chunksize)
        
                    # for i in range(self.population.size):
                    #     self.population.current[i] = self.eval_func(self.population.current[i], self.input) ## serial test
            else:
                self.population.current = pool.starmap(self.eval_func, zip(self.population.current, repeat(self.input)))
        
            
            if 'cost_fuelcycle' in self.input.objectives.keys():
                for soln in self.population.current:
                    soln.parameters = LWR_fuelcyclecost.get_fuelcycle_cost(soln, self.input)
            if 'av_fuelenrichment' in self.input.objectives.keys():
                for soln in self.population.current:
                    soln.parameters = LWR_averageenrichment.get_avfuelenrichment(soln, self.input)
            ## Calculate fitness from objective/constriant values
            for soln in self.population.current:
                soln.fitness_value = self.fitness.calculate(soln.parameters)
            logger.info("Done!")
        
    ## Archive initial results
            for soln in self.population.current:
                self.population.archive['solutions'].append(soln.chromosome)
                self.population.archive['fitnesses'].append(soln.fitness_value)
                self.population.archive['parameters'].append(soln.parameters)
            
            ## Only initialize the results file the first time.
            archive_header = ["Generation","Individual","Fitness Value"]
            for param in self.input.objectives.keys():
                archive_header.append(str(param))
            archive_header.append("Chromosome")
            ## write output file
            with open(midas_data.__odir__ + "/optimizer_results.csv", 'w') as csvfile:
                csvwriter = csv.writer(csvfile, delimiter=',', quoting=csv.QUOTE_NONE)
                csvwriter.writerow(archive_header)
            
            best_soln_index = [s.fitness_value for s in self.population.current].index(max([s.fitness_value for s in self.population.current]))
            for i in range(len(self.population.current)):
                soln = self.population.current[i]
                soln_result_list = [str(self.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
                for param in soln.parameters.keys():
                    if param == 'av_fuelenrichment': #reformat this parameter prior to printing
                        soln_result_list.append('{0:.3f}'.format(100*soln.parameters[param]['value'])) #convert w.t. to wo%
                    else:
                        soln_result_list.append('{0:.3f}'.format(soln.parameters[param]['value']))
                for gene in soln.chromosome:
                    soln_result_list.append(str(gene))
                ## write to output file
                with open(midas_data.__odir__ + "/optimizer_results.csv", 'a') as csvfile:
                    csvwriter = csv.writer(csvfile, delimiter=',')
                    csvwriter.writerow(soln_result_list)
                if i == best_soln_index:
                    best_soln_string = ",".join(soln_result_list)
            
            logger.info("Generation %s Best Individual:", self.generation.current)
            logger.info(', '.join(archive_header)+'\n'+best_soln_string+'\n')
            
    ## Create restart file
            logger.debug("Writing restart file %s...",self.input.job_name+".rst")
            with open(self.input.job_name+".rst", "wb") as f: # Open in binary write mode
                pickle.dump(self, f)
        
    ## Clear solution files to save disk space
            if self.input.clear_results == "all":
                logger.info("Clearing solution files for Generation 0...")
                os.system(f'rm -rf ./{self.input.results_dir_name}/Gen_0_Indv_*')
                logger.info("Done!\n")
            elif self.input.clear_results == "all_but_best":
                logger.info("Clearing all but best solution files for Generation 0...")
                os.system(f'mv ./{self.input.results_dir_name}/Gen_0_Indv_{best_soln_index} ./{self.input.results_dir_name}/safeGen_0_Indv_{best_soln_index}')
                os.system(f'rm -rf ./{self.input.results_dir_name}/Gen_0_Indv_*')
                os.system(f'mv ./{self.input.results_dir_name}/safeGen_0_Indv_{best_soln_index} ./{self.input.results_dir_name}/Gen_0_Indv_{best_soln_index}')
                logger.info("Done!\n")
            
    
## restart previous optimization routine ##
        else:
        ## Initialize optimization variables
            pool = Pool(processes=self.input.num_procs) #initialize parallel execution
            archive_header = ["Generation","Individual","Fitness Value"]
            for param in self.input.objectives.keys():
                archive_header.append(str(param))
            archive_header.append("Chromosome")
        ## Check that results files exist
            cwd = Path(os.getcwd())
            results_dir = cwd.joinpath(self.input.results_dir_name)
            if not os.path.exists(results_dir):
                logger.debug("Results directory is missing. Creating results directory...")
                os.mkdir(results_dir)
            if not os.path.exists(cwd.joinpath(midas_data.__odir__ + "/optimizer_results.csv")):
                logger.debug("'optimizer_results.csv' results file is missing and will be recreated.")
                ## write output file
                with open(midas_data.__odir__ + "/optimizer_results.csv", 'w') as csvfile:
                    csvwriter = csv.writer(csvfile, delimiter=',', quoting=csv.QUOTE_NONE)
                    csvwriter.writerow(archive_header)
        
## Iterate Over Generations  ##

        for iter_gens in range(1,self.generation.total):
            self.generation.current += 1
        ## Create new generation
            logger.info("Creating population of %s individuals for generation %s...", self.input.population_size, self.generation.current)
            new_chromosome_list = self.algorithm.reproduction(self.population.current, self.generation)

            if self.input.methodology == 'simulated_annealing' and self.input.num_procs > 1: # if parallel simulated annealing skip evaluation
                self.population.current = []
                for i in range(len(new_chromosome_list)):
                    if os.path.exists(f"{self.input.results_dir_name}/{new_chromosome_list[i].name}"): 
                        os.rename(f"{self.input.results_dir_name}/{new_chromosome_list[i].name}", f'{self.input.results_dir_name}/Gen_{self.generation.current}_Indv_{i}')
                    new_chromosome_list[i].name = f'Gen_{self.generation.current}_Indv_{i}'
                    self.population.current.append(new_chromosome_list[i])
                logger.info("Calculating fitness for generation %s...", self.generation.current)
                logger.info("Done!")

            else: #every other algorithm
                self.population.current = []
                namedir = []
                for i in range(len(new_chromosome_list)):
                    self.population.current.append(self.generate_solution(f'Gen_{self.generation.current}_Indv_{i}', new_chromosome_list[i]))
                    namedir.append(f'Gen_{self.generation.current}_Indv_{i}')
            
            ## Evaluate fitness
                ## If chromosome exists in previous generations, skip call to external code.
                ### testtttttttttt
                # inactive_solutions = []
                # for soln in self.population.current:
                #     try:
                #         soln_index = self.population.archive['solutions'].index(soln.chromosome)
                #         soln.fitness_value = self.population.archive['fitnesses'][soln_index]
                #         soln.parameters = self.population.archive['parameters'][soln_index]
                #         inactive_solutions.append(soln)
                #         ## skip the removal for test??
                #         self.population.current.remove(soln)
                #         ## take out some in active solution 
                #         namedir.remove(soln.name)
                #         logger.debug(f"Fitness value for solution '{soln.name}' will be taken from archive entry: {soln_index}.")
                #     except ValueError:
                #         continue #chromosome is unique, do nothing.
                
                logger.info("Calculating fitness for generation %s...", self.generation.current)
                ## Execute and parse objective/constraint values
                if self.input.code_interface == "surrogate":
                    if self.generation.current in self.input.parcs_steps:
                        self.eval_func = parcs343.evaluate
                        print('Run parcs initially ', self.generation.current )
                        # if 'pool' in locals():
                        #    pool.close()
                        #    pool.join()
                        #    del pool
                        #    gc.collect()
                        #    pool = Pool(processes=self.input.num_procs)
                        ## new pool 
                        self.population.current= pool.starmap(self.eval_func, zip(self.population.current, repeat(self.input)))
                        temppop = self.population.current 
                        # ## extract data after PARCS done 
                        surrogatemodel_BK.extract_data(namedir, self.input, xsdict)
                        if self.generation.current in self.input.retrain_steps:
                            trainmodelrpf(self.input.if_calibrate)
                            traincoremodel_update(self.input.if_calibrate)
                            if self.input.keep_retraindata==False: ## delete retrain data after retrainning
                                rmtree(midas_data.__path_to_store_retrain_data__)
                            # update pool
                            if 'pool' in locals():
                                pool.close()
                                pool.join()
                                del pool
                                gc.collect()
                                pool = Pool(processes=self.input.num_procs, initializer=init_worker_updated)
                            ## for printing out fitness value at this step 
                            self.eval_func = surrogatemodel_BK.evaluate
                            surrogate_sol = pool.starmap(self.eval_func, zip(temppop, repeat(self.input), repeat(xsdict)),)# chunksize=chunksize)
                            for soln in surrogate_sol:
                                soln.fitness_value = self.fitness.calculate(soln.parameters)
                            for i in range(len(temppop)):
                                soln = surrogate_sol[i]
                                soln_result_list = [str(self.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
                                for param in soln.parameters.keys():
                                    if param == 'av_fuelenrichment': #reformat this parameter prior to printing
                                        soln_result_list.append('{0:.3f}'.format(100*soln.parameters[param]['value'])) #convert w.t. to wo%
                                    else:
                                        soln_result_list.append('{0:.3f}'.format(soln.parameters[param]['value']))
                                for gene in soln.chromosome:
                                    soln_result_list.append(str(gene))
                                ## write to output file
                                with open("optimizer_results_at_retrain.csv", 'a') as csvfile:
                                    csvwriter = csv.writer(csvfile, delimiter=',')
                                    csvwriter.writerow(soln_result_list)

                        self.eval_func = surrogatemodel_BK.evaluate ## reset
                    else:
                        self.population.current = pool.starmap(self.eval_func, zip(self.population.current, repeat(self.input), repeat(xsdict)), chunksize=chunksize)
                else:
                    self.population.current = pool.starmap(self.eval_func, zip(self.population.current, repeat(self.input)))
        
                if 'cost_fuelcycle' in self.input.objectives.keys():
                    for soln in self.population.current:
                        soln.parameters = LWR_fuelcyclecost.get_fuelcycle_cost(soln, self.input)
                if 'av_fuelenrichment' in self.input.objectives.keys():
                    for soln in self.population.current:
                        soln.parameters = LWR_averageenrichment.get_avfuelenrichment(soln, self.input)
                
                ## Calculate fitness from objective/constriant values
                for soln in self.population.current:
                    soln.fitness_value = self.fitness.calculate(soln.parameters)
                logger.info("Done!")
                
                ## Recombine active and inactive solutions.
                # for soln in inactive_solutions:
                #     self.population.current.append(soln)
        
        ## Archive results
            for soln in self.population.current:
                self.population.archive['solutions'].append(soln.chromosome)
                self.population.archive['fitnesses'].append(soln.fitness_value)
                self.population.archive['parameters'].append(soln.parameters)
            
            best_soln_index = [s.fitness_value for s in self.population.current].index(max([s.fitness_value for s in self.population.current]))
            for i in range(len(self.population.current)):
                soln = self.population.current[i]
                soln_result_list = [str(self.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
                for param in soln.parameters.keys():
                    if param == 'av_fuelenrichment': #reformat this parameter prior to printing
                        soln_result_list.append('{0:.3f}'.format(100*soln.parameters[param]['value'])) #convert w.t. to wo%
                    else:
                        soln_result_list.append('{0:.3f}'.format(soln.parameters[param]['value']))
                for gene in soln.chromosome:
                    soln_result_list.append(str(gene))
                ## write to output file
                with open(midas_data.__odir__ + "/optimizer_results.csv", 'a') as csvfile:
                    csvwriter = csv.writer(csvfile, delimiter=',')
                    csvwriter.writerow(soln_result_list)
                if i == best_soln_index:
                    best_soln_string = ",".join(soln_result_list)
            
            logger.info("Generation %s Best Individual:", self.generation.current)
            logger.info(', '.join(archive_header)+'\n'+best_soln_string+'\n')
            
        ## Create restart file
            logger.debug("Rewriting restart file %s...",self.input.job_name+".rst")
            with open(self.input.job_name+".rst", "wb") as f: # Open in binary write mode
                pickle.dump(self, f)
            
        ## Clear solution files to save disk space
            if self.input.clear_results == "all":
                logger.info(f"Clearing solution files for Generation {self.generation.current}...")
                os.system(f'rm -rf ./{self.input.results_dir_name}/Gen_{self.generation.current}_Indv_*')
                logger.info("Done!\n")
            elif self.input.clear_results == "all_but_best":
                logger.info(f"Clearing all but best solution files for Generation {self.generation.current}...")
                os.system(f'mv ./{self.input.results_dir_name}/Gen_{self.generation.current}_Indv_{best_soln_index} ./{self.input.results_dir_name}/safeGen_{self.generation.current}_Indv_{best_soln_index}')
                os.system(f'rm -rf ./{self.input.results_dir_name}/Gen_{self.generation.current}_Indv_*')
                os.system(f'mv ./{self.input.results_dir_name}/safeGen_{self.generation.current}_Indv_{best_soln_index} ./{self.input.results_dir_name}/Gen_{self.generation.current}_Indv_{best_soln_index}')
                logger.info("Done!\n")
            terminate = self.termination_criteria.TC_methods(self.population.current, self.input.termination_criteria)
            if terminate == True: 
                logger.info("--Run terminated due to termination criterion being met--\n")
                break

        ## Optimization concluded
        ## cleanning
        if 'pool' in locals():
            pool.close()
            pool.join()
            gc.collect()
        # Report best solution information in output file
        optimization_information = optools.Solution_Reporting()
        best_solution_info = optimization_information.best_solution_information(midas_data.__odir__ + "/optimizer_results.csv")
        logger.info("Best solution found in optimization: \n")
        for key in best_solution_info:
            logger.info(f'{key}: {best_solution_info[key]}')
        
        with open(midas_data.__odir__ + "/best_solution_chromosome.csv", 'w') as csvfile:
            csvwriter = csv.writer(csvfile, delimiter=',', quoting=csv.QUOTE_NONE)
            if self.input.calculation_type == 'multi_cycle':
                best_solution_as_text = []
                for item in best_solution_info['Chromosome']:
                    item = str(item).replace(',',';')
                    best_solution_as_text.append(item)
                csvwriter.writerow(best_solution_as_text) # the dictionaries for the weights in a multicycle run have commas in them, which break the delimeters. So, we replace with a different character
            else:
                csvwriter.writerow(best_solution_info['Chromosome'])
        
        statistics = optimization_information.optimization_statistics()
        last_gen_key = max(statistics.keys(), key=lambda x: int(x.split('_')[1]))  # Extracts last generation key
        last_gen_data = statistics[last_gen_key]  # Retrieves the statistics for that generation
        #Print statistics of last generation to output file
        logger.info("\nStatistics for last generation: \n")
        for key in last_gen_data:
            logger.info(f'{key}: {last_gen_data[key]}')
        ## cleaning and close pool 
        #gc.collect() 
        #Create output statistics file
        with open(midas_data.__odir__ + "/optimization_statistics.csv", 'w') as file:
            file.write('Generation, Average Fitness, Maximum Fitness, Standard Deviation of Fitness\n')
            for gen in statistics:
                avg_fit = statistics[gen]['Average_Fitness']
                max_fit = statistics[gen]['Average_Fitness']
                std_fit = statistics[gen]['Std_Fitness']
                file.write(f"{int(gen.split('_')[1])},{avg_fit},{max_fit},{std_fit}\n")
        #Plot statistics info if user turned on plot
        if self.input.statistics_plots:
            optimization_information.plot_optimization_statistics()
        #Plot convergence if user turned on convergence
        if self.input.convergence_plots:
            optimization_information.plot_optimization_convergence()
    
        return
    
