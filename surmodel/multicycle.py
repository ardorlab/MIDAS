from copy import deepcopy
from zipfile import Path

from midas.codes import surrogatemodel_BK
from midas.utils import optimizer_tools as optools
from midas.utils import problem_preparation
from midas.utils import LWR_fuelcyclecost
import midas_data
import csv
import pickle
from shutil import rmtree
from midas.codes import parcs343
from midas.utils import LWR_fuelcyclecost
from midas.utils import LWR_averageenrichment
from surmodel.trainmodelRPF import trainmodelrpf
from surmodel.trainmodelcore import traincoremodel_update
import joblib
from itertools import repeat
from pathlib import Path


import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colorizer as mcolorizer
import matplotlib.colors as mcolors

import os
import logging
import time as TT

## Initialize logging for the present file
logger = logging.getLogger("MIDAS_logger")

def evaluate(solution, mc_input, xsdict):
    """
    interface for evaluating a multicycle solution by running each cycle through the optimizer and collecting the results.

    C.King 2026-11
    """

    cwd = Path(os.getcwd())
    indv_dir = cwd / mc_input.results_dir_name / solution.name
    if not indv_dir.exists():
        logger.debug(f"Creating new results directory: {indv_dir}")
        os.mkdir(indv_dir)
    logger.debug(f"Changing to new working directory: {indv_dir}")
    os.chdir(indv_dir)


    # print("MULTICYCLE INPUT:")
    # print("Multicycle Chromosome:",solution.chromosome)
    # print("Multicycle Output directory:",mc_input.results_dir_name)
    # print("Num cycles:", mc_input.num_cycles)
    # print("Optimizer:",mc_input.methodology)
    # print("Pop Size:",mc_input.population_size)
    # print("Num Gens:",mc_input.num_generations)
    # print("Objectives:",mc_input.objectives)
    # print("Perturbs:",mc_input.perturbation_type)   
    # print("Multicycle Assembly Options:",mc_input.fa_options)
    # print("Multicycle Assembly Params/Genome:",mc_input.genome)

    # print("Suboptimization Parameters:",mc_input.suboptimization)

    total_cycles_fitness = 0

    cycle_history = solution.generate_cycle_history(mc_input.genome,[mc_input.nrow, mc_input.ncol, mc_input.num_assemblies, mc_input.symmetry, mc_input.calculation_type]) # generate a cycle history for this solution

    for cycle_num in range(mc_input.num_cycles):
        # include a more interpretable printout of each 
        logger.info(f"Evaluating CYCLE {cycle_num+1} of {mc_input.num_cycles+1}")
        cycle_input = deepcopy(mc_input) # copy all settings from the input object to avoid modifying the original multicycle problem
        
        # Change settings to be for single-cycle. Not all settings need to be changed.
        # the current multicycle problem is not affected as this a copy

        # cycle_input.calculation_type = "single_cycle" # switch to single-cycle for evaluating the single-cycle problem
        # we don't have to switch to single_cycle since 

        # Some of the inputs for multicycle can be copied over to single-cycle. Others need to be adjusted
        # Since the inputs have been copied, we do not have to worry about breaking the original multicycle problem

        # GENERAL BLOCK
        cycle_input.calculation_type = "single_cycle" # set to single cycle
        cycle_input.methodology = mc_input.suboptimization['optimizer'] # use the Suboptimization block to get the needed information
        # set initial_temperature and other PSA defaults
        cycle_input.results_dir_name = "cycle_" + str(cycle_num + 1)

        # OPTIMIZER BLOCK
        cycle_input.population_size = mc_input.suboptimization['population_size']
        cycle_input.num_generations = mc_input.suboptimization['number_of_generations']
        cycle_input.objectives = mc_input.suboptimization['objectives']
        # calculate cycle length target for this cycle based on the main optimization's cycle_length_plan value
        try: 
            subcycle_len_dict = {
                'goal': 'meet_target',
                'weight': 1.0, # parameterize?
                'target': mc_input.cycle_length_plan[cycle_num] * 30.5 / 0.95 # Assume 30.5 days in a month and 95% uprate (therefore converting to EFPD)
                # TODO: Parameterize uprate?
            }
        except:
            logger.warning("You must define a 'cycle_length_plan' in your input if doing a mutlicycle calculation!")
        
        cycle_input.objectives['cycle_length'] = subcycle_len_dict

        print(f"Cycle Length Target of Cycle #{cycle_num + 1} is {mc_input.cycle_length_plan[cycle_num]} months which is {cycle_input.objectives['cycle_length']['target']} EFPDs")

        if cycle_num == 0:
            cycle_input.burnt_assemblies = False # no burnt assemblies for the first cycle
            print("THIS IS A FRESH CYCLE, BURNT ASSEMBLIES IS",cycle_input.burnt_assemblies)
            # in the future, when you have burnt assemblies as a possilbe input, this will have to be adjusted to figure out another method of determining is burnt assemvblies are present or not
        else: # all other cycles
            print("THIS IS A BURNT CYCLE - cycle num is",cycle_num)
            cycle_input.burnt_assemblies = True
            # cycle_input.burnt_assemblies = True # burnt assemblies are present for all other cycles

        # ALGORITHM BLOCK
        cycle_input.perturbation_type = mc_input.suboptimization['perturbation_type']

        cycle_input.multicycle_suboptimization = True

        cycle_input.initial_temperature = mc_input.suboptimization['temperature']
        cycle_input.cooling_schedule = mc_input.suboptimization['cooling_schedule']
        cycle_input.secondary_cooling_schedule = mc_input.suboptimization['secondary_cooling_schedule']

        print(f"CYCLE {cycle_num+1} INPUT:")
        cycle_input.genome = deepcopy(solution.single_cycle_from_multicycle(cycle_history,cycle_num,cycle_input)) # single_cycle_from_mutlicycle modifies asssembly_optionsdirectly
        # add burn assemblies will have to be in the process above!
        # parcs_data can remain the same
        
        # print("Output directory:",cycle_input.results_dir_name)
        # print("Num cycles:", cycle_input.num_cycles) # this may be an issue for anything that uses the number of cycles as a check
        # print("Optimizer:",cycle_input.methodology)
        # print("Pop Size:",cycle_input.population_size)
        # print("Num Gens:",cycle_input.num_generations)
        # print(f"Objectives for cycle {cycle_num+1}: {cycle_input.objectives}")
        # print("Perturbation:",cycle_input.perturbation_type)
        # print("Assembly Options:",cycle_input.fa_options)


        # print("Running LP map loader")
        optools.LP_map_loader(cycle_input)

        # print("Assembly Params/Genome:",cycle_input.genome)

        cycle_input = problem_preparation.Prepare_Problem_Values.prepare_calc(cycle_input) # prepare calculation values
        run_single_cycle(cycle_input) # run the single-cycle optimization for this cycle

        # extract info later
        with open(f"cycle_{cycle_num+1}/optimizer_results.csv",'r') as ofile:
            result_lines = ofile.readlines()
            best_fitness = float(result_lines[1].split(",")[2]) # initialize "best_fitness" value
            # print("initialized fitness",best_fitness)
            for line_idx in range(2,len(result_lines)): # obtain the best fitness in this cycle
                # start at line 2 (line 0 is the headers, and best_fitness is initialized to line 1)
                if float(result_lines[line_idx].split(",")[2]) > best_fitness:
                    best_fitness = float(result_lines[line_idx].split(",")[2])
            # print("best fitness",best_fitness)
        total_cycles_fitness += best_fitness # sum the fitnesses of the "best chromosomes" for each cycle
        # print("total cycle fitness",total_cycles_fitness)

    if 'equilibrium_deviation' in mc_input.objectives.keys():
        eq_burnups = []
        for eq_cyc_num in range(mc_input.objectives['equilibrium_deviation']['equilibrium_cycles']):
            # obtain all the BU information
            # print(f"Info obtained from cycle {mc_input.num_cycles - eq_cyc_num}")
            with open(f"cycle_{mc_input.num_cycles - eq_cyc_num}/best_bumap",'r') as ofile:
                bu_list = ofile.read().split("\n")
                new_bu_list = []
                for line in bu_list:
                    line = line.split(" ") # clean up BU into a float list
                    line = [float(i) for i in line] # convert string back to floats
                    new_bu_list.append(line)
                eq_burnups.append(new_bu_list)
        total_std_dev = 0
        # calculate standard deviation between BUs at each index
        for assembly_idx in range(len(eq_burnups[0])):
            for level_idx in range(len(eq_burnups[0][assembly_idx])): # for all 16 sections of the assembly
                # calculate average
                bu_vals = []
                for cyc_bu in eq_burnups:
                    bu_vals.append(cyc_bu[assembly_idx][level_idx])
                total_std_dev += np.std(bu_vals,ddof=1)
                # print(f"New std dev is {total_std_dev} after calculating the deviation at Assembly {assembly_idx} level {level_idx}, the BUs were {bu_vals}")

    # print("MULTICYCLE INPUT MODIFICATION CHECK")
    # print("Chromosome:",solution.chromosome)
    # print("Output directory:",mc_input.results_dir_name)
    # print("Num cycles:",mc_input.num_cycles)
    # print("Optimizer:",mc_input.methodology)
    # print("Num Gens:",mc_input.num_generations)
    # print("Objectives:",mc_input.objectives)
    # print("Perturbs:",mc_input.perturbation_type)
    # print("Assembly Options:",mc_input.fa_options)
    # print("Assembly Params/Genome:",mc_input.genome)

    # Sum up results of each cycle
    # Total Fitness
    if "total_fitness_of_cycles" in mc_input.objectives.keys(): 
        solution.parameters['total_fitness_of_cycles']['value'] = total_cycles_fitness
    # Equilibrium Deviation
    if "equilibrium_deviation" in mc_input.objectives.keys():
        solution.parameters['equilibrium_deviation']['value'] = total_std_dev

    export_loading_history(solution,mc_input) # export out the cycle history for all the cycles
    # draw_loading_history(solution,mc_input) # draw the cycle history with matplotlib for all the cycles

    # return to proper working directory
    logger.debug(f"Returning to original working directory: {cwd}")
    os.chdir(cwd)

    return solution # return solution object and return to standard MIDAS execution

def run_single_cycle(cycle_input):
    """
    Runs a single-cycle optimization using PSA with the MIDAS optimization technique.
    Primarily copied from Optimizer.py() - parallelization cannot be nested so the pool technique leads to an error

    """ 
    from midas.optimizer import Optimizer # import in function to prevent circular input
    logger = logging.getLogger("MIDAS_logger")
    print(f"Optimizer is activated! Beware!")
    optimizer2 = Optimizer(cycle_input) # Run the optimizer with the cycle_input parameters
    optimizer2.build_optimizer()

    logger.info(f"Completed secondary Optimizer assembly. Running secondary optimizer...\n")
    ts = TT.time()

    # equivalent of optimizer2.main()
    print("------------ CHECK 1: Optimizer Assembled ------------")
    restart = False
    if not restart:
## Create results directory and/or clear old
        print(os.getcwd())
        cwd = Path(os.getcwd())
        results_dir = cwd.joinpath(optimizer2.input.results_dir_name)
        if os.path.exists(results_dir):
            logger.debug("Overwriting existing results directory...")
            rmtree(results_dir)
            os.makedirs(results_dir)
        else:
            os.makedirs(results_dir)
        ## cleaning retrain data if any
        if os.path.exists(midas_data.__path_to_store_retrain_data__):
            rmtree(midas_data.__path_to_store_retrain_data__)
        print("path for the cycle",results_dir)
        results_csv_loc = cycle_input.results_dir_name + "/optimizer_results.csv"
## Delete old results file, if necessary, to avoid confusion
        # this step is useful since the new results file won't be written until after Generation 0 is completed.
        if os.path.exists(results_csv_loc):
            logger.debug("Removing existing 'optimizer_results.csv' results file...")
            os.remove(results_csv_loc)
        
## Initialize beginning population
        optimizer2.population.current = []
        namedir = []
        if optimizer2.input.methodology == 'simulated_annealing' and optimizer2.input.num_procs > 1:
            # for parallel simulated annealing the initial population is the size of the buffer
            logger.info("Generating initial population of %s individuals...", optimizer2.input.buffer_size)
            for i in range(optimizer2.input.buffer_size):
                chromosome = optimizer2.get_initial_population(i) 
                optimizer2.population.current.append(optimizer2.generate_solution(f'Gen_0_Indv_{i}', chromosome))
        else:
            logger.info("Generating initial population of %s individuals...", optimizer2.input.population_size)
            for i in range(optimizer2.population.size):
                chromosome = optimizer2.get_initial_population(i) 
                optimizer2.population.current.append(optimizer2.generate_solution(f'Gen_0_Indv_{i}', chromosome))
                namedir.append(f'Gen_0_Indv_{i}')
        print("name directories",namedir)
        print("name of the soution at idx 0",optimizer2.population.current[0].name)
        #if optimizer2.input.code_interface == "surrogate":
        #    import multiprocessing as mp
        #    mp.set_start_method('spawn', force=True) ### NOTE: do not use this for debug mode!!!!!
        #    from surmodel.paralel_MLmodel import init_worker, init_worker_updated
        #    chunksize = max(1, optimizer2.population.size // (optimizer2.input.num_procs * 4))
        xsdict = joblib.load(midas_data.__path_xs_pickle__)#,mmap_mode='r')
        #    ### set pool once 
        #    pool = Pool(processes=optimizer2.input.num_procs, initializer=init_worker)
        #else:
        #    pool = Pool(processes=optimizer2.input.num_procs) #initialize parallel execution

        if optimizer2.input.methodology == 'simulated_annealing'and optimizer2.input.num_procs == 1:
            logger.info(f"Initial Temperature: {optimizer2.input.initial_temperature}")
       

        print("------------ CHECK 2: Initial Populations Generated ------------") 
## Evaluate fitness
        logger.info("Calculating fitness for generation %s...", optimizer2.generation.current)
        ## Execute and parse objective/constraint values
        ### initial with PARCRs running first 
        if optimizer2.generation.current in optimizer2.input.parcs_steps:
            optimizer2.eval_func = parcs343.evaluate
            print('Run parcs initially ', optimizer2.generation.current )
            # if 'pool' in locals():
            #        pool.close()
            #        pool.join()
            #        del pool
            #        gc.collect()
            #        pool = Pool(processes=optimizer2.input.num_procs)
            soln_list = []
            for soln in optimizer2.population.current:
                soln_list.append(optimizer2.eval_func(soln, optimizer2.input))

            optimizer2.population.current = soln_list
            temppop = optimizer2.population.current
            surrogatemodel_BK.extract_data(namedir,optimizer2.input, xsdict) ## extract data after PARCs done
            # # temparcs = optimizer2.population.current
            if optimizer2.generation.current in optimizer2.input.retrain_steps:
                trainmodelrpf(optimizer2.input.if_calibrate)
                traincoremodel_update(optimizer2.input.if_calibrate)
                if optimizer2.input.keep_retraindata==False: ## delete retrain data after retrainning
                    rmtree(midas_data.__path_to_store_retrain_data__)
                ## update pool 
                # if 'pool' in locals():
                #    pool.close()
                #    pool.join()
                #    del pool
                #    gc.collect()
                #    pool = Pool(processes=optimizer2.input.num_procs, initializer=init_worker_updated)
                # ## for printing out fitness value at this step 
                optimizer2.eval_func = surrogatemodel_BK.evaluate
                
                surrogate_sol = []
                for soln in temppop:
                    surrogate_sol.append(optimizer2.evaluate_func(soln,optimizer2.input,xsdict))

                for soln in surrogate_sol:
                    soln.fitness_value = optimizer2.fitness.calculate(soln.parameters)
                for i in range(len(temppop)):
                    soln = surrogate_sol[i]
                    soln_result_list = [str(optimizer2.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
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
            optimizer2.eval_func = surrogatemodel_BK.evaluate ## reset
       
            # for i in range(optimizer2.population.size):
            #     optimizer2.population.current[i] = optimizer2.eval_func(optimizer2.population.current[i], optimizer2.input) ## serial test
    
        else:
            soln_list = []
            for soln in optimizer2.population.current:
                soln_list.append(optimizer2.eval_func(soln, optimizer2.input, xsdict))
            optimizer2.population.current = soln_list
        
        print("------------ CHECK 3: Results Evaluated ------------")

        if 'cost_fuelcycle' in optimizer2.input.objectives.keys():
            for soln in optimizer2.population.current:
                soln.parameters = LWR_fuelcyclecost.get_fuelcycle_cost(soln, optimizer2.input)
        if 'av_fuelenrichment' in optimizer2.input.objectives.keys():
            for soln in optimizer2.population.current:
                soln.parameters = LWR_averageenrichment.get_avfuelenrichment(soln, optimizer2.input)
        ## Calculate fitness from objective/constriant values
        for soln in optimizer2.population.current:
            soln.fitness_value = optimizer2.fitness.calculate(soln.parameters)
        logger.info("Done!")
    
## Archive initial results
        for soln in optimizer2.population.current:
            optimizer2.population.archive['solutions'].append(soln.chromosome)
            optimizer2.population.archive['fitnesses'].append(soln.fitness_value)
            optimizer2.population.archive['parameters'].append(soln.parameters)
        
        ## Only initialize the results file the first time.
        archive_header = ["Generation","Individual","Fitness Value"]
        for param in optimizer2.input.objectives.keys():
            archive_header.append(str(param))
        archive_header.append("Chromosome")
        ## write output file
        opt_results_loc = os.getcwd() + "/cycle/"
        with open(results_csv_loc, 'w') as csvfile:
            csvwriter = csv.writer(csvfile, delimiter=',', quoting=csv.QUOTE_NONE)
            csvwriter.writerow(archive_header)
        
        best_soln_index = [s.fitness_value for s in optimizer2.population.current].index(max([s.fitness_value for s in optimizer2.population.current]))
        for i in range(len(optimizer2.population.current)):
            soln = optimizer2.population.current[i]
            soln_result_list = [str(optimizer2.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
            for param in soln.parameters.keys():
                if param == 'av_fuelenrichment': #reformat this parameter prior to printing
                    soln_result_list.append('{0:.3f}'.format(100*soln.parameters[param]['value'])) #convert w.t. to wo%
                else:
                    soln_result_list.append('{0:.3f}'.format(soln.parameters[param]['value']))
            for gene in soln.chromosome:
                soln_result_list.append(str(gene))
            ## write to output file
            with open(results_csv_loc, 'a') as csvfile:
                csvwriter = csv.writer(csvfile, delimiter=',')
                csvwriter.writerow(soln_result_list)
            if i == best_soln_index:
                best_soln_string = ",".join(soln_result_list)
        
        logger.info("Generation %s Best Individual:", optimizer2.generation.current)
        logger.info(', '.join(archive_header)+'\n'+best_soln_string+'\n')
        
## Create restart file
        logger.debug("Writing restart file %s...",optimizer2.input.job_name+".rst")
        with open(optimizer2.input.job_name+".rst", "wb") as f: # Open in binary write mode
            pickle.dump(optimizer2, f)
    
## Clear solution files to save disk space
        if optimizer2.input.clear_results == "all":
            logger.info("Clearing solution files for Generation 0...")
            os.system(f'rm -rf ./{optimizer2.input.results_dir_name}/Gen_0_Indv_*')
            logger.info("Done!\n")
        elif optimizer2.input.clear_results == "all_but_best":
            logger.info("Clearing all but best solution files for Generation 0...")
            os.system(f'mv ./{optimizer2.input.results_dir_name}/Gen_0_Indv_{best_soln_index} ./{optimizer2.input.results_dir_name}/safeGen_0_Indv_{best_soln_index}')
            os.system(f'rm -rf ./{optimizer2.input.results_dir_name}/Gen_0_Indv_*')
            os.system(f'mv ./{optimizer2.input.results_dir_name}/safeGen_0_Indv_{best_soln_index} ./{optimizer2.input.results_dir_name}/Gen_0_Indv_{best_soln_index}')
            logger.info("Done!\n")
        print("------------ CHECK 4: Results stored in the correct location ------------")
## Iterate Over Generations  ##

    for iter_gens in range(1,optimizer2.generation.total):
        optimizer2.generation.current += 1
    ## Create new generation
        logger.info("Creating population of %s individuals for generation %s...", optimizer2.input.population_size, optimizer2.generation.current)
        
        new_chromosome_list = optimizer2.algorithm.reproduction(optimizer2.population.current, optimizer2.generation)
        

        if optimizer2.input.methodology == 'simulated_annealing' and optimizer2.input.num_procs > 1: # if parallel simulated annealing skip evaluation
            optimizer2.population.current = []
            for i in range(len(new_chromosome_list)):
                if os.path.exists(f"{optimizer2.input.results_dir_name}/{new_chromosome_list[i].name}"): 
                    os.rename(f"{optimizer2.input.results_dir_name}/{new_chromosome_list[i].name}", f'{optimizer2.input.results_dir_name}/Gen_{optimizer2.generation.current}_Indv_{i}')
                new_chromosome_list[i].name = f'Gen_{optimizer2.generation.current}_Indv_{i}'
                optimizer2.population.current.append(new_chromosome_list[i])
            logger.info("Calculating fitness for generation %s...", optimizer2.generation.current)
            logger.info("Done!")

        else: #every other algorithm
            optimizer2.population.current = []
            namedir = []
            for i in range(len(new_chromosome_list)):
                optimizer2.population.current.append(optimizer2.generate_solution(f'Gen_{optimizer2.generation.current}_Indv_{i}', new_chromosome_list[i]))
                namedir.append(f'Gen_{optimizer2.generation.current}_Indv_{i}')
        
        ## Evaluate fitness
            ## If chromosome exists in previous generations, skip call to external code.
            ### testtttttttttt
            # inactive_solutions = []
            # for soln in optimizer2.population.current:
            #     try:
            #         soln_index = optimizer2.population.archive['solutions'].index(soln.chromosome)
            #         soln.fitness_value = optimizer2.population.archive['fitnesses'][soln_index]
            #         soln.parameters = optimizer2.population.archive['parameters'][soln_index]
            #         inactive_solutions.append(soln)
            #         ## skip the removal for test??
            #         optimizer2.population.current.remove(soln)
            #         ## take out some in active solution 
            #         namedir.remove(soln.name)
            #         logger.debug(f"Fitness value for solution '{soln.name}' will be taken from archive entry: {soln_index}.")
            #     except ValueError:
            #         continue #chromosome is unique, do nothing.
            
            logger.info("Calculating fitness for generation %s...", optimizer2.generation.current)
            ## Execute and parse objective/constraint values
            if optimizer2.generation.current in optimizer2.input.parcs_steps:
                optimizer2.eval_func = parcs343.evaluate
                print('Run parcs initially ', optimizer2.generation.current )
                # if 'pool' in locals():
                #    pool.close()
                #    pool.join()
                #    del pool
                #    gc.collect()
                #    pool = Pool(processes=optimizer2.input.num_procs)
                ## new pool
                soln_list = []
                for soln in optimizer2.population.current:
                    soln_list.append(optimizer2.eval_func(soln,optimizer2.input))
                optimizer2.population.current = soln_list
 
                temppop = optimizer2.population.current 
                # ## extract data after PARCS done 
                surrogatemodel_BK.extract_data(namedir, optimizer2.input, xsdict)
                if optimizer2.generation.current in optimizer2.input.retrain_steps:
                    trainmodelrpf(optimizer2.input.if_calibrate)
                    traincoremodel_update(optimizer2.input.if_calibrate)
                    if optimizer2.input.keep_retraindata==False: ## delete retrain data after retrainning
                        rmtree(midas_data.__path_to_store_retrain_data__)
                    # update pool
                    #if 'pool' in locals():
                    #    pool.close()
                    #    pool.join()
                    #    del pool
                    #    gc.collect()
                    #    pool = Pool(processes=optimizer2.input.num_procs, initializer=init_worker_updated)
                    ## for printing out fitness value at this step 
                    optimizer2.eval_func = surrogatemodel_BK.evaluate
                    surrogate_sol = []
                    for soln in temppop:
                        surrogate_sol.append(optimizer2.eval_func(temppop, optimizer2.input, xsdict))
                    
                    for soln in surrogate_sol:
                        soln.fitness_value = optimizer2.fitness.calculate(soln.parameters)
                    for i in range(len(temppop)):
                        soln = surrogate_sol[i]
                        soln_result_list = [str(optimizer2.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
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

                optimizer2.eval_func = surrogatemodel_BK.evaluate ## reset
            else:
                soln_list = []
                for soln in optimizer2.population.current:
                    soln_list.append(optimizer2.eval_func(soln,optimizer2.input,xsdict))

            if 'cost_fuelcycle' in optimizer2.input.objectives.keys():
                for soln in optimizer2.population.current: # we will always calculate fuel cycle cost
                    soln.parameters = LWR_fuelcyclecost.get_fuelcycle_cost(soln, optimizer2.input)
            if 'av_fuelenrichment' in optimizer2.input.objectives.keys():
                for soln in optimizer2.population.current:
                    soln.parameters = LWR_averageenrichment.get_avfuelenrichment(soln, optimizer2.input)
            
            ## Calculate fitness from objective/constriant values
            for soln in optimizer2.population.current:
                soln.fitness_value = optimizer2.fitness.calculate(soln.parameters)
            logger.info("Done!")
            
            ## Recombine active and inactive solutions.
            # for soln in inactive_solutions:
            #     optimizer2.population.current.append(soln)
        print("------------ CHECK 5: All remaining generation iterations evaluated -----------")
    
    ## Archive results
        for soln in optimizer2.population.current:
            optimizer2.population.archive['solutions'].append(soln.chromosome)
            optimizer2.population.archive['fitnesses'].append(soln.fitness_value)
            optimizer2.population.archive['parameters'].append(soln.parameters)
        
        best_soln_index = [s.fitness_value for s in optimizer2.population.current].index(max([s.fitness_value for s in optimizer2.population.current]))
        for i in range(len(optimizer2.population.current)):
            soln = optimizer2.population.current[i]
            soln_result_list = [str(optimizer2.generation.current),str(i),'{0:.3f}'.format(soln.fitness_value)]
            for param in soln.parameters.keys():
                if param == 'av_fuelenrichment': #reformat this parameter prior to printing
                    soln_result_list.append('{0:.3f}'.format(100*soln.parameters[param]['value'])) #convert w.t. to wo%
                else:
                    soln_result_list.append('{0:.3f}'.format(soln.parameters[param]['value']))
            for gene in soln.chromosome:
                soln_result_list.append(str(gene))
            ## write to output file
            with open(results_csv_loc, 'a') as csvfile:
                csvwriter = csv.writer(csvfile, delimiter=',')
                csvwriter.writerow(soln_result_list)
            if i == best_soln_index:
                best_soln_string = ",".join(soln_result_list)
        
        logger.info("Generation %s Best Individual:", optimizer2.generation.current)
        logger.info(', '.join(archive_header)+'\n'+best_soln_string+'\n')
        
    ## Create restart file
        logger.debug("Rewriting restart file %s...",optimizer2.input.job_name+".rst")
        with open(optimizer2.input.job_name+".rst", "wb") as f: # Open in binary write mode
            pickle.dump(optimizer2, f)
        
    ## Clear solution files to save disk space
        if optimizer2.input.clear_results == "all":
            logger.info(f"Clearing solution files for Generation {optimizer2.generation.current}...")
            os.system(f'rm -rf ./{optimizer2.input.results_dir_name}/Gen_{optimizer2.generation.current}_Indv_*')
            logger.info("Done!\n")
        elif optimizer2.input.clear_results == "all_but_best":
            logger.info(f"Clearing all but best solution files for Generation {optimizer2.generation.current}...")
            os.system(f'mv ./{optimizer2.input.results_dir_name}/Gen_{optimizer2.generation.current}_Indv_{best_soln_index} ./{optimizer2.input.results_dir_name}/safeGen_{optimizer2.generation.current}_Indv_{best_soln_index}')
            os.system(f'rm -rf ./{optimizer2.input.results_dir_name}/Gen_{optimizer2.generation.current}_Indv_*')
            os.system(f'mv ./{optimizer2.input.results_dir_name}/safeGen_{optimizer2.generation.current}_Indv_{best_soln_index} ./{optimizer2.input.results_dir_name}/Gen_{optimizer2.generation.current}_Indv_{best_soln_index}')
            logger.info("Done!\n")
        terminate = optimizer2.termination_criteria.TC_methods(optimizer2.population.current, optimizer2.input.termination_criteria)
        if terminate == True: 
            logger.info("--Run terminated due to termination criterion being met--\n")
            break

        print("------------ CHECK 6: Solutions written and cleared ------------")

    ## Optimization concluded
    print("------------ CHECK 7: OPTIMIZATION LOOP ESCAPED ------------")
    ## cleanning
    #if 'pool' in locals():
    #    pool.close()
    #    pool.join()
    #    gc.collect()
    # Report best solution information in output file
    optimization_information = optools.Solution_Reporting()
    best_solution_info = optimization_information.best_solution_information(results_csv_loc)
    print("Best Solution Info:",best_solution_info)
    logger.info("Best solution found in optimization: \n")
    for key in best_solution_info:
        logger.info(f'{key}: {best_solution_info[key]}')
    with open(cycle_input.results_dir_name + "/best_solution_chromosome.csv", 'w') as csvfile:
        csvwriter = csv.writer(csvfile, delimiter=',', quoting=csv.QUOTE_NONE)
        csvwriter.writerow(best_solution_info['Chromosome'])
   
    # copy the BU map of the best solution to the main cycle directory
    print("COPYING BEST BURNUPMAP")
    best_soln_dir_name = f"Gen_{best_solution_info['Generation']}_Indv_{best_solution_info['Individual']}"
    os.system(f'cp {cycle_input.results_dir_name}/{best_soln_dir_name}/bumap {cycle_input.results_dir_name}/best_bumap')    
 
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
    with open(cycle_input.results_dir_name + "/optimization_statistics.csv", 'w') as file:
        file.write('Generation, Average Fitness, Maximum Fitness, Standard Deviation of Fitness\n')
        for gen in statistics:
            avg_fit = statistics[gen]['Average_Fitness']
            max_fit = statistics[gen]['Average_Fitness']
            std_fit = statistics[gen]['Std_Fitness']
            file.write(f"{int(gen.split('_')[1])},{avg_fit},{max_fit},{std_fit}\n")

    #Plot statistics info if user turned on plot (don't plot)
    # if optimizer2.input.statistics_plots:
    #    optimization_information.plot_optimization_statistics()
    #Plot convergence if user turned on convergence
    # if optimizer2.input.convergence_plots:
    #    optimization_information.plot_optimization_convergence()

    print("------------ CHECK 8: Statistics Saved ------------")

    # nevertheless, this can be resolved later
    logger.info(f'Execution completed after {TT.time()-ts:.5f} seconds')

    
    return

def export_loading_history(solution,mc_input): # Exports the fuel assembly history for each cycle
    # Called while in the directory of the solution
    
    # List batches placed in each section (and how many times they've been burnt)
    # obtain the cycles
    cycle_chromosomes = []
    
    # obtain indexes belonging to each section
    sec_idx = [[i for i, x in enumerate(optools.LP_map(mc_input,1)) if x == 1], [i for i, x in enumerate(optools.LP_map(mc_input,2)) if x == 1], [i for i, x in enumerate(optools.LP_map(mc_input,3)) if x == 1]]
    
    if mc_input.num_assemblies == 157:
        mirrored_idxs = [1, 9, 16, 23, 29, 34, 38]
        fa_to_bumap = {0:0,
                       1:9, 2:10, 3:11, 4:12, 5:13, 6:14, 7:15, 8:16,
                       9:18, 10:19, 11:20, 12:21, 13:22, 14:23, 15:24,
                       16:27, 17:28, 18:29, 19:30, 20:31, 21:32, 22:33,
                       23:36, 24:37, 25:38, 26:39, 27:40, 28:41,
                       29:45, 30:46, 31:47, 32:48, 33:49,
                       34:54, 35:55, 36:56, 37:57,
                       38:63, 39:64}
    elif mc_input.num_assemblies == 193:
        mirrored_idxs = [1, 9, 17, 25, 32, 39, 45]
        fa_to_bumap = {0:0,
                       1:9, 2:10, 3:11, 4:12, 5:13, 6:14, 7:15, 8:16,
                       9:18, 10:19, 11:20, 12:21, 13:22, 14:23, 15:24, 16:25,
                       17:27, 18:28, 19:29, 20:30, 21:31, 22:32, 23:33, 24:34,
                       25:36, 26:37, 27:38, 28:39, 29:40, 30:41, 31:42,
                       32:45, 33:46, 34:47, 35:48, 36:49, 37:50, 38:51,
                       39:54, 40:55, 41:56, 42:57, 43:58, 44:59,
                       45:63, 46:64, 47:65, 48:66}

    batch_numbers = {} # batch nums / labels to batch
    batch_numbers_archive = {} # copy of batch_numbers since we modify batch_numbers for handling fully burnt fuel
    # each batch should be uniquely identified by its nametag
    num_batches = 0

    with open('cycle_history.txt','w') as cfile:
        cfile.write(f"CYCLE HISTORY FOR MULTICYCLE SOLUTION {solution.name}\n")
        fully_burnt_batch_lines = [] # initialize - this will persist throughout all the cycles!        
        for cyc_num in range(mc_input.num_cycles):
            cfile.write(f"=============== CYCLE {cyc_num+1} ===============\n")
            
            with open(f'cycle_{cyc_num+1}/best_solution_chromosome.csv','r') as bestcyc:
                best_chrom = bestcyc.readline()
            best_chrom = best_chrom.replace("\n","").split(",")
            
            # assign batch numbers to "best chrom"
            best_chrom_sort = deepcopy(best_chrom)
            best_chrom_sort.sort() # .sort() modified the variable itself instead of returning the sorted version
            best_chrom_sort = list(dict.fromkeys(best_chrom_sort)) # remove duplicates
            for chrom in best_chrom_sort:
                if chrom.count("CYC") == 1: # if this is 1, then this is a fresh batch and should be assigned a number
                    num_batches += 1
                    batch_numbers[chrom] = int(chrom.split("Batch-")[1].split("-")[0]) # assign batch number
                    batch_numbers_archive[chrom] = int(chrom.split("Batch-")[1].split("-")[0])

            cycle_chromosomes.append(best_chrom)

            with open(f'cycle_{cyc_num+1}/optimizer_results.csv') as all_results:
                all_res = all_results.readlines()
            headers = all_res[0].replace("\n","").split(",")

            for res in all_res:
                res = res.replace("\n","").split(",")
                res_chrom = res[-len(best_chrom):] # find the result chromosome
                if best_chrom == res_chrom:
                    best_res = res
                    break

            best_res_dict = {} # change to dictionary due to index difference issues
            for idx in range(len(headers)-1): # don't include the chromosome
                try:
                    best_res_dict[headers[idx]] = float(best_res[idx])
                except: # if you can't convert to a float, just save it as a string
                    best_res_dict[headers[idx]] = best_res[idx]
                      
            cfile.write(f"Fitness: {best_res_dict['Fitness Value']}, Cost: {round(best_res_dict['cost_fuelcycle'])} USD, Cycle Length: {best_res_dict['cycle_length']} EFPD compared to {round(mc_input.cycle_length_plan[cyc_num] * 30.5 / 0.95)}\n") # params for the cycle
            cfile.write(f"Fuel Loading Pattern: {str(res[-len(best_chrom):])}\n") # print the cycle chromosome
            
            batches_in_section = [] # find the batches used in this section

            # Print out section-by-section data
            for section in range(1,4):
                cfile.write(f"Section {section}:\n")
                lines_for_section = []
                for idx in sec_idx[section-1]: # for each assembly
                    # obtain batch tag
                    batch_tag = best_chrom[idx].split("_")[0] # the _ symbol is the divider between different cycles
                    batches_in_section.append(batch_tag) # append the batch tag
                    
                    # obtain previous cycle BUs (and their indexes)
                    batch_tag_split = best_chrom[idx].split("-CYC")
                    prev_bu_info = "" # initialize previous BU info holder
                    if len(batch_tag_split) == 2: # fresh fuel only has one '-CYC' number in it
                        pass
                    else:    
                        # obtain previous BU info
                        for prev_bu_info_idx in range(1,len(batch_tag_split)-1): # e.g. if this is the second burn, len(batch_tag_split) would be 3 and thus this for loop only runs once, since there is only one previous burnup to collect
                            prev_cyc = int(batch_tag_split[prev_bu_info_idx].split("-SEC")[0])
                            prev_sec = int(batch_tag_split[prev_bu_info_idx].split("-SEC")[1].split("_")[0]) # grab the info between "-SEC" and the next "_", which is the section number
                            prev_fa_idx = int(batch_tag_split[prev_bu_info_idx].split("_")[1])
                            bu_avg_past = round(np.average(optools.obtain_prev_assembly_burnup(prev_cyc,fa_to_bumap[prev_fa_idx])),2)
                            prev_bu_info = prev_bu_info + f" Cycle {prev_cyc} in Section {prev_sec} at Pos. {prev_fa_idx} with BU {bu_avg_past}"
                    # find avg BU of the current cycle
                    bu_avg_current = round(np.average(optools.obtain_prev_assembly_burnup(cyc_num+1,fa_to_bumap[idx])),2)
                    
                    # append info
                    entry_string = f"Batch {batch_numbers[batch_tag]}, Assembly {batch_tag} at Pos. {idx} with BU: {bu_avg_current}"
                    if len(prev_bu_info) != 0: # if there is previous history to include, include it
                        entry_string = entry_string + f" (Previous History:{prev_bu_info})"
                    
                    # sidenote for mirrored indexes
                    if idx in mirrored_idxs:
                        entry_string = entry_string + " * This is a mirrored assembly, so there are different BUs on either side of the quarter core. This is the BU for the left side of the quarter core which is explicitly defined by the program rather than implicitly mirrored."

                    entry_string = entry_string + "\n"

                    lines_for_section.append(entry_string)
                lines_for_section.sort() # Sort so that the assemblies appear in batch order

                for line in lines_for_section:
                    cfile.write(line)
            
            # "Standby" batches not being used   
            # Obtain list of unused batches
            unused_batches = []
            for batch in batch_numbers.keys():
                if batch not in batches_in_section:
                    unused_batches.append(batch)
            if len(unused_batches) == 0: # if all the batches used are fresh (unlikely, unless in the first cycle)
                cfile.write("There are no unused previously burnt batches!\n")
            else: # write the fuel inventory
                cfile.write("Unused Fuel Inventory:\n")
                unused_batch_lines = []
                for unused_batch in unused_batches:
                    # count the assemblies in the batch
                    # do this by counting the number of times it appears in its fresh cycle
                    unused_batch_first_cyc = int(unused_batch.split("-CYC")[1].split("-SEC")[0]) # remove the "-SEC" part
                    assembly_count = cycle_chromosomes[unused_batch_first_cyc-1].count(unused_batch)
                    
                    # how many times has it been burnt?
                    # count the number of LPs it appears in prior to this one
                    burn_count = 0
                
                    cycles_used_in = []
                    section_used_in = []
                    
                    for prev_cyc_chrom_idx in range(cyc_num): # e.g. if this is cycle # 3, then look at cycles 1 and 2
                        for assembly_idx in range(len(cycle_chromosomes[prev_cyc_chrom_idx])):
                            batch_tag_of_chrom = cycle_chromosomes[prev_cyc_chrom_idx][assembly_idx].split("_")[0]
                            if unused_batch == batch_tag_of_chrom:
                                burn_count += 1
                                cycles_used_in.append(prev_cyc_chrom_idx) # cycles_used_in[-1] is the most recent cycle this assembly was used in
                                # you can obtain section number from the tag
                                sec_num = int(cycle_chromosomes[prev_cyc_chrom_idx][assembly_idx].split("-SEC")[burn_count].split("_")[0]) # find the correct "-SEC" number 
                                section_used_in.append(sec_num)
                                break # only need to find it once, then skip to the next cycle to look for more burns
                    
 
                    # find average BUs of all the assemblies in this batch so far
                    # obtain the most recent cycle this has been used in, grab all the assembly indexes from cycle_chromosomes, and then average it for all assemblies
                    avg_bus_in_cycle = []
                    for assembly_idx in range(len(cycle_chromosomes[cycles_used_in[-1]])):
                        if unused_batch in cycle_chromosomes[cycles_used_in[-1]][assembly_idx]: # if the batch tag is found in the assembly
                            avg_bus_in_cycle.append(np.average(optools.obtain_prev_assembly_burnup(cycles_used_in[-1]+1,fa_to_bumap[assembly_idx])))
                   
                    base_batch_line = f"Batch {batch_numbers[unused_batch]}: {unused_batch} {assembly_count} {'Assembly' if assembly_count == 1 else 'Assemblies'}"
                    if burn_count < 3:
                        unused_batch_line = base_batch_line + f". Batch was previously burnt {burn_count} time{'s' if burn_count > 1 else ''} and has a current average assembly BU of {round(np.average(avg_bus_in_cycle),2)}"
                        unused_batch_line = unused_batch_line + "\n"
                        unused_batch_lines.append(unused_batch_line)
                    elif burn_count == 3: 
                        fully_burnt_batch_line = base_batch_line + f". BU history:"
                        for used_in_cyc in cycles_used_in:
                            # get average BU
                            avg_bus_in_cycle = []
                            for assembly_idx in range(len(cycle_chromosomes[used_in_cyc])):
                                if unused_batch in cycle_chromosomes[used_in_cyc][assembly_idx]: # if the batch tag is found in the assembly
                                    avg_bus_in_cycle.append(np.average(optools.obtain_prev_assembly_burnup(used_in_cyc+1,fa_to_bumap[assembly_idx])))
                            fully_burnt_batch_line = fully_burnt_batch_line + f" Cycle {used_in_cyc+1}, Section {section_used_in[cycles_used_in.index(used_in_cyc)]} BU {round(np.average(avg_bus_in_cycle),2)}"

                        fully_burnt_batch_line = fully_burnt_batch_line + "\n"
                        fully_burnt_batch_lines.append(fully_burnt_batch_line)
                        batch_numbers.pop(unused_batch)
                        # use pop() to remove key from batch_numbers for computational efficiecny, but save fully_burnt_batch_lines throughout all cycles as we want to show how the UNF inventory piles up over time
                    # get rid of the ones burnt twice (eventually)    

                
                unused_batch_lines.sort() # sort by batch number
                # do not sort fully_burnt_batch_lines as it is by order of being burnt out
                
                for line in unused_batch_lines:
                    cfile.write(line)

                if len(fully_burnt_batch_lines) != 0:
                    cfile.write("Used Nuclear Fuel Storage Inventory:\n")
                for line in fully_burnt_batch_lines: # write ENTIRE burnt inventory, since we want to visualize how the UNF storage stockpile increases
                    cfile.write(line)

    # Draw charts
    # num_batches gives us the max batch num

    bu_dataset = []
    # initialize with zeroes
    batch_dataset = []

    for cycle_num in range(mc_input.num_cycles):
        cycle_dataset = []
        with open(f"cycle_{cycle_num+1}/best_bumap",'r') as ofile:
            bu_lines = ofile.readlines()
        for line in bu_lines: # probably not efficient to keep opening the file if we're only getting one value from it
            bu_assembly = np.average(list(map(float,line.replace("\n","").split(" "))))
            cycle_dataset.append(bu_assembly)
        cycle_dataset = np.array(cycle_dataset).reshape(9,9)
        bu_dataset.append(cycle_dataset)

        batch_list = [0] * 81
        
        for assembly_idx in range(len(cycle_chromosomes[cycle_num])):
            # find the batch
            batch_tag = cycle_chromosomes[cycle_num][assembly_idx].split("_")[0]
            batch_list[fa_to_bumap[assembly_idx]] = batch_numbers_archive[batch_tag]
            # mirror
            if assembly_idx in mirrored_idxs:
               batch_list[1 + mirrored_idxs.index(assembly_idx)] = batch_numbers_archive[batch_tag]
        batch_list = np.array(batch_list).reshape(9,9)
        batch_dataset.append(batch_list)
    
    # max of 5 per chart
    cycle_counter = 0
    while cycle_counter < mc_input.num_cycles:
        first_cycle = cycle_counter + 1
        cycs_left = mc_input.num_cycles - cycle_counter
        if cycs_left < 5: # if less than five cycles left, adjust the plot accordingly
            cycle_counter += cycs_left
        else:
            cycle_counter += 5
            cycs_left = 5
        fig, axs = plt.subplots(2,cycs_left) # plots 2 x cycs_left or (2x5 if we've hit the max per figure amount of 5 cycles per chart)

        fig.suptitle(f'Loading History for {solution.name} (Cycles {first_cycle} to {cycle_counter})')

        norm1 = mcolors.Normalize(vmin=0, vmax=50)
        colorizer1 = mcolorizer.Colorizer(norm=norm1,cmap='inferno_r') # colorizer

        base_list = ["#7e1e9c","#15b01a","#0343df","#f97306","#ff81c0","#653700","#e50000","#95d0fc","#029386","#96f97b","#c20078","#ffff14","#929591","#bf77f6","#033500","#d1b26f","#00ffff","#ae7181","#ff028d","#ffd1df"] # unique enough colors to be distinguished. repeats every 20 batches because we run out of workable colors
        batch_color_list = ["white"] # zero means no assembly, so color it white
        while len(batch_color_list) < num_batches: # keep adding loops of the 20 colors until we have enough for each batch
            batch_color_list = batch_color_list + base_list

        norm2 = mcolors.Normalize(vmax=num_batches)
        batch_cmap = mcolors.ListedColormap(batch_color_list[0:num_batches])
        colorizer2 = mcolorizer.Colorizer(norm=norm2,cmap=batch_cmap)

        images = []
        for ax, data in zip(axs.flat[0:cycs_left], bu_dataset[first_cycle-1:cycle_counter]): # BU map
            ax.set_axis_off()
            images.append(ax.imshow(data, colorizer=colorizer1))
        for ax, data in zip(axs.flat[cycs_left:], batch_dataset[first_cycle-1:cycle_counter]): # batch map
            ax.set_axis_off()
            images.append(ax.imshow(data, colorizer=colorizer2))

        fig.colorbar(images[cycs_left], ax=axs, orientation='horizontal', fraction=0.1, ticks=range(num_batches+1))
        fig.colorbar(images[0], ax=axs, orientation='horizontal', fraction=0.1)

        plt.show()
        plt.savefig(f'loading_history_{first_cycle}-{cycle_counter}.png')
        plt.close()

    return
