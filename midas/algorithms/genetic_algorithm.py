## Import Block ##
import logging
from copy import deepcopy
import random
import warnings
from midas.utils import optimizer_tools as optools
import numpy as np

## Classes ##
class Genetic_Algorithm():
    """
    Class for performing optimization using the genetic algorithm.

    Parameters:
        population: Class
            Class that contains the population size and stores the current
            solutions in the parent and child populations.
        generation: Class
            Keeps track of the current and total number of generations that
        selection: Class _evaluate
            different solutions in the optimization.
        file_settings: Dictionary
            The settings file read into the optimization. Carried through because
            some information needed to be carried along, but pickling all of the
            information didn't seem like a good way to carrty it thorugh the optimization.

    Written by Brian Andersen. 1/9/2020
    Updated by Nicholas Rollins. 10/03/2024
    """
    def __init__(self, input):
        self.input = input        
        #!TODO: check this functionality and add it back in if necessary.
        '''if 'cleanup' in file_settings['optimization']:
            self.number_generations_post_cleanup = 2 #Arbitrarily chosen default.
            if file_settings['optimization']['cleanup']['perform']:
                self.perform_cleanup = True
            else: 
                self.perform_cleanup = False
        else:
            self.perform_cleanup = False
        
        if 'neural_network' in file_settings:
            from crudworks import CRUD_Predictor
            self.crud = CRUD_Predictor(file_settings)'''
    
    def reproduction(self, pop_list, gen_obj): #!TODO: apply constraints.
        """
        Generates a new generation of individuals by performing crossover and mutation 
        operations on the parents generation. These operations are performed on an ordered 
        list of parents, as biased by the selection method.
        
        Updated by Nicholas Rollins. 09/27/2024
        Updated by Jake Mikouchi. 01/06/2025
        """
    ## Container for holding new list of child chromosomes
        child_chromosome_list = []
   
    ## create list of solutions for crossover.
        crossover_list = []
        for soln in pop_list:
            crossover_list.append(soln.chromosome)

    # determine elites from previous generation if requested in input file
        Elites = GA_reproduction.Determine_Elites(self.input.elites, self.input.population_size, deepcopy(pop_list))

        if len(crossover_list)%2 == 1: #make sure there is an even number of individuals in the crossover list.
            soln_to_move = random.choice(crossover_list)
            crossover_list.append(soln_to_move)
   
    ## preserve key model parameters
        core_parameters = [self.input.nrow, self.input.ncol, self.input.num_assemblies,
                            self.input.symmetry, self.input.calculation_type]
    ## Perform Crossover
        Num_children = int(self.input.population_size) - len(Elites)
        parents = self.selection_methods(pop_list, int(self.input.population_size), self.input.selection)
        p_indx = 0
        while len(child_chromosome_list) < Num_children:
            mate_one = parents[p_indx]
            try:
                mate_two = parents[p_indx+1]
            except: 
                mate_two = parents[0]
            p_indx += 2
            child_one, child_two = self.crossover_methods(self.input, mate_one, mate_two, self.input.crossover, 
                                                            core_parameters, self.input.genome, self.input.batches) 
            if len(child_chromosome_list) == Num_children - 1: 
                child_chromosome_list.append(random.choice([child_one,child_two]))
            else:
                child_chromosome_list.extend([child_one, child_two])

    ## Perform Mutation
        curr_mutation_rate = GA_reproduction.linear_update(self.input.mutation_rate['initial_rate'], self.input.mutation_rate['final_rate'], 
                                                           gen_obj.current, gen_obj.initial, gen_obj.total)
        mutation_list  = [] 
        for soln in child_chromosome_list:
            if random.random() < curr_mutation_rate:
                mutation_list.append(soln)
                child_chromosome_list.remove(soln)

        for chromosome in mutation_list:
            if self.input.mutation_type == "mutate_by_gene":
                child = GA_reproduction.mutate_by_gene(self.input, chromosome)
            elif self.input.mutation_type =="mutate_by_scramble":
                child = GA_reproduction.mutate_by_scramble(self.input, chromosome)
            elif self.input.mutation_type == "mutate_by_swap":
                child = GA_reproduction.mutate_by_swap(self.input, chromosome)
            else:
                raise ValueError("Requested mutation type not recognized.")
            child_chromosome_list.append(child)
    
    ## add elites into population
        child_chromosome_list.extend(Elites)

        return child_chromosome_list
    
    def selection_methods(self, pop_list, pop_size, method):
        """
        Method for distributing to the requested GA selection method.
        
        Written by Nicholas Rollins. 10/08/2024
        updated by Jake Mikouchi. 12/24/2024
        """

        ## TODO modify selection methods for use in queling
        if method["method"] == 'roulette':
            pop_list = GA_selection.roulette(pop_list, pop_size) #assume no culling (only selecting parents) 
        elif method["method"] == 'tournament':
            pop_list = GA_selection.tournament(pop_list, pop_size) #assume no culling (only selecting parents) 
        elif method["method"] == 'ktournament':
            pop_list = GA_selection.ktournament(pop_list, pop_size, method) #assume no culling (only selecting parents) 
        elif method["method"] == 'truncation':
            pop_list = GA_selection.truncation(pop_list, pop_size) #assume no culling (only selecting parents) 
        elif method["method"] == 'sus':
            pop_list = GA_selection.sus(pop_list, pop_size) #assume no culling (only selecting parents) 
        elif method["method"] == 'random':
            pop_list = GA_selection.random(pop_list, pop_size) #assume no culling (only selecting parents) 
        
        return pop_list
    
    def crossover_methods(self, input_obj, mate_one, mate_two, crossover, core_parameters, genome, batches):
        """
        Method for distributing to the requested GA crossover method.
        
        Written by Jake Mikouchi. 1/5/2025
        """
        if crossover['method'] == 'uniform':
            child_one, child_two = GA_reproduction.uniform_crossover(input_obj, mate_one, mate_two, 
                                                            crossover['crossover_rate'], 
                                                            core_parameters, genome, batches)
        elif crossover['method'] == 'random_element':
            child_one, child_two = GA_reproduction.random_element_crossover(input_obj, mate_one, mate_two, 
                                                            crossover['num_swaps'], 
                                                            core_parameters, genome, batches)
        elif crossover['method'] == 'one_point':
            child_one, child_two = GA_reproduction.one_point_crossover(input_obj, mate_one, mate_two, 
                                                            core_parameters, genome, batches)
        elif crossover['method'] == 'two_point':
            child_one, child_two = GA_reproduction.two_point_crossover(input_obj, mate_one, mate_two, 
                                                            core_parameters, genome, batches)
        return child_one, child_two
    
class GA_reproduction():
    """
    Functions for performing reproduction of chromosomes using GA
    methodologies, including crossover and mutation. Does not include
    the random generation of new individuals.
    
    Written by Nicholas Rollins. 09/27/2024
    """
    
    def uniform_crossover(input_obj, chromosome_one, chromosome_two, crossover_rate, core_parameters, genome, batches=None):
        """
        Function for performing crossover of the mated solutions by swapping
        differing genes between the chromosomes. Edited as of 1/20/2020 to account
        for fixed gene counts in problems.

        Parameters:
            chromosome_one: list
                The first genome that is to undergo crossover.
            chromosome_two: list
                The second geneome that is to undergo crossover.
            crossover_rate: float
                Used here to determine the number of genes that are swapped.

        Written by Brian Andersen. 8/29/2019
        Updated by Jake Mikouchi 12/24/2024
        """
        difference_positions = GA_reproduction.return_different_positions(chromosome_one, chromosome_two)

        genes_list = list(genome.keys())
        if batches:
            genes_list = list(batches.keys())
        
        chromosome_is_valid = False
        attempts = 0

        while not chromosome_is_valid:
            if attempts > 10000:
                logger = logging.getLogger("MIDAS_logger")
                logger.error("Uniform Crossover has failed after 10,000 attempts. Consider relaxing the constraints on the input space.")
                return chromosome_one, chromosome_two
                # raise ValueError("Uniform Crossover has failed after 10,000 attempts. Consider relaxing the constraints on the input space.")
            
            child_one = []
            child_two = []
            position_count = 0
            for indx in range(len(chromosome_one)):
                i = chromosome_one[indx]
                j = chromosome_two[indx]
                if position_count in difference_positions:
                    if random.random() < crossover_rate:
                        if batches: #equilibrium cycle optimization
                            if i[0] != j[0]: #batches don't match.
                                #constrain input for child_one and child_two
                                child1_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, batches, core_parameters, 
                                                                                             child_one, chromosome_one, indx)
                                child2_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, batches, core_parameters, 
                                                                                             child_two, chromosome_two, indx)
                                if j[0] in child1_gene_opts and i[0] in child2_gene_opts: #swap batches
                                    child_one.append((j[0],None))
                                    child_two.append((i[0],None))
                                else: #don't swap batches
                                    child_one.append(i)
                                    child_two.append(j)
                            elif i[1] != j[1]: #FA's don't match.
                                #swapping FA's won't be constrained here; any potential conflicts will be resolved by EQ_reload_fuel().
                                child_one.append(j)
                                child_two.append(i)
                        else: #all other optimizations
                            #constrain input for child_one and child_two
                            child1_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, genome, core_parameters, 
                                                                                            child_one, chromosome_one, indx)
                            child2_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, genome, core_parameters, 
                                                                                            child_two, chromosome_two, indx)
                            if j in child1_gene_opts and i in child2_gene_opts: #swap genes
                                child_one.append(j)
                                child_two.append(i)
                            else: #don't swap genes
                                child_one.append(i)
                                child_two.append(j)
                    else: #don't swap genes
                        child_one.append(i)
                        child_two.append(j)
                else: #don't swap genes
                    child_one.append(i)
                    child_two.append(j)
                position_count += 1
                
            attempts += 1
            # final check for adherence to input constraints
            if batches:
                if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_one) and \
                    optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_two):
                    chromosome_is_valid = True
            else:
                if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_one) and \
                    optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_two):
                    chromosome_is_valid = True

        if batches: #reload fuel in 'None' locations.
            child_one = optools.Solution.EQ_reload_fuel(genome,core_parameters,child_one)
            child_two = optools.Solution.EQ_reload_fuel(genome,core_parameters,child_two)

        return child_one, child_two
    
    def random_element_crossover(input_obj, chromosome_one, chromosome_two, num_swaps, core_parameters, genome, batches=None):
        """
        genes are randomly selected within each chromosome to be swapped. 
        This is intended to have greater randomness than uniform crossover and be better for problems with fewer number of genes (assemblies)
        This method is not exactly "crossover", and is more a combination of crossover and mutation.
        This is because the position of swapped genes is not preserved in the chromosomes.
        Despite this, this method works quite well for loading patterns.

        Written by Jake Mikouci. 1/05/25
        Updated by Nicholas Rollins. 1/21/25
        """

        genes_list = list(genome.keys())
        if batches:
            genes_list = list(batches.keys())

        # creates list of potential positions to be swapped
        chromosome_elements = [i for i in range(len(chromosome_one))]
        
        # list to store genes which have already been swapped
        c1_swapped_elements = []
        c2_swapped_elements = []

        child_one = deepcopy(chromosome_one)
        child_two = deepcopy(chromosome_two)
        for i in range(num_swaps):
            attempts = 0
            chromosome_is_valid = False
            # selects genes to be swapped and ensures that children are valid solutions
            while chromosome_is_valid == False:
                if attempts > 1000:
                    raise ValueError("Random Element Crossover has failed after 1,000 attempts. Consider relaxing the constraints on the input space.")
            
                # select random novel position in each chromosome
                c1_gene_position = random.choice(chromosome_elements)
                c2_gene_position = random.choice(chromosome_elements)
                antihang = 0
                while c1_gene_position in c1_swapped_elements:
                    c1_gene_position = random.choice(chromosome_elements)
                    antihang += 1
                    if antihang > 1000:
                        raise ValueError("Random Element Crossover has failed to select a novel location after 1,000 attempts.")
                antihang = 0
                while c2_gene_position in c2_swapped_elements:
                    c2_gene_position = random.choice(chromosome_elements)
                    antihang += 1
                    if antihang > 1000:
                        raise ValueError("Random Element Crossover has failed to select a novel location after 1,000 attempts.")

            
                if batches:
                    # only consider valid gene options
                    child1_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, batches, core_parameters, 
                                                                                             child_one, chromosome_one, c1_gene_position)
                    child2_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, batches, core_parameters, 
                                                                                             child_two, chromosome_two, c2_gene_position)
                    # swaps genes
                    if child_two[c2_gene_position][0] in child1_gene_opts and \
                       child_one[c1_gene_position][0] in child2_gene_opts:
                        child_one[c1_gene_position] = (child_two[c2_gene_position][0],None)
                        child_two[c2_gene_position] = (child_one[c1_gene_position][0],None)
                    else:
                        attempts += 1
                        continue
                        
                else:
                    # only consider valid gene options
                    child1_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, genome, core_parameters, 
                                                                                    child_one, chromosome_one, c1_gene_position)
                    child2_gene_opts = optools.Gene_Validity_check.contraceptive_check(input_obj, genes_list, genome, core_parameters, 
                                                                                    child_two, chromosome_two, c2_gene_position)

                    # swaps genes
                    if child_two[c2_gene_position] in child1_gene_opts and \
                       child_one[c1_gene_position] in child2_gene_opts:
                        child_one[c1_gene_position] = deepcopy(child_two[c2_gene_position])
                        child_two[c2_gene_position] = deepcopy(child_one[c1_gene_position])
                    else:
                        attempts += 1
                        continue

                # stores positions that have been previously swapped
                c1_swapped_elements.append(c1_gene_position)
                c2_swapped_elements.append(c2_gene_position)

                attempts += 1
                
                # final check for adherence to input constraints
                if batches:
                    if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_one) and \
                        optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_two):
                        chromosome_is_valid = True
                else:
                    if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_one) and \
                        optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_two):
                        chromosome_is_valid = True
            
        if batches: #reload fuel in 'None' locations and resolve conflicts.
            child_one = optools.Solution.EQ_reload_fuel(genome,core_parameters,child_one)
            child_two = optools.Solution.EQ_reload_fuel(genome,core_parameters,child_two)
            
        return child_one, child_two

    def one_point_crossover(input_obj, chromosome_one, chromosome_two, core_parameters, genome, batches=None):
        """
        the entire gene sequence of chromosome_one and chromosome_two is split and grafted at a single random point
        This method preserves gene positions within the chromosome, however this is not ideal for loading patterns.
        This is due to the spatial dependence of assemblies in loading patterns. 

        Written by Jake Mikouchi. 1/05/25
        Updated by Nicholas Rollins. 1/21/25
        """
        genes_list = list(genome.keys())
        if batches:
            genes_list = list(batches.keys())
        
        # selects position to be swapped
        crossover_position = random.choice(range(len(chromosome_one)))
        
        attempts = 0
        chromosome_is_valid = False
        while chromosome_is_valid == False:
            if attempts > 100000:
                logger = logging.getLogger("MIDAS_logger")
                logger.error("One Point Crossover has failed after 100,000 attempts. Consider relaxing the constraints on the input space.")
                return chromosome_one, chromosome_two
                # raise ValueError("One Point Crossover has failed after 100,000 attempts. Consider relaxing the constraints on the input space.")

            child_one_seq_a = chromosome_one[:crossover_position]
            child_one_seq_b = chromosome_one[crossover_position:]
            child_two_seq_a = chromosome_two[:crossover_position]
            child_two_seq_b = chromosome_two[crossover_position:]

            # creates children with swapped genes
            child_one = child_one_seq_a + child_two_seq_b
            child_two = child_two_seq_a + child_one_seq_b
            
            attempts += 1
            # final check for adherence to input constraints
            if batches:
                if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_one) and \
                    optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_two):
                    chromosome_is_valid = True
            else:
                if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_one) and \
                    optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_two):
                    chromosome_is_valid = True

        if batches: #reload fuel in 'None' locations and resolve conflicts.
            child_one = optools.Solution.EQ_reload_fuel(genome,core_parameters,child_one)
            child_two = optools.Solution.EQ_reload_fuel(genome,core_parameters,child_two)

        return child_one, child_two

    def two_point_crossover(input_obj, chromosome_one, chromosome_two, core_parameters, genome, batches=None):
        """
        the entire gene sequence of chromosome_one and chromosome_two is split and grafted at a single random point on each sequence

        Written by Jake Mikouchi. 1/05/25
        """
        genes_list = list(genome.keys())
        if batches:
            genes_list = list(batches.keys())
        
        # creates list of potential positions to be swapped
        chromosome_elements = [i for i in range(len(chromosome_one))]

        attempts = 0
        chromosome_is_valid = False
        while chromosome_is_valid == False:
            if attempts > 1000:
                logger = logging.getLogger("MIDAS_logger")
                logger.error("Two Point Crossover has failed after 1,000 attempts. Consider relaxing the constraints on the input space.")
                return chromosome_one, chromosome_two
                # raise ValueError("Two Point Crossover has failed after 1,000 attempts. Consider relaxing the constraints on the input space.")
            
            # selects both position to be swapped
            crossover_position_1 = random.choice(chromosome_elements)
            crossover_position_2 = random.choice(chromosome_elements)
            antihang = 0
            while crossover_position_1 == crossover_position_2:
                crossover_position_1 = random.choice(chromosome_elements)
                crossover_position_2 = random.choice(chromosome_elements)
                antihang += 1
                if antihang > 1000:
                    raise ValueError("Two Point Crossover has failed to select distint locations for splitting after 1,000 attempts.")
            crossover_positions = sorted([crossover_position_1, crossover_position_2])

            child_one_seq_a = chromosome_one[:crossover_positions[0]]
            child_one_seq_b = chromosome_one[crossover_positions[0]:crossover_positions[1]]
            child_one_seq_c = chromosome_one[crossover_positions[1]:]

            child_two_seq_a = chromosome_two[:crossover_positions[0]]
            child_two_seq_b = chromosome_two[crossover_positions[0]:crossover_positions[1]]
            child_two_seq_c = chromosome_two[crossover_positions[1]:]

            # creates children with swapped genes
            child_one = child_one_seq_a + child_two_seq_b + child_one_seq_c
            child_two = child_two_seq_a + child_one_seq_b + child_two_seq_c
            
            attempts += 1
            # final check for adherence to input constraints
            if batches:
                if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_one) and \
                    optools.Gene_Validity_check.abortive_check(input_obj, genes_list,batches,core_parameters,child_two):
                    chromosome_is_valid = True
            else:
                if optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_one) and \
                    optools.Gene_Validity_check.abortive_check(input_obj, genes_list,genome,core_parameters,child_two):
                    chromosome_is_valid = True
            
        if batches: #reload fuel in 'None' locations and resolve conflicts.
            child_one = optools.Constrain_Input.EQ_reload_fuel(genome,core_parameters,child_one)
            child_two = optools.Constrain_Input.EQ_reload_fuel(genome,core_parameters,child_two)

        return child_one, child_two

    @staticmethod
    def check_intersection(list_one, list_two):
        """
        Counts the number of matches between two lists.
        Written by Brian Andersen. 11/24/2019
        """
        match_count = 0
        for i, j in zip(list_one, list_two):
            if i == j:
                match_count += 1
        return match_count
    
    @staticmethod
    def return_different_positions(list_one, list_two):
        """
        Returns the positions in the list where the two lists do not match.
        Written by Brian Andersen. 11/24/2019
        """
        diff_position_list = []
        position_count = 0
        for i, j in zip(list_one, list_two):
            if not i == j:
                diff_position_list.append(position_count)
            position_count += 1
        return diff_position_list
    
## Mutation types ##
    def mutate_by_gene(input_obj, chromosome):
        """
        Generates a new solution by randomly mutating a single gene.
        
        Updated by Nicholas Rollins. 09/27/2024
        """
        ## Initialize logging for the present file
        logger = logging.getLogger("MIDAS_logger")
        
        core_parameters = [input_obj.nrow, input_obj.ncol, input_obj.num_assemblies,
                            input_obj.symmetry, input_obj.calculation_type]
        
        if input_obj.calculation_type in ["eq_cycle"]:
            zone_chromosome = [loc[0] for loc in chromosome]
            child_zone_chromosome = deepcopy(zone_chromosome)
            old_soln = zone_chromosome
            new_soln = child_zone_chromosome
            all_gene_options = input_obj.batches
            all_genes_list = list(input_obj.batches.keys())
        else:
            child_chromosome = deepcopy(chromosome)
            old_soln = chromosome
            new_soln = child_chromosome
            all_gene_options = input_obj.genome
            all_genes_list = list(input_obj.genome.keys())

        num_mutations = 1 #!TODO: this was hardcoded to 1 in old MIDAS. Should probably be parameterized.
        chromosome_is_valid = False
        attempts = 0
        while not chromosome_is_valid:
            new_soln = deepcopy(old_soln) #in the case of abortion, start from scratch.
            while new_soln == old_soln:
                for i in range(num_mutations):
                    loc_to_mutate = random.randint(0, len(new_soln)-1) #choose a random gene
                    if input_obj.calculation_type == 'multi_cycle':
                        cycle_idx = int(np.floor(loc_to_mutate / 3))
                        section_idx = loc_to_mutate - cycle_idx * 3
                        print(f"Before Mutation of Cycle {cycle_idx} Section {section_idx} aka Loc {loc_to_mutate}: {new_soln[loc_to_mutate]}")
                        # Don't reshuffle the entire section! Just change ONE probability!
                        mutate_keys = list(new_soln[loc_to_mutate].keys())
                        for key in deepcopy(mutate_keys): # remove any keys that are empty
                            if len(list(new_soln[loc_to_mutate][key].keys())) == 0:
                                mutate_keys.remove(key)

                        mutate_key = random.choice(mutate_keys)

                        mutate_subkey = random.choice(list(new_soln[loc_to_mutate][mutate_key].keys()))

                        print(f"Mutating {mutate_key} and {mutate_subkey}")
                        new_soln[loc_to_mutate][mutate_key][mutate_subkey] = new_soln[loc_to_mutate][mutate_key][mutate_subkey] * (np.random.rand() * 2 + 0.1) # max. change is doubling the weight, min. change is making the weight 10% of the original weight

                        print(f"After mutation: {new_soln[loc_to_mutate]}")
                    else:
                        old_gene = new_soln[loc_to_mutate]
                        gene_options = optools.Gene_Validity_check.contraceptive_check(input_obj, all_genes_list, all_gene_options,
                                                                                        core_parameters, old_soln, [], loc_to_mutate)                    
                        new_gene = random.choice(gene_options)
                        if new_gene != old_gene:
                            if all_gene_options[new_gene]['map'][loc_to_mutate] == 1:
                                new_soln[loc_to_mutate] = new_gene
            chromosome_is_valid = optools.Gene_Validity_check.abortive_check(input_obj, all_genes_list,all_gene_options,\
                                                                            core_parameters,new_soln)
            if not chromosome_is_valid:
                attempts += 1
                if attempts > 100000:
                    logger.error("Mutate-by-Gene has failed after 100,000 attempts; the Individual will be restored. Consider relaxing the constraints on the input space.")
                    return chromosome

        if input_obj.calculation_type in ["eq_cycle"]:
            #recreate child_chromosome
            child_chromosome = []
            for i in range(len(new_soln)):
                if new_soln[i] == chromosome[i][0]:
                    child_chromosome.append(chromosome[i])
                else:
                    child_chromosome.append((new_soln[i],None))
            child_chromosome = optools.Solution.EQ_reload_fuel(input_obj.genome,core_parameters,child_chromosome)

        else:
            child_chromosome = new_soln

        return child_chromosome
    
    def mutate_by_scramble(input_obj, chromosome):
        """
        Generates a new solution by randomly mutating a single gene by scramble the location.
        Partially copied from mutate _by_gene
        Rev history: khnguy22 03/26
        """
        ## Initialize logging for the present file
        logger = logging.getLogger("MIDAS_logger")
        
        core_parameters = [input_obj.nrow, input_obj.ncol, input_obj.num_assemblies,
                            input_obj.symmetry, input_obj.calculation_type]
        
        if input_obj.calculation_type in ["eq_cycle"]:
            zone_chromosome = [loc[0] for loc in chromosome]
            child_zone_chromosome = deepcopy(zone_chromosome)
            old_soln = zone_chromosome
            new_soln = child_zone_chromosome
            all_gene_options = input_obj.batches
            all_genes_list = list(input_obj.batches.keys())
        else:
            child_chromosome = deepcopy(chromosome)
            old_soln = chromosome
            new_soln = child_chromosome
            all_gene_options = input_obj.genome
            all_genes_list = list(input_obj.genome.keys())

        num_mutations = 1 #!TODO: this was hardcoded to 1 in old MIDAS. Should probably be parameterized.
        chromosome_is_valid = False
        attempts = 0
        while not chromosome_is_valid:
            new_soln = deepcopy(old_soln) #in the case of abortion, start from scratch.
            while new_soln == old_soln:
                for i in range(num_mutations):
                    loc_to_mutate = random.randint(0, len(new_soln)-1) #choose a random gene
                    tail = new_soln[loc_to_mutate:]
                    random.shuffle(tail)
                    # Rebuild solution
                    new_soln = new_soln[:loc_to_mutate] + tail
            chromosome_is_valid = optools.Gene_Validity_check.abortive_check(input_obj, all_genes_list,all_gene_options,\
                                                                            core_parameters,new_soln)
            if not chromosome_is_valid:
                attempts += 1
                if attempts > 1000:
                    logger.error("Scramble mutatation has failed after 100,000 attempts; the Individual will be restored. Consider relaxing the constraints on the input space.")
                    return chromosome

        if input_obj.calculation_type in ["eq_cycle"]:
            #recreate child_chromosome
            child_chromosome = []
            for i in range(len(new_soln)):
                if new_soln[i] == chromosome[i][0]:
                    child_chromosome.append(chromosome[i])
                else:
                    child_chromosome.append((new_soln[i],None))
            child_chromosome = optools.Solution.EQ_reload_fuel(input_obj.genome,core_parameters,child_chromosome)

        else:
            child_chromosome = new_soln

        return child_chromosome

    def mutate_by_swap(input_obj,chromosome):
        """
        Generates a new solution by swapping two different genes (so long as they are both valid in their new locations).
        Most useful for highly-constrained situations, e.g. a loading pattern problem with a preset assembly inventory.
        Partially written from mutate_by_gene.
        
        C. King 2026-11-2
        """

        logger = logging.getLogger("MIDAS_logger")
        child_chromosome = deepcopy(chromosome)
        core_parameters = [input_obj.nrow, input_obj.ncol, input_obj.num_assemblies, input_obj.symmetry, input_obj.calculation_type]
        all_gene_options = input_obj.genome
        all_genes_list = list(input_obj.genome.keys())        

        num_mutations = 1 #!TODO: this was hardcoded to 1 in old MIDAS. Should probably be parameterized.
        chromosome_is_valid = False

        attempts = 0
        while not chromosome_is_valid:
            new_soln = deepcopy(child_chromosome) # reset solution in each attempt
            swapped_spots = [] # record the swapped locations
            for i in range(num_mutations): # Note: if you have multiple mutations, one mutation can undo the previous mutation.
                spot1 = random.randint(0, len(new_soln)-1)
                possible_swap_spots = [] # make a list of possible swap spots (both must be different genes and valid in their new locations)
                # Does not account for multiplicity / quantity constraint issues, but this is covered by the ending abortive check

                for i in range(len(new_soln)):
                    if new_soln[i] != new_soln[spot1] and i not in swapped_spots: # contraceptive check cannot be used, as in a set quantity situation, there will be no valid options since the chromosome is already filled with the exact amount needed
                        # don't double swap
                        if input_obj.genome[new_soln[spot1]]['map'][i] and input_obj.genome[new_soln[i]]['map'][spot1]: # are both genes valid in their new locations?
                            possible_swap_spots.append(i)

                no_valid_swaps = False
                if len(possible_swap_spots) == 0: # if swap spots are empty
                    no_valid_swaps = True
                    break # break out of loop and proceed to validator                
                spot2 = random.choice(possible_swap_spots)

                swapped_spots.append(spot1)
                swapped_spots.append(spot2)
                new_soln[spot1], new_soln[spot2] = deepcopy(new_soln[spot2]), deepcopy(new_soln[spot1])

                
            chromosome_is_valid = optools.Gene_Validity_check.abortive_check(input_obj, all_genes_list,all_gene_options,\
                                                                            core_parameters,new_soln)
            if not chromosome_is_valid or no_valid_swaps:
                attempts += 1
                if attempts > 100000:  # prevent infinite loop
                    logger.error("Swap mutation has failed after 100,000 attempts; the Individual will be restored. Consider relaxing the constraints on the input space.")
                    return chromosome

        child_chromosome = new_soln # if mutations succeed, return the new solution
        return child_chromosome




    def linear_update(initial_rate, final_rate, current_generation, initial_generation, num_generations): #!TODO: this method doesn't account for restarts, which is likely to result in unintended extrapolation (current_generation > num_generations)
        """
        linearly updates the mutation rate at a given generation
        
        written by Jake Mikouchi. 12/21/2024
        updated by Nicholas Rollins. 05/08/2025
        """
        curr_rate = initial_rate + ((final_rate - initial_rate) / (num_generations - initial_generation)) * current_generation

        return curr_rate
    
    def Determine_Elites(elites_requested, population_size, pop_list):
        """
        Determines the best solutions (elites) of the previous generation and stores them
        The elites are used to ensure that "good genes" are maintained in the population

        written by Jake Mikouchi 12/31/24 
        """
        # Calculate number of elites (requested as either a quantity or percent of the population)
        if elites_requested < 1.0:
            Num_Elites = round(elites_requested * population_size)
        elif elites_requested >= 1.0:
            Num_Elites = int(elites_requested)

        # Save the most fit individuals as Elites
        Elites = []
        if Num_Elites > 0:
            pop_list.sort(key=lambda x: x.fitness_value, reverse=True)
            for soln in pop_list:
                if soln.chromosome not in Elites:
                    Elites.append(soln.chromosome)
                if len(Elites) >= Num_Elites:
                    break

        return Elites


class GA_selection():
    """
    #!TODO: write docstring.
    
    Written by Nicholas Rollins. 10/08/2024
    """
    def roulette(pop_list, desired_pop_size):
        """
        Performs a roulette selection of the solutions. Can be used for determining
        solution front or parents for the next generation or whatever.
        
        Updated by Nicholas Rollins. 10/08/2024
        """
        unused_solutions = deepcopy(pop_list)
        winners = []
        for i in range(desired_pop_size):
            probability_sum = 0
            selection_probability = {}
            selection_probability['low_bound'] = []
            selection_probability['up_bound']  = []
            
            # the probability of selecting an individual is weighted by its fitness #!TODO: is there an input parameter that's supposed to toggle this?
            shift_fitness_scale = min([soln.fitness_value for soln in unused_solutions]) #shift fitness values to start at zero (this corrects for negative fitness values)
            for solution in unused_solutions:
                selection_probability['low_bound'].append(probability_sum)
                probability_sum += (solution.fitness_value - shift_fitness_scale)
                selection_probability['up_bound'].append(probability_sum)

            value = random.random()
            value = value*probability_sum
            for j, solution in enumerate(unused_solutions):
                if selection_probability['low_bound'][j] <= value <= selection_probability['up_bound'][j]:
                    winners.append(solution.chromosome)
                    unused_solutions.remove(solution)

            # if we run out of parents, continue from a fresh list
            if not unused_solutions:
                unused_solutions = deepcopy(pop_list)
        
        return winners
    
    def tournament(pop_list, desired_pop_size):
        """
        Performs a tournament selection of the solutions. Each tournament selects up to half of the 
        list as winners. If additional solutions are needed, a second tournament is held with the losers
        from the first tournament.
        
        Parameters:
            pop_list: list
                The solutions that will compete in the tournament
            desired_pop_size: int
                The number of solutions chosen at the end of the tournament.

        Written by Brian Andersen. 1/9/2020
        Updated by Nicholas Rollins. 10/08/2024
        """
        unused_solutions = pop_list[:]
        used_solutions = []
        winners = []
        for i in range(desired_pop_size):
            one = random.choice(unused_solutions)
            two = random.choice(unused_solutions)
            antihang = 0
            while one == two:
                two = random.choice(unused_solutions)
                antihang += 1 
                if antihang > 1000: 
                    break
            if one.fitness_value > two.fitness_value:
                winners.append(one.chromosome)
                used_solutions.append(two)
                unused_solutions.remove(one)
            else:
                winners.append(two.chromosome)
                used_solutions.append(one)
                unused_solutions.remove(two)

            if len(unused_solutions) < 2:
                if len(used_solutions) > 2:
                    unused_solutions = used_solutions
                    used_solutions = []
                else:
                    unused_solutions = deepcopy(pop_list)
                    used_solutions = []

        return winners
    
    def ktournament(pop_list, desired_pop_size, method):
        """
        k-way tournament selection
        places k random solutions in a tournament. The solution with the highest fitness is added to the winners.
        The tournament size can be anything as long as its < len(pop_list)
        Jake Mikouchi 12/27/24
        """
        kway = method['k']
        unused_solutions = deepcopy(pop_list)
        used_solutions = []
        winners = []

        for i in range(desired_pop_size):
            ksols = random.choices(unused_solutions, k=kway)
            ksolsfit = [i.fitness_value for i in ksols]

            winners.append(ksols[ksolsfit.index(max(ksolsfit))].chromosome)
            unused_solutions.remove(ksols[ksolsfit.index(max(ksolsfit))])
            used_solutions.append(ksols[ksolsfit.index(max(ksolsfit))])

            if len(unused_solutions) < 2:
                if len(winners) > 2:
                    unused_solutions = used_solutions
                    used_solutions = []
                else:
                    unused_solutions = deepcopy(pop_list)
                    used_solutions = []

        return winners
    
    
    def truncation(pop_list, desired_pop_size):
        """
        Truncation Selection
        orders the population list by fitness in descending order. The top performers are then chosen as the winner.
        This method is rarely used due to the lack of randomness, and because of this it tends to perform worse than other selection methods.
        Truncation selection is sometimes refered to as "elitism selection"
        Jake Mikouchi 5/10/24
        """
        unused_solutions = deepcopy(pop_list)
        winners = []
        unused_solutions_fitness = [i.fitness_value for i in unused_solutions]

        for i in range(0, len(unused_solutions_fitness)):
            for j in range(i+1, len(unused_solutions_fitness)):
                if unused_solutions_fitness[i] <= unused_solutions_fitness[j]:
                    unused_solutions_fitness[i], unused_solutions_fitness[j] = unused_solutions_fitness[j],unused_solutions_fitness[i]
                    unused_solutions[i], unused_solutions[j] = unused_solutions[j],unused_solutions[i]

        for i in unused_solutions:
            if i.chromosome not in winners:
                winners.append(i.chromosome)
            if len(winners) >= desired_pop_size:
                break
        return winners
    
    def sus(pop_list, desired_pop_size):
        """
        stochastic universal sampling (SUS)
        SUS uses a single random value to sample all of the solutions by choosing them at evenly spaced intervals.
        Jake Mikouchi 5/10/24
        """
        unused_solutions = pop_list[:]
        winners = []

        # orders all solutions in by fitness
        unused_solutions_fitness = [i.fitness_value for i in unused_solutions]
        for i in range(0, len(unused_solutions_fitness)):
            for j in range(i+1, len(unused_solutions_fitness)):
                if unused_solutions_fitness[i] <= unused_solutions_fitness[j]:
                    unused_solutions_fitness[i], unused_solutions_fitness[j] = unused_solutions_fitness[j],unused_solutions_fitness[i]
                    unused_solutions[i], unused_solutions[j] = unused_solutions[j],unused_solutions[i]

        while len(winners) < desired_pop_size:
            # calculates average fitness of all solutions
            average_unused_solutions_fitness = sum(unused_solutions_fitness) / len(unused_solutions_fitness)
            # calculates alpha and delta parameters
            alpha = random.uniform(0,1)
            delta = average_unused_solutions_fitness * alpha
            Sum = unused_solutions_fitness[0]

            for i in range(len(unused_solutions)):
                if delta < Sum:
                    winners.append(unused_solutions[i].chromosome)
                    unused_solutions.remove(unused_solutions[i])
                    unused_solutions_fitness.remove(unused_solutions_fitness[i])
                    delta = delta + average_unused_solutions_fitness
                    break

                else: 
                    Sum += unused_solutions_fitness[i]
                

            if len(unused_solutions) < 2: 
                winners.append(unused_solutions[-1].chromosome)
                unused_solutions.remove(unused_solutions[-1])
                unused_solutions_fitness.remove(unused_solutions_fitness[-1])
                delta = delta + average_unused_solutions_fitness

        return winners

    def random(pop_list, desired_pop_size):
        """
        Randomly selects the next set of parents
        Written by Jake Mikouchi 12/27/24
        """

        unused_solutions = deepcopy(pop_list)
        winners = []
        for i in range(desired_pop_size):
            random_index = random.randint(0, len(unused_solutions)-1)
            winners.append(unused_solutions[random_index].chromosome)
            unused_solutions.pop(random_index)

        return winners
