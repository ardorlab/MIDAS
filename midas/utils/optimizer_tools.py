## Import Block ##
import math
import random
import logging
import numpy as np
from copy import deepcopy
import csv
import matplotlib.pyplot as plt
import os
from midas.utils.problem_preparation import LWR_Core_Shapes
import midas_data
"""
These are generic optimizer classes that are shared by all algorithms. #!TODO: can this be solved with the super().__init__ method?
"""
from pathlib import Path

## Initialize logging for the present file
logger = logging.getLogger("MIDAS_logger")

## Classes ##
class Population():
    """
    Container to hold the population of optimizer solutions.
    
    Updated by Nicholas Rollins. 09/24/2024
    """
    def __init__(self, pop_size, number_genes):
        if pop_size == 'calculate_from_genes':
            self.size = self.calculate_size(number_genes)
        else:
            self.size = pop_size
        
        self.current = []
        self.archive = {'solutions':[], 'fitnesses':[], 'parameters':[]}

    def calculate_size(self, number_genes):
        """
        Calculates the population size based on total number genes.
        """
        return int(10*math.sqrt(number_genes))


class Generation(): #!TODO: an object for holding two integers is silly; fold this into Population?
    """
    Container for tracking generation number of the optimizer.
    
    Updated by Nicholas Rollins. 09/24/2024
    """
    def __init__(self, num_gens, number_changes):
        if num_gens == 'calculate_from_genes':
            self.total = self.calculate_total_generations(number_changes)
        else:
            self.total = num_gens
        
        self.current = 0 # dynamically tracks the iteration number of the optimizer
        self.initial = 0 # stores the starting generation number in the case of a restarted calculation

    def calculate_total_generations(self, number_changes):
        """
        Calculates the total number of generations in an optimization
        based on the number of changes.
        """
        return int(5*math.sqrt(number_changes))


class Solution():
    """
    This is the generic solution class to represent solutions in the optimization.
    "generate_initial" is the filtering function allowing for multiple generation approaches
    to be taken, based on the calculation type.

    Parameters: None

    Written by Brian Andersen. 1/7/2019
    Updated by Nicholas Rollins. 09/11/2024
    """
    def __init__(self,input_data, name=None):
        self.name = name
        self.parameters = {}
        self.chromosome = []
        self.fitness_value = float("NaN")
        self.input = input_data
    
    def generate_initial(self,calc_type,LWR_core_parameters,genome,batches=None):
        """
        Generates the initial solutions to the optimization problem by
          randomly generating a new chromosome.

        Parameters: 
            genome: Dictionary
                The genome portion of the dictionary settings file. 

        Written by Nicholas Rollins. 10/11/2024
        """
        if calc_type == 'single_cycle':
            return self.LP_chromosome(genome, LWR_core_parameters)
        elif calc_type == 'multi_cycle':
            return self.MC_chromosome(genome, LWR_core_parameters)
        elif calc_type == 'eq_cycle':
            return self.EQ_chromosome(genome, batches, LWR_core_parameters)
        elif calc_type == 'lattice_physics':
            return self.lat_chromosome(genome,LWR_core_parameters)
        else:
            raise ValueError("Calculation Type not recognized; potential solution not generated.")
    
    def LP_chromosome(self,genome,LWR_core_parameters):
        genes_list = list(genome.keys())
        chromosome_length = []
        for gene in genes_list:
            chromosome_length.append(len(genome[gene]['map']))
       
        # load multiplicity
        multidict = LWR_Core_Shapes.get_symmetry_multiplicity(LWR_core_parameters[0],LWR_core_parameters[1],LWR_core_parameters[2],LWR_core_parameters[3])
        
 
        chromosome_is_valid = False
        attempts = 0
        while not chromosome_is_valid:
            chromosome = [None] * max(chromosome_length) # initialize chromosome with enough spaces

            # pre-fill the chromosome with the assemblies that have meet_target constraints to prevent antihang
            genes_with_specific_quantity = [] # list of all genes that have a meet_target constraint
            unfilled_locs = list(range(max(chromosome_length))) # unfilled locations for this round
            for gene in genome:
                if genome[gene]['constraint'] is not None: # prevent referencing a non-existant type key. Constraint is None by default
                    if genome[gene]['constraint']['type'] == 'meet_target':
                        genes_with_specific_quantity.append([gene,deepcopy(genome[gene]['constraint']['value']),deepcopy(genome[gene]['map'])]) # easier to process if taken as a list
            
            specific_quantity_load_passed = True # flag for when too much of an assembly is placed
            while len(genes_with_specific_quantity) > 0: # repeat until all required assemblies added
                gene = random.choice(genes_with_specific_quantity) # don't add all of one batch at once, otherwise this reduces the options avaialble too fast
                # list of all valid locations for this assembly: map minus locations that already have n assembly
                possible_locs = unfilled_locs.copy() # copy
            
                for i in possible_locs.copy(): # step through each index of the unfilled map (not the initial map)
                    if not gene[2][i] or (multidict[i] % 4 != 0 and gene[1] % 4 == 0): # check if this is a valid map location - filled locations have already been removed in the previous loop
                        # the last and statement removes a possible location if it is an odd multiplicity spot and the assembly does not have an odd quantity
                        possible_locs.remove(i)
                # print("Final possible locations:",possible_locs,"for gene",gene[0])
           
                place_index = random.choice(possible_locs)
                chromosome[place_index] = gene[0] # add the gene to a randomly selected valid location
                gene[1] -= multidict[place_index] # remove the corresponding count from the value
                unfilled_locs.remove(place_index) # mark as filled
                # print("Genes w/ specific quantity:",genes_with_specific_quantity)
                # print("Placing at position:",place_index)
                # if enough of a gene has been placed, remove it from the options
                if gene[1] == 0:
                    genes_with_specific_quantity.remove(gene)
                elif gene[1] < 0: # if too much of the assembly has been placed, the random selection has not picked the right random locations to account for the multiplicty. Try again
                    # print("Too much of assembly",gene[0],"placed. Retrying.")
                    specific_quantity_load_passed = False
                    break

            # print("do")
            if specific_quantity_load_passed:
                # print("Remaining locations to be filled:",unfilled_locs)
                # print("pre-filled chromosome with meet_target:",chromosome)
                for i in unfilled_locs: # fill remaining locations
                    gene_options = Gene_Validity_check.contraceptive_check(self.input, genes_list, genome, LWR_core_parameters,
                                                                                            [], chromosome, i)
                    # print("Position to fill:",i,"with the following options:",gene_options)
                    # print(genes_list)
                    if gene_options is not None:
                        invalid = True
                        antihang = 0
                        while invalid:
                            antihang += 1
                            if antihang > 1000:
                                # print("antihang trigger")
                                raise ValueError("Random solution generation failed after 1000 attempts. Check the variables maps and constraints.")
                            gene = random.choice(gene_options)
                            # print("Attempt to fill with",gene)
                            if genome[gene]['map'][i]: #check that the selected gene option is viable at this location.
                                chromosome[i] = gene
                                invalid = False
                                # print("Filled position",i,"with gene",gene)
                            else: # if this gene is not valid for this location, remove it from the options and retry
                                # print("Gene {gene} is not valid for position {i}, removing it")
                                gene_options.remove(gene)
                    else:
                        antihang += 1 # now that the choromosome is initialized with Nones, it can pass if there are no gene options. Ensure this doesn't occur
            
           #  print("final chromosome:",chromosome)
            if len(chromosome) >= max(chromosome_length) and None not in chromosome:
                chromosome_is_valid = True
            attempts += 1
            if attempts > 10000:
                raise ValueError("Random chromosome generation has failed after 10,000 attempts. Is the input space over-constrained?")
            
        return chromosome
    
    def EQ_chromosome(self,genome,batches,LWR_core_parameters):
        """
        Encodes the shuffling scheme as a chromosome for Equilibrium cycle 
        calculations. Each entry is a tuple containing the batch name loaded in 
        that location, and either the name of the fuel assembly type (if fresh fuel)
        or the index in the chromosome of the shuffling source for the fuel assembly
        (if reloaded fuel).
        
        chromosome: list, e.g. [('batch_0','FAtype_1'),('batch_1',0)]
        
        Written by Nicholas Rollins. 10/14/2024
        """
        batches_list = list(batches.keys())
        chromosome_length = []
        for batch in batches_list:
            chromosome_length.append(len(batches[batch]['map']))
        
    ## Randomly generate zoning map.
        chromosome_is_valid = False
        attempts = 0
        while not chromosome_is_valid:
            zone_chromosome = [None]*max(chromosome_length) #zone map only, not encoded.
            chromosome_randindex = list(range(max(chromosome_length)))
            random.shuffle(chromosome_randindex)
            for i in chromosome_randindex:
                batch_options = Gene_Validity_check.contraceptive_check(self.input, batches_list, batches, LWR_core_parameters,
                                                                                        [], zone_chromosome, i)
                if not batch_options:
                    break

                valid = False
                while not valid:
                    batch = random.choice(batch_options)
                    if batches[batch]['map'][i]: #check that the selected gene option is viable at this location.
                        zone_chromosome[i] = batch
                        valid = True
                    else:
                        batch_options.remove(batch)
            if None not in zone_chromosome:
                chromosome_is_valid = Gene_Validity_check.abortive_check(self.input,batches_list, batches, LWR_core_parameters, zone_chromosome)
            attempts += 1
            if attempts > 10000:
                raise ValueError("Random chromosome generation has failed after 10,000 attempts. Is the input space over-constrained?")
        
    ## Assemble list of gene options for each batch.
        gene_options_dict = {}
        gene_options_dict[0] = list(genome.keys()) #list of fresh fuel options for batch 0
        for i in range(len(zone_chromosome)):
            batch_num = int(str(zone_chromosome[i]).replace(' ','_').split('_')[-1])
            # add loc as viable option for reloading for a subsequent batch.
            if batch_num+1 not in gene_options_dict:
                gene_options_dict[batch_num+1] = [i]
            else:
                gene_options_dict[batch_num+1].append(i)
        
    ## Randomly load fuel into shuffling scheme.
        chromosome = []
        for i in range(len(zone_chromosome)):
            chromosome.append((zone_chromosome[i],None))
        chromosome =Solution.EQ_reload_fuel(genome,LWR_core_parameters,chromosome)
        
        return chromosome

    def MC_chromosome(self,genome,LWR_core_parameters):
        """
        Generates an initial solution for a multi-cycle problem.
        A multi-cycle problem contains a series of weights/probabilities for determining which assembly to use. 
        The chromosome has a series of n_cycles x n_section lists with the weights used for each section.
        """
        # initialize chromosome
        chromosome = []
        for i in range(self.input.num_cycles):
            chromosome.append([[],[],[]])
        assembly_list = list(genome.keys())
        # Make a dictionary of weights for each position in the chromosome
        for cycle_idx in range(len(chromosome)):
            # temporary: we give more weight to fresh assemblies in Section 1. can be adjusted as needed
            for section_idx in range(len(chromosome[cycle_idx])):
                weight_dict = {} # initialize
                weight_dict["burns"] = {0: round(3 - section_idx + np.random.rand(),3), 1: round(section_idx + np.random.rand()*3,3), 2: round(section_idx + np.random.rand()*4.5,3)} # will you use a fresh assembly, a once-burnt assembly, or a twice-burnt assembly?
                # temp: Section 1 will favor fresh FAs, Section 3 will favor twice-burnt FAs
                weight_dict["prev_sections"] = {1: round((self.input.num_cycles - cycle_idx)/2 + np.random.rand(),3), 2: round(cycle_idx + np.random.rand(),3), 3: round(cycle_idx + np.random.rand()*1.67,3)} # from which section will you prefer to pull from? temp: later cycles will want to pull from section 1
                weight_dict["prev_cycles"] = {} # probably won't be used too much, but you could use bias towards assemblies from a certain previous cycle
                for i in range(cycle_idx):
                    weight_dict["prev_cycles"][i] = 0.25 # let's just keep them all equal for now. Note that I'm using the cycle ID + 1 (e.g. starting from Cycle 1)

                weight_dict["fa_type"] = {}
                for assembly in assembly_list:
                    weight_dict["fa_type"][assembly] = round(np.random.rand(),3)
                chromosome[cycle_idx][section_idx] = weight_dict        
        
        print("Multicycle chromosome:",chromosome)
        return chromosome

    def lat_chromosome(self,genome,core_parameters):
        
        """
        Generates an initial solution for the rod configuration for a lattice physics calculation.
        
        Written by Nicholas Rollins. 03/10/2025
        """
        symmetry = core_parameters[3]
        
        genes_list = list(genome.keys())
        chromosome_length = []
        for gene in genes_list:
            chromosome_length.append(len(genome[gene]['map']))
        
        chromosome_is_valid = False
        attempts = 0
        while not chromosome_is_valid:
            attempts += 1
            if attempts > 10000:
                raise ValueError("Random solution generation has failed after 10,000 attempts. Consider checking the variables maps and constraints.")

            chromosome = [None]*max(chromosome_length)
            #randomize the order by which locations are sampled to avoid bias
            randindexlist = [x for x in range(max(chromosome_length))]
            random.shuffle(randindexlist)
            for i in randindexlist:
                    gene_options = Gene_Validity_check.contraceptive_check(self.input, genes_list, genome, symmetry,
                                                                                        [], chromosome, i)
                    invalid = True
                    while invalid:
                        try:
                            gene = random.choice(gene_options)
                        except IndexError:
                            raise IndexError("Random solution generation failed after 1000 attempts. Check the variables maps and constraints.")
                        if genome[gene]['map'][i] == 1: #check that the selected gene option is viable at this location.
                            chromosome[i] = gene
                            invalid = False
                        else:
                            gene_options.remove(gene)
                            
            if Gene_Validity_check.abortive_check(self.input,genes_list,genome,core_parameters,chromosome):
                chromosome_is_valid = True
        
        return chromosome

    def generate_cycle_history(self,genome,LWR_core_parameters):
        """
        Generates a multi-cycle history based on the weights of the solution.
        """
        # count the number of assemblies in each region - remembering multiplicity!
        multidict = LWR_Core_Shapes.get_symmetry_multiplicity(LWR_core_parameters[0],LWR_core_parameters[1],LWR_core_parameters[2],LWR_core_parameters[3])

        section_amts = [] # build an array of the amounts of assemblies per region for validation purposes
        for section in range(1,4):
            section_amts.append(LWR_Core_Shapes.count_in_LP(multidict,LP_map(self.input,section))[1]) # get count of '1s' in the whole map (Accounting for multiplicty)

        cycle_history_is_valid = False
        attempts = 0
        while not cycle_history_is_valid:
            cycle_history_is_valid = True # set it to false at the validation checks if there's an issue

            cycle_history = []
            for i in range(self.input.num_cycles):
                cycle_history.append([[],[],[]]) # initialize for three sections for n cycles

            # Same process for each cycle. Nothing unique for the first cycle now!
            batch_id = 1
            past_batches = [] # initialize a list of the batches that are still in play with their their various properties for selection
            for cycle_idx in range(self.input.num_cycles):
                new_batches_in_cycle = []
                for section_idx in range(3):
                    counter = 0
                    antihang = 0
                    while counter < section_amts[section_idx]:
                        # fresh assemblies is a bit of different process from the burnt assemblies, so we have a split here!
                        # Roll for assembly type
                        roll_burns = {0:self.chromosome[cycle_idx][section_idx]["burns"][0]} # fresh assembly is always an option!
                        possible_options = deepcopy(past_batches)                        

                        if len(possible_options) != 0: # of course, if there's no past batches at all, there's no point in seeing how many have a certain burnup amount
                            for option in deepcopy(possible_options): # check for burn counts and build roll_burns
                                # when a batch is reused, the current cycle gets appended onto prev_cycles. In subsequent loops in the same cycle, we want to make sure to not use it again.
                                if option['prev_cycles'][-1] == cycle_idx:
                                    possible_options.remove(option)
                                elif option['num'] > (section_amts[section_idx] - counter): # remove any previous batches from consideration if they are larger than the remaining available space in the section
                                    possible_options.remove(option)
                                elif option['num'] % 4 != 0 and (section_idx+1) not in option['prev_sections']:
                                    # So, here's the issue with multiplicity. There is one spot in the quarter-core that has a multiplicty of 1 (the specific section this is in depends on the selected loading streatgy)
                                    # If an assembly is placed here, then when the batch is moved to a new section that DOESN'T have this odd multiplicity, it is impossible to make a loading pattern that works due to this constraint
                                    # thus, any batch with, say, 5 assemblies, cannot be reused in a section that does not have an odd number of assemblies in it. Therefore, these batches can either not be reused in a different section. I suppose the alternative is removing one assembly from it, which is an option. TODO: try that?
                                    possible_options.remove(option)
                                else: # if a batch is not removed for any of the above reasons, we can update roll_burns accordingly to obtain our options for this cycle
                                    if len(option['prev_cycles']) == 1 and 1 not in roll_burns.keys():
                                        roll_burns[1] = self.chromosome[cycle_idx][section_idx]["burns"][1]
                                    if len(option['prev_cycles']) == 2 and 2 not in roll_burns.keys():
                                        roll_burns[2] = self.chromosome[cycle_idx][section_idx]["burns"][2]
                                    # don't break the loop after finishing all the keys because we need to remove all the options that don't work

                        result_burns = roll_result(roll_burns)
                        
                        if result_burns == 0: # fresh assembly
                            new_batch = {}
                            
                            # there is no previous section / cycle, so we switch right to picking an assembly type!
                            new_batch['fa_type'] = roll_result(self.chromosome[cycle_idx][section_idx]["fa_type"]) # it can be any assembly type!
                            new_batch['id'] = batch_id # this way, we can have multiple batches with the same assembly type in the same section!
                            new_batch['prev_cycles'] = [cycle_idx] # cycles this was used in
                            new_batch['prev_sections'] = [section_idx+1]
                            new_batch['name'] = f"Batch-{batch_id}-{new_batch['fa_type']}"

                            if section_amts[section_idx] - counter < 6: # If there are five or less assemblies remaining, add the reaminder
                                new_batch['num'] = section_amts[section_idx] - counter
                            else: # otherwise, add in multiples of four
                                new_batch['num'] = random.randint(1, np.floor((section_amts[section_idx] - counter)/4)) * 4 # TODO: HARDCODED FOR QUARTER SYMMETRY (multiple of four) - implement octagonal symmetry?
                            # if this section hass an odd number of assemblies, the first batch should include this odd amount
                            # this way, the odd amount can be at any size of assembly rather than always being a batch of 5 or 1
                            if counter == 0: # check if this is the first batch added
                                if section_amts[section - 1] % 4 != 0:
                                    new_batch['num'] += section_amts[section_idx] % 4 # add the odd-sized batch for multiplicity reasons

                            counter += new_batch['num']
                            cycle_history[cycle_idx][section_idx].append(new_batch) 
                            new_batches_in_cycle.append(new_batch)
                            # print("Generated fresh assembly:",new_batch)
                            batch_id += 1 # increment batch ID
                        else: # burnt assemblies (result_burns = 1 or 2) 
                            # print("Possible options (all previous batches):",possible_options) 
                            # drop all the ones that do not have the requested number of burns
                            roll_sections = {}
                            for option in deepcopy(possible_options):
                                if len(option['prev_cycles']) != result_burns: # this would also mean that anything that's been burnt more than three times will be automatically accounted for
                                    possible_options.remove(option)
                                else: # do the roll preparation for the second sort (section) for all the batches that aren't removed
                                    if option['prev_sections'][-1] not in roll_sections.keys(): # check most recent sections and add the corresponding weight if its found
                                        roll_sections[option['prev_sections'][-1]] = self.chromosome[cycle_idx][section_idx]['prev_sections'][option['prev_sections'][-1]]
                                # at the end, if (for example) none of the most recent sections are section 2, section 2 is never added to roll_sections and so won't be selected
                            # print("Possible options (non-matching burn counts removed):",possible_options)
                            # pick a section
                            result_section = roll_result(roll_sections)
                            # drop all the ones that don't match the requested section
                            # also, prep for the assembly roll at the same time! Get the pattern?
                            roll_assembly = {}
                            for option in deepcopy(possible_options):
                                if option['prev_sections'][-1] != result_section:
                                    possible_options.remove(option)
                                else:
                                    if option['fa_type'] not in roll_assembly.keys():
                                        roll_assembly[option['fa_type']] = self.chromosome[cycle_idx][section_idx]['fa_type'][option['fa_type']]
                            # print("Possible options (nonmatching sections removed):",possible_options)
                            result_assembly = roll_result(roll_assembly)
                        
                            # drop all the ones that don't match the requested assembly
                            roll_cycles = {}
                            for option in deepcopy(possible_options):
                                if option['fa_type'] != result_assembly:
                                    possible_options.remove(option)
                                else:
                                    if option['prev_cycles'][-1] not in roll_cycles.keys():
                                        roll_cycles[option['prev_cycles'][-1]] = self.chromosome[cycle_idx][section_idx]['prev_cycles'][option['prev_cycles'][-1]]

                            # print("Possible options (nonmatching assemblies removed):",possible_options)
                            result_cycle = roll_result(roll_cycles)

                            # drop all the ones that don't match the requested cycle
                            for option in deepcopy(possible_options):
                                if option['prev_cycles'][-1] != result_cycle:
                                    possible_options.remove(option)

                            # Might consider removing the cycle requirement. It seems a bit pointless
                            # print("Possible options (nonmatching cycles removed):",possible_options)

                            # if at the end there's still multiple options, just pick one randomly (ha!)
                            batch_choice_idx = past_batches.index(random.choice(possible_options))
                            # we want to modify the item in past_batches and update it! So we must identify where it is in past_batches and update it from there
                            
                            reused_batch = past_batches[batch_choice_idx]
                            # print("Reusing this batch:",reused_batch)
                            reused_batch['prev_cycles'].append(cycle_idx)
                            reused_batch['prev_sections'].append(section_idx+1)
                            cycle_history[cycle_idx][section_idx].append(reused_batch)
                            # print("Updated reused batch:",past_batches[batch_choice_idx])
                            counter += reused_batch['num']
                        antihang += 1
                        if antihang > 10000:
                            raise Exception("Antihang hit, break!")
                # append all NEW batches for the cycle. Do NOT duplicate the batches reused in the cycle
                past_batches = past_batches + new_batches_in_cycle

            # print("Cycle history attempt:",cycle_history)

            # append batch names
            # we could use the actual batch objects but this just looks nicer
            all_the_batches = []
            for cyc in cycle_history:
                for sec in cyc:
                    for batch in sec:
                        all_the_batches.append(batch['name'])
            # print("all the batches",all_the_batches)
            # verify that no batch is burnt more than once
            for b_verify in all_the_batches:
                if all_the_batches.count(b_verify) > 3:
                    print(f"Validity Check Failed: Batch {b_verify} is used {all_the_batches.count(b_verify)} times, which is greater than the maximum allowable amount of 3. Retrying.")
                    cycle_history_is_valid = False

            for cycle in cycle_history:
                cycle_counter = 0
                for section_idx in range(0,3):
                    section_counter = 0 
                    for batch in cycle[section_idx]:
                        section_counter += batch['num']
                        cycle_counter += batch['num']
                    if section_counter != section_amts[section_idx]: # check that all region-specific numbers add up
                        cycle_history_is_valid = False
                        
                        print(f"Validity Check Failed: number of assemblies in section {section_idx+1} does not add up! There are {section_counter} assemblies when there should be {section_amts[section_idx]} assemblies! Retrying.")
                        raise Exception("dead")
                if cycle_counter != LWR_core_parameters[2]: # check that the number of assemblies in each cycle matches the number of FA assemblies
                    cycle_history_is_valid = False
                    # print("Number of FAs:",LWR_core_parameters[2],"Number in Chromosome:",cycle_counter)
                    print(f"Validity Check Failed: number of assemblies in the whole core does not add up! There are {cycle_counter} assemblies when there should be {LWR_core_parameters[2]}! Retrying.")
                    break
            
            attempts += 1 # antihang
            if attempts > 10000:
                raise ValueError("Random solution generation has failed after 10,000 attempts. Consider checking the assembly maps and constraints.")

        print("Validation checks passed, final cycle history:",cycle_history)


        return cycle_history

    def single_cycle_from_multicycle(self,cycle_history,cycle_num,cycle_input):
        """
        Creates an initial loading pattern for a given cycle from the multicycle chromosome.

        INPUT:
        self (MUTLI-CYCLE SOLUTION!)
        cycle_num (int)
        cycle_input (the SINGLE-CYCLE INPUT OBJECT - only the SINGLE-CYCLE solution is directly modified)    
        """

        multdict = LWR_Core_Shapes.get_symmetry_multiplicity(cycle_input.nrow,cycle_input.ncol,cycle_input.num_assemblies,cycle_input.symmetry)

        # Extract the current cycle in question
        current_cycle = deepcopy(cycle_history[cycle_num])

        # genome is a dictionary of assemblies for the current cycle
        # prepare it using the batches in the current cycle
        cycle_genome = {} # for assembly parameters
        
        # print("Assembly options before:",self.input.fa_options['fuel'])
            
        for section_idx in range(0,3): # step through each section in the given cycle and add it to the genome
            # print("Adding the batches for section",section_idx+1,"into the calculation")
            for batch in current_cycle[section_idx]:
                # prepare a dictionary entry for that
                if batch['prev_cycles'][0] == cycle_num: # The first entry in prev_cycles is fresh. In this case, we only need to write to genome
                    # always print the section number
                    new_batch_name = f"{batch['name']}-CYC{cycle_num+1}-SEC{section_idx+1}"
                    batch_dict = {'section':(section_idx+1),'constraint':{'type': 'meet_target', 'value': batch['num']}}
                    cycle_genome[new_batch_name] = batch_dict # add entry to genome
                    cycle_input.fa_options['fuel'][new_batch_name] = self.input.fa_options['fuel'][batch['fa_type']] # copy the params for this fuel type
                else: # burnt fuel load - need to write to FA_options and genome
                    assembly_to_find = f"{batch['name']}-CYC{batch['prev_cycles'][0]+1}-SEC{batch['prev_sections'][0]}" # search for this name in the output files

                    # print("assembly to find",assembly_to_find)

                    # We already know the first cycle and section this batch was used in from the name
                    # Grab the corresponding best_solution_chromosome.csv
                    # print("cwd",os.getcwd())
                    most_recent_cycle_path = Path(os.getcwd() + f"/cycle_{batch['prev_cycles'][0]+1}/best_solution_chromosome.csv") # default most recent is the first cycle
                    # remember multiplicities! if the batch goes into a section with multiplictiy 1, then it can only be used once??

                    # Find if this is a twice-burnt assembly (and in which cycle/section it was previously used)
                    for cycle_idx in range(batch['prev_cycles'][0] + 1,cycle_num): # search in the cycles between the first cycle and the current one (exclusive)
                        for section in cycle_history[cycle_idx]:
                            if batch in section:
                                # print(f"Batch has been found in section of cycle {cycle_idx+1}. This is a twice-burnt assembly.")
                                most_recent_cycle_path = Path(os.getcwd() + f"/cycle_{cycle_idx+1}/best_solution_chromosome.csv")
                                continue # past location identified, proceed
                                # if batch is not in any of these previous cycles, it has only been burnt once

                    with open(most_recent_cycle_path, 'r') as csvfile:
                        most_recent_cycle = csvfile.readline() # grab the first line (which is the chromosome)
                    most_recent_cycle = most_recent_cycle.replace("\n","").split(",") # split into a list to retrieve the actual choromosome (and get rid of the newline at the end)
                     
                    # print("most recent cycle",most_recent_cycle)
                    for assembly_idx in range(0,len(most_recent_cycle)):
                        if assembly_to_find in most_recent_cycle[assembly_idx]: # use "in" since twice-burnt assemblies will have their location ID at the end, so assembly_to_find won't match exactly
                            burnt_batch_name = f"{most_recent_cycle[assembly_idx]}_{assembly_idx}-CYC{cycle_num+1}-SEC{section_idx+1}" # append the index to the name of the batch (which can include previous location history)
                            # the current cycle number is also tacked on so that the chromosome name itself can serve as a history tracker for both the first and second burns
                            batch_dict = {'section':(section_idx+1),'constraint':{'type': 'meet_target', 'value': multdict[assembly_idx]}} # ADD EACH ASSEMBLY INIVIDUALLY! TODO: add multiplicity instead of 4
                            # MAX_QUANTITY USED HERE B/C OF MULTIPLICITY ISSUES
                            cycle_input.fa_options['fuel'][burnt_batch_name] = self.input.fa_options['fuel'][batch['fa_type']]
                            # print(f"New assembly added for cycle {cycle_num+1} in section {section_idx+1}: {batch_dict}")
                            cycle_genome[burnt_batch_name] = batch_dict # add to genome

        # print("Assembly options after:",FA_opts)
        print("Cycle genome:", cycle_genome,"for cycle",cycle_num)


        # ideally i'd llike to just feed something into the initial LP generating function,
        # but it takes input_obj.calculation_type for the contraceptive check.
        # (maybe just temproarily set self.calculation_type to single_cycle and then reset it back afterwards)


        return cycle_genome

    def SS_decoder(chromosome):
        """
        Extracts the encoded loading pattern from a chromosome 
        that represents a shuffling scheme.
        #!TODO: I believe this currently works under EQ cycle assumptions.
        
        Written by Nicholas Rollins. 10/14/2024
        """
        decoded_LP =  [None]*len(chromosome)
        for i in range(len(chromosome)):
            gene = chromosome[i][1]
            feed_fuel = False
            antihang = 0
            while not feed_fuel:
                if isinstance(gene, int): #FA is an index, implying reloaded fuel.
                    gene = chromosome[gene][1]
                    antihang += 1
                else:
                    decoded_LP[i] = gene
                    feed_fuel = True
                if antihang > 100:
                    raise ValueError("SS_decoder has discovered a circular dependency in a malformed shuffling scheme. This is highly irregular.")
        return decoded_LP

    def EQ_reload_fuel(genome, LWR_core_parameters, chromosome):
        """
        For an equilibrium cycle solution with batches selected for each location,
        missing FA types (i.e. None) are randomly filled from the available options.
        #!TODO: this could be expanded to general Shuffling Scheme reloading if the 
                gene_options_dict is decided differently.
        
        Written by Nicholas Rollins. 10/15/2024
        Updated by Jake Mikouchi. 1/19/2026
        """
        ## Extract zones map
        zone_chromosome = [loc[0] for loc in chromosome]
        
        ## fetch the duplication multiplicity of each location when expanded to the full core.
        num_rows = LWR_core_parameters[0]
        num_cols = LWR_core_parameters[1]
        num_FA   = LWR_core_parameters[2]
        symmetry = LWR_core_parameters[3]
        multdict = LWR_Core_Shapes.get_symmetry_multiplicity(num_rows, num_cols, num_FA, symmetry)
        
        ## Assemble list of gene options for each batch.
        gene_options_dict = {}
        gene_options_dict[0] = list(genome.keys()) #list of fresh fuel options for batch 0
        for i in range(len(zone_chromosome)):
            batch_num = int(str(zone_chromosome[i]).replace(' ','_').split('_')[-1])
            # add loc as viable option for reloading for a subsequent batch.
            if batch_num+1 not in gene_options_dict:
                gene_options_dict[batch_num+1] = [i]
            else:
                gene_options_dict[batch_num+1].append(i)

        ## Remove already used gene options and resolve conflicts
        for i in range(len(zone_chromosome)):
            batch_num = int(str(zone_chromosome[i]).replace(' ','_').split('_')[-1])
            if chromosome[i][1] and batch_num != 0:
                try:
                    gene_options_dict[batch_num].remove(chromosome[i][1])
                except ValueError: #previous selection at this location made invalid by mutation.
                    chromosome[i] = (chromosome[i][0],None)
        if 'octant' not in LWR_core_parameters:
            ## Randomly load fuel into empty locations in shuffling scheme.
            for i in range(len(zone_chromosome)):
                batch_num = int(zone_chromosome[i].replace(' ','_').split('_')[-1])
                
                if not chromosome[i][1]: #location is missing a FA
                ## choose valid loading option before continuing.
                    if not gene_options_dict[batch_num]:
                        raise ValueError(f"Failed to reload fuel; no source locations available for unassigned location of batch {batch_num}.\n{chromosome}") #!TODO: remove chromosome printout?
                    valid = False
                    attempt = 0
                    while not valid:
                        attempt += 1
                        gene = random.choice(gene_options_dict[batch_num])
                        if batch_num == 0:
                            #!if genome[gene]['map'][i]: #check that the selected gene option is viable at this location. this requires decoding.
                            valid = True
                        #there must be enough symmetrical locs in the source to fill the symmetric locs in the target.
                        elif multdict[i] <= multdict[gene]:
                            valid = True
                        if attempt > 1000:
                            raise ValueError(f"Failed to reload fuel in shuffling scheme after 1,000 attempts for unassigned location of batch {batch_num}.\n{chromosome}") #!TODO: remove chromosome printout?
                        
                    chromosome[i] = (chromosome[i][0],gene)
                    if batch_num != 0:
                        gene_options_dict[batch_num].remove(gene)
        elif 'octant' in LWR_core_parameters and num_rows % 2 == 0: 
            ## BWR octant core symmetry for equilibrium cycle
            ## will force fresh fuel in diagonal to compensate for impossible solutions

            ## Randomly load fuel into empty locations in shuffling scheme.
            for i in range(len(zone_chromosome)):
                fresh_replacement = None
                batch_num = int(zone_chromosome[i].replace(' ','_').split('_')[-1])
                
                if not chromosome[i][1]: #location is missing a FA
                ## choose valid loading option before continuing.
                    valid = False
                    if not gene_options_dict[batch_num]:
                        fresh_replacement = ( zone_chromosome[0][:-1] +'0',  random.choice(gene_options_dict[0]))
                        valid = True
                    attempt = 0
                    while not valid:
                        attempt += 1
                        gene = random.choice(gene_options_dict[batch_num])
                        if symmetry != 'octant':
                            if batch_num == 0:
                                valid = True
                            #there must be enough symmetrical locs in the source to fill the symmetric locs in the target.
                            if multdict[i] <= multdict[gene]:
                                valid = True
                            if attempt > 1000:
                                raise ValueError(f"Failed to reload fuel in shuffling scheme after 1,000 attempts for unassigned location of batch {batch_num}.\n{chromosome}") #!TODO: remove chromosome printout?
                        else: 
                            if batch_num == 0:
                                valid = True
                            #there must be enough symmetrical locs in the source to fill the symmetric locs in the target.
                            elif multdict[i] == multdict[gene]:
                                valid = True
                            if attempt > 1000:
                                # try 1000 times and if all fail then forced fresh fuel may occur
                                if batch_num > 0 and (not any(v >= multdict[i] for v in [multdict[g] for g in gene_options_dict.get(batch_num, [])])):
                                    fresh_replacement = ( zone_chromosome[0][:-1] +'0',  random.choice(gene_options_dict[0]))
                                    valid = True
                                if multdict[i] <= multdict[gene]:
                                    valid = True
                                if attempt > 2000:
                                    raise ValueError(f"Failed to reload fuel in shuffling scheme after 2,000 attempts for unassigned location of batch {batch_num}.\n{chromosome}") #!TODO: remove chromosome printout?
                    if fresh_replacement:
                        chromosome[i] = fresh_replacement
                    else:
                        chromosome[i] = (chromosome[i][0],gene)
                        if batch_num != 0:
                            gene_options_dict[batch_num].remove(gene)

        return chromosome



class Gene_Validity_check():  
    """
    Class used to constrain the parameters that make up a potential solution.
    The type of constraint is determined by the type of optimization being done. All solutions 
    should be passed to the gene_option_check function and that function will then distribute the 
    solution to the correct contraint checker. all solutions should be passed through the checks even
    if the constraint is trivial (i.e. None, or "unconstrained").
    
    Written by Jake Mikouchi. 09/04/2025
    """

    def contraceptive_check(input_obj, genes_list, genome, parameters, child, chromosome, indx):
        """
        Method for distributing to the correct contraceptive gene checking function
        Every type of contraceptive gene check should be accessed through this distributor.
        
        Written by Jake Mikouchi. 09/04/2025
        """
        if input_obj.calculation_type == 'single_cycle':
            valid_genes_list = Gene_Validity_check.calc_LWR_gene_options(genes_list, genome, parameters, child+chromosome[len(child):], indx)
        elif input_obj.calculation_type == 'multi_cycle':
            # valid_genes_list = Gene_Validity_check.calc_multicycle_gene_options(genes_list, genome, parameters, child+chromosome[len(child):], indx)
            print("Multi-cycle calculation type is not yet implemented.")
        elif input_obj.calculation_type == 'eq_cycle':
            if None in chromosome:
                child_zone = chromosome
            else: 
                child_zone = [loc for loc in child+chromosome[len(child):]]
            valid_genes_list = Gene_Validity_check.calc_LWR_gene_options(genes_list, genome, parameters, child_zone, indx)            
        elif input_obj.calculation_type == 'lattice_physics':
            valid_genes_list = Gene_Validity_check.calc_lat_gene_options(genes_list, genome, parameters, child+chromosome[len(child):], indx)
        else: 
            logger.warning('Unconstrained optimization')  
        
        return valid_genes_list

    def calc_LWR_gene_options(genes_list, genome, LWR_core_parameters, chromosome, index):
        """
        Constrain the available options for the chromosome based on
        the existing inventory.
        
        Written by Nicholas Rollins. 10/10/2024
        """
        ## fetch the duplication multiplicity of each location when expanded to the full core.
        num_rows = LWR_core_parameters[0]
        num_cols = LWR_core_parameters[1]
        num_FA   = LWR_core_parameters[2]
        symmetry = LWR_core_parameters[3]
        multdict = LWR_Core_Shapes.get_symmetry_multiplicity(num_rows, num_cols, num_FA, symmetry)
        gene_counts = LWR_Core_Shapes.count_in_LP(multdict,chromosome)
        print("Gene Counts",gene_counts)
        ## if chromosome represents a shuffling scheme, not a loading pattern, the LP needs to be extracted before this step.
        valid_genes_list = []
        for gene in genes_list:
            if genome[gene]['constraint']:
                ctype = genome[gene]['constraint']['type']
                cvalue = genome[gene]['constraint']['value']
                if gene not in gene_counts: # initialize count for genes not currently in chromosome
                    gene_counts[gene] = 0
                if ctype in ['max_quantity','meet_target']:
                    # only include option if less than the max quantity have been already used and there are still enough to fulfill multiplicity requirements
                    # print(gene,"gene_counts[gene]",gene_counts[gene],",cvalue",cvalue,",",gene_counts)
                    if gene_counts[gene] < cvalue and (cvalue - gene_counts[gene]) >= multdict[index]:
                        valid_genes_list.append(gene)
                elif ctype == 'less_than_variable':
                    if gene_counts[gene] < (cvalue - 1) and (cvalue - gene_counts[gene]) >= multdict[index]:
                        valid_genes_list.append(gene)
                
            else:
                valid_genes_list.append(gene)
        ## make sure that each gene option is valid for the gene location
        temp_gene_list = deepcopy(valid_genes_list)
        for gene in temp_gene_list:
            if not genome[gene]['map'][index] == 1:
                valid_genes_list.remove(gene)
        print(f"Valid Gene List for position {index}: {valid_genes_list}")
        if len(valid_genes_list) == 0: # if there are no valid genes
            raise ValueError(f"There are no genes available for location {index}. Check the constraints in the input file.")

        return valid_genes_list
    
    def calc_LWR_gene_optionsMP(genes_list, genome, LWR_core_parameters, chromosome, index):
        """
        Constrain the available options for the chromosome based on
        the existing inventory.
        
        Written by Nicholas Rollins. 10/10/2024
        Modified: Khang 03/26
        """
        ## fetch the duplication multiplicity of each location when expanded to the full core.
        num_rows = LWR_core_parameters[0]
        num_cols = LWR_core_parameters[1]
        num_FA   = LWR_core_parameters[2]
        symmetry = LWR_core_parameters[3]
        multdict = LWR_Core_Shapes.get_symmetry_multiplicity(num_rows, num_cols, num_FA, symmetry)
        gene_counts = LWR_Core_Shapes.count_in_LP(multdict,chromosome)

        ## if chromosome represents a shuffling scheme, not a loading pattern, the LP needs to be extracted before this step.
        valid_genes_list = []
        for gene in genes_list:
            if genome[gene]['constraint']:
                ctype = genome[gene]['constraint']['type']
                cvalue = genome[gene]['constraint']['value']
                if gene not in gene_counts:
                    gene_counts[gene] = 0
                if cvalue not in gene_counts:
                    gene_counts[cvalue] = 0
                if ctype in ['max_quantity','meet_target']:
                    #only include option if less than the max quantity have been already used.
                    
                    if gene_counts[gene] <= cvalue and (cvalue - gene_counts[gene]) >= 1:
                    # if gene_counts[gene] < cvalue and (cvalue - gene_counts[gene]) > 1:
                        valid_genes_list.append(gene)
                    # elif cvalue == 1 and gene_counts[gene]<=4:
                    #     if gene not in valid_genes_list:
                    #         valid_genes_list.append(gene)
                elif ctype == 'less_than_variable':
                    #only include option if fewer than the target option have been already used.
                    if gene_counts[gene] < gene_counts[cvalue] and (gene_counts[cvalue] - gene_counts[gene]) > 1:
                        valid_genes_list.append(gene)
            else:
                valid_genes_list.append(gene)
        ## make sure that each gene option is valid for the gene location
        temp_gene_list = deepcopy(valid_genes_list)
        for gene in temp_gene_list:
            # print(gene, genome[gene]['map'], index)
            if not genome[gene]['map'][index] == 1:
                valid_genes_list.remove(gene)
        return valid_genes_list

    def calc_lat_gene_options(genes_list, genome, symmetry, chromosome, index):
        if isinstance(symmetry,list):
            gene_counts = LWR_Core_Shapes.count_in_lattice(symmetry[3],chromosome)  
        else: 
            gene_counts = LWR_Core_Shapes.count_in_lattice(symmetry,chromosome) 

        valid_genes_list = []
        for gene in genes_list:
            if genome[gene]['constraint']:
                ctype = genome[gene]['constraint']['type']
                cvalue = genome[gene]['constraint']['value']
                if gene not in gene_counts:
                    gene_counts[gene] = 0
                if cvalue not in gene_counts:
                    gene_counts[cvalue] = 0
                if ctype in ['max_quantity','meet_target']:
                    #only include option if less than the max quantity have been already used.
                    # if gene_counts[gene] < cvalue and (cvalue - gene_counts[gene]) > 1:
                    if gene_counts[gene] < cvalue and (cvalue - gene_counts[gene]) >= 1:
                        valid_genes_list.append(gene)
                elif ctype == 'less_than_variable':
                    #only include option if fewer than the target option have been already used.
                    if gene_counts[gene] < gene_counts[cvalue] and (gene_counts[cvalue] - gene_counts[gene]) > 1:
                        valid_genes_list.append(gene)
            else:
                valid_genes_list.append(gene)
        
        ## make sure that each gene option is valid for the gene location
        temp_gene_list = deepcopy(valid_genes_list)
        for gene in temp_gene_list:
            if not genome[gene]['map'][index] == 1:
                valid_genes_list.remove(gene)
        
        return valid_genes_list

    def abortive_check(input_obj, genes_list, genome, parameters, child):
        """
        Method for distributing to the correct abortive gene checking function
        Every type of abortive gene check should be accessed through this distributor.
        
        Written by Jake Mikouchi. 09/08/2025
        """

        if input_obj.calculation_type == 'single_cycle':
            valid_chromosome = Gene_Validity_check.check_constraints(genes_list, genome, parameters, child)
        elif input_obj.calculation_type == 'multi_cycle':
            # valid_chromosome = Gene_Validity_check.check_constraints(genes_)
            valid_chromosome = Gene_Validity_check.check_constraints(genes_list, genome, parameters, child)
            print("Multi-cycle calculation type is not yet implemented.")
        elif input_obj.calculation_type == 'eq_cycle':
            # input arguments are different based on if the solution is generated in the initial population or not
            is_tuple = False 
            for item in child:
                if isinstance(item, tuple):
                    is_tuple = True
            if is_tuple:
                child_zone = [loc[0] for loc in child]
                valid_chromosome = Gene_Validity_check.check_constraints(genes_list, genome, parameters, child_zone)
            else: 
                valid_chromosome = Gene_Validity_check.check_constraints(genes_list, genome, parameters, child)

        elif input_obj.calculation_type == 'lattice_physics':
            valid_chromosome = Gene_Validity_check.check_constraints(genes_list, genome, parameters, child)  
        else: 
            logger.warning('Unconstrained optimization')  
        
        return valid_chromosome


    def check_constraints(genes_list, genome, core_parameters, solution):
        """
        Check solution parameters against user-specified constraints on the input space.
        Returns True if the solution is valid and False if a constraint is violated.
        
        Written by Nicholas Rollins. 10/15/2024
        """
        if not genome: #! this implies that there are no constraints, but also no valid choices?
            return True
        
        ## fetch the duplication multiplicity of each location when expanded to the full core.
        num_rows = core_parameters[0]
        num_cols = core_parameters[1]
        num_FA   = core_parameters[2]
        symmetry = core_parameters[3]
        calc_type = core_parameters[4]
        if calc_type in ['single_cycle', 'eq_cycle','multi_cycle']:
            multdict = LWR_Core_Shapes.get_symmetry_multiplicity(num_rows, num_cols, num_FA, symmetry)
        
        ## make sure that quantities of each gene type appearing in the solution are allowed.
        if calc_type != "lattice_physics":
            gene_counts = LWR_Core_Shapes.count_in_LP(multdict,solution)
        else:
            gene_counts = LWR_Core_Shapes.count_in_lattice(symmetry,solution)
        for gene in genes_list:
            if genome[gene]['constraint']:
                ctype = genome[gene]['constraint']['type']
                cvalue = genome[gene]['constraint']['value']
                if gene not in gene_counts:
                    gene_counts[gene] = 0
                if ctype == 'max_quantity': #quantity of gene type must be less than the max allowed quantity.
                    if calc_type not in ['multi_cycle']:
                        if gene_counts[gene] > cvalue:
                            return False
                    else:
                        if is_integer(gene):
                            if gene_counts[gene] >cvalue:
                                return False
                        else:
                            c=genes_list.count(gene)
                            if c >cvalue:
                                return False
                        ## only check the 
                elif ctype == 'less_than_variable': #quantity of gene type must be less than the quantity of the target variable.
                    if cvalue not in gene_counts:
                        gene_counts[cvalue] = 0
                    if gene_counts[gene] >= gene_counts[cvalue] :#and cvalue!=1: ## 1 for reload core
                        return False
                elif ctype == 'meet_target': #quantity of gene type must be equal to the target quantity
                    if gene_counts[gene] != cvalue:
                        return False
        ## make sure that each gene option is valid for the gene
        for i in range(len(solution)):
            if not genome[solution[i]]['map'][i] == 1: #gene value not allowed at this location in chromosome.
                return False
            
        return True #if you haven't exited with "False" by this point, all constraints were passed.

  
class Fitness(object):
    """
    The generic fitness function. Requires user specified weights for every 
    design objective. Takes the Form F =   W1(minimize objectives) 
                                         - W2(maximize objectives)
                                         + W3(meet targets)
                                         + W4(satisfy objectives)
    Written by Brian Andersen. 1/18/2020
    Updated by Nicholas Rollins. 09/27/2024
    """
    def __init__(self):
        """
        Fitness object does need to be initialized with no attributes, it serves
        as a container for the Fitness.calculate() function.
        """
        pass

    def calculate(self,parameters):
        """
        Calculates the generic fitness function, based on the listed fitness
        function above. Returns the solution list with evaluated fitnesses.

        Parameters:
            parameters: Dict
                Dictionary of objectives/constraints values to be included 
                in the fitness function.

        Written by Nicholas Rollins. 09/27/2024
        """
        fitness = 0.0
        for param in parameters:
            if param in ["assembly_burnup"]:
                pass
            else:
                pgoal = parameters[param]['goal']
                pweight = parameters[param]['weight']
                pvalue = parameters[param]['value']
                if not pvalue:
                    logger.error("No value was provided by MIDAS for the objective parameter '%s'. This is highly irregular.",param)
                
                if pgoal == 'maximize':
                    fitness += pvalue*pweight
                elif pgoal == 'minimize':
                    fitness -= pvalue*pweight
                elif pgoal == 'meet_target':
                    ptarget = parameters[param]['target']
                    fitness -= abs(ptarget - pvalue)*pweight
                elif pgoal == 'greater_than_target':
                    ptarget = parameters[param]['target']
                    penalty = (ptarget - pvalue)*pweight if ptarget - pvalue > 0.0 else 0.0
                    fitness -= penalty
                elif pgoal == 'less_than_target':
                    ptarget = parameters[param]['target']
                    penalty = (pvalue - ptarget)*pweight if pvalue - ptarget > 0.0 else 0.0
                    fitness -= penalty
        return fitness


class Solution_Reporting():
    """
    Class used to find and report best solution, optimization statistics, etc.

    Written by Cole Howard. 2/3/2025
    """
    def __init__(self):
        self.info = {}  # Dictionary to store all row information
        self.statistics = {} #Dictionary to store problem statistics
        self.generations = []

    def best_solution_information(self, filename):
        """
        Function used to parse output CSV file, store all data in a dictionary, and report best solution

        Written by Cole Howard. 2/3/2025
        """
        with open(filename, 'r') as file:
            reader = csv.reader(file)
            header = next(reader)  # Read the header row
            max_value = float('-inf')
            max_row = None

            for row in reader:
                try:
                    # Get the value in the fitness column
                    third_value = float(row[2])
                    
                    # Store the entire row info in self.info grouped by generation
                    generation = f"Gen_{row[0]}"  # Format generation key
                    individual = f"Ind_{row[1]}"  # Format individual key
                    row_data = {}
                    chromosome_start_index = header.index('Chromosome')
                    
                    for i, key_name in enumerate(header[:chromosome_start_index]):
                        if key_name not in ['Generation', 'Individual']:
                            try:
                                row_data[key_name] = float(row[i]) if '.' in row[i] else int(row[i])
                            except ValueError:
                                row_data[key_name] = row[i]
                    
                    # Store all chromosome values from the start index to the end of the row
                    row_data['Chromosome'] = row[chromosome_start_index:]
                    
                    if generation not in self.info:
                        self.info[generation] = {}
                    self.info[generation][individual] = row_data  # Store row under generation -> individual

                    # Check if it's the highest value so far
                    if third_value > max_value:
                        max_value = third_value
                        max_row = row
                except (ValueError, IndexError):
                    continue

        if max_row:
            result = {}
            chromosome_start_index = header.index('Chromosome')

            for i, key in enumerate(header[:chromosome_start_index]):
                try:
                    result[key] = float(max_row[i]) if '.' in max_row[i] else int(max_row[i])
                except ValueError:
                    result[key] = max_row[i]

            result['Chromosome'] = max_row[chromosome_start_index:]
            return result
        else:
            return None
    
    def optimization_statistics(self):
        """
        Function to calculate average fitness, max fitness, and standard deviation of fitness per generation
        and store within a dictionary.

        Written by Cole Howard. 2/3/2025
        """
        for gen_key, individuals in self.info.items():
            fitness_values = []
            
            for individual_data in individuals.values():
                if 'Fitness Value' in individual_data:
                    fitness_values.append(individual_data['Fitness Value'])
            
            if fitness_values:
                self.statistics[gen_key] = {
                    'Average_Fitness': np.mean(fitness_values),
                    'Max_Fitness': np.max(fitness_values),
                    'Std_Fitness': np.std(fitness_values)
                }
        #Get generations as an array to plot with
        self.generations = sorted([int(x.split('_')[1]) for x in self.statistics.keys()])
        return self.statistics
    
    def plot_optimization_statistics(self):
        #Store fitness statistics as arrays to plot with
        avg_fitness = [self.statistics[f'Gen_{gen}']["Average_Fitness"] for gen in self.generations]
        max_fitness = [self.statistics[f'Gen_{gen}']["Max_Fitness"] for gen in self.generations]
        std_fitness = [self.statistics[f'Gen_{gen}']["Std_Fitness"] for gen in self.generations]

        #Plot average fitness per generation
        plt.figure()
        plt.plot(self.generations, avg_fitness)
        plt.xlabel("Generation")
        plt.ylabel("Average Fitness Value")
        plt.title("Average Fitness per Generation")
        plt.grid()
        #Delete the plot if it already exists
        if os.path.exists(midas_data.__odir__ + "/average_fitness_plot.png"):
            os.remove(midas_data.__odir__ + "/average_fitness_plot.png")
        plt.savefig(midas_data.__odir__ + "/average_fitness_plot.png")
        plt.close()

        #Plot max fitness per generation
        plt.figure()
        plt.plot(self.generations, max_fitness)
        plt.xlabel("Generation")
        plt.ylabel("Maximum Fitness Value")
        plt.title("Maximum Fitness per Generation")
        plt.grid()
        #Delete the plot if it already exists
        if os.path.exists(midas_data.__odir__ + "/max_fitness_plot.png"):
            os.remove(midas_data.__odir__ + "/max_fitness_plot.png")
        plt.savefig(midas_data.__odir__ + "/max_fitness_plot.png")
        plt.close()

        #Plot standard deviation of fitness per generation
        plt.figure()
        plt.plot(self.generations, std_fitness)
        plt.xlabel("Generation")
        plt.ylabel("Fitness Value Standard Deviation")
        plt.title("Standard Deviation of the Fitness per Generation")
        plt.grid()
        #Delete the plot if it already exists
        if os.path.exists(midas_data.__odir__ + "/std_fitness_plot.png"):
            os.remove(midas_data.__odir__ + "/std_fitness_plot.png")
        plt.savefig(midas_data.__odir__ + "/std_fitness_plot.png")
        plt.close()

    def plot_optimization_convergence(self):
        """Plot convergence by tracking the best fitness up to each generation."""
        best_fitness_values = []
        best_so_far = float('-inf')
        
        for gen in self.generations:
            if 'Max_Fitness' in self.statistics[f'Gen_{gen}']:
                best_so_far = max(best_so_far, self.statistics[f'Gen_{gen}']['Max_Fitness'])
                best_fitness_values.append(best_so_far)
        
        plt.figure()
        plt.plot(self.generations, best_fitness_values)
        plt.xlabel("Generation")
        plt.ylabel("Best Fitness")
        plt.title("Optimization Convergence")
        plt.grid()
        #Delete the plot if it already exists
        if os.path.exists(midas_data.__odir__ + "/convergence_plot.png"):
            os.remove(midas_data.__odir__ + "/convergence_plot.png")
        plt.savefig(midas_data.__odir__ + "/convergence_plot.png")  # Save the plot
        plt.show()

## utility function
def is_integer(s):
    '''check if the gene is integer'''
    try:
        int(s)
        return True
    except ValueError:
        return False

def LP_map(input,section):
    """
    Returns corresponding loading pattern maps for the input according to the user selection 

    Currently only supports 157 and 193 assemblies

    this could be a dictionary right now, but probably when different sizes are introduced this'd make it complicated enough to where this function is worth it
    """

    loading_pattern = input.loading_pattern
    num_assemblies = input.num_assemblies

    lp_maps = [] # all temporary maps entirely arbitrarily chosen
    if section == 0: # return default map
        if num_assemblies == 157:
            lp_maps = [1,
                        1, 1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1,
                        1, 1, 1, 1,
                        1, 1]
        elif num_assemblies == 193:
            lp_maps = [1,
                        1, 1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1, 1,
                        1, 1, 1, 1, 1, 1,                        
                        1, 1, 1, 1]
        else:
            raise ValueError("Unsupported number of assemblies for section map retrieval!")
        return lp_maps
    else: # return corresponding section map
        if num_assemblies == 193:
            if loading_pattern == "in_out":
                lp_maps = [
                    [1,
                    1, 1, 1, 1, 1, 0, 0, 0,
                    1, 1, 1, 1, 0, 0, 0, 0,
                    1, 1, 1, 1, 0, 0, 0, 0,
                    1, 1, 1, 0, 0, 0, 0,
                    0, 0, 0, 0, 0, 0, 0,
                    0, 0, 0, 0, 0, 0,                        
                    0, 0, 0, 0],
                    [0,
                    0, 0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 0, 1, 1, 0, 0,
                    0, 0, 0, 0, 1, 1, 0, 0,
                    0, 0, 0, 1, 1, 1, 0,
                    1, 1, 1, 1, 1, 0, 0,
                    1, 1, 0, 0, 0, 0,                        
                    0, 0, 0, 0],
                    [0,
                    0, 0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1, 1,
                    0, 0, 1, 1, 1, 1,                        
                    1, 1, 1, 1]
                ]
            elif loading_pattern == "out_in":
                lp_maps = [
                    [0,
                    0, 0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1, 1,
                    0, 0, 1, 1, 1, 1,                        
                    1, 1, 1, 1],
                    [0,
                    0, 0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 0, 1, 1, 0, 0,
                    0, 0, 0, 0, 1, 1, 0, 0,
                    0, 0, 0, 1, 1, 1, 0,
                    1, 1, 1, 1, 1, 0, 0,
                    1, 1, 0, 0, 0, 0,                        
                    0, 0, 0, 0],
                    [1,
                    1, 1, 1, 1, 1, 0, 0, 0,
                    1, 1, 1, 1, 0, 0, 0, 0,
                    1, 1, 1, 1, 0, 0, 0, 0,
                    1, 1, 1, 0, 0, 0, 0,
                    0, 0, 0, 0, 0, 0, 0,
                    0, 0, 0, 0, 0, 0,                        
                    0, 0, 0, 0]
                ]
            elif loading_pattern == "checkerboard":
                lp_maps = [
                    [0,
                    0, 0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1, 1,
                    0, 0, 1, 1, 1, 1,                        
                    1, 1, 1, 1],
                    [1,
                    0, 1, 0, 1, 0, 1, 0, 0,
                    1, 0, 1, 0, 1, 0, 0, 0,
                    0, 1, 0, 1, 0, 1, 0, 0,
                    1, 0, 1, 0, 1, 0, 0,
                    0, 1, 0, 1, 0, 0, 0,
                    1, 0, 0, 0, 0, 0,                        
                    0, 0, 0, 0],
                    [0,
                    1, 0, 1, 0, 1, 0, 1, 0,
                    0, 1, 0, 1, 0, 1, 0, 0,
                    1, 0, 1, 0, 1, 0, 0, 0,
                    0, 1, 0, 1, 0, 1, 0,
                    1, 0, 1, 0, 1, 0, 0,
                    0, 1, 0, 0, 0, 0,                        
                    0, 0, 0, 0]
                ]
            elif loading_pattern == "low_leakage":
                lp_maps = [
                    [0,
                    0, 0, 1, 0, 0, 0, 1, 0,
                    1, 1, 0, 0, 0, 0, 1, 0,
                    0, 0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 1, 1, 1, 0,
                    1, 1, 1, 1, 0, 0,                        
                    0, 0, 0, 0],
                    [0,
                    0, 0, 0, 1, 1, 0, 0, 0,
                    0, 0, 1, 1, 1, 1, 0, 0,
                    1, 1, 1, 1, 1, 0, 0, 0,
                    0, 1, 1, 1, 0, 0, 0,
                    1, 0, 1, 0, 0, 0, 0,
                    0, 0, 0, 0, 0, 0,                        
                    0, 0, 0, 0],
                    [1,
                    1, 1, 0, 0, 0, 1, 0, 1,
                    0, 0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 0, 0, 1,
                    1, 0, 0, 0, 0, 0, 1,
                    0, 1, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 1, 1,                        
                    1, 1, 1, 1]
                ]

        elif num_assemblies == 157:
            if loading_pattern == "in_out": # these are the same format
                lp_maps = [
                    [1,
                    1, 1, 1, 1, 0, 0, 0, 0,
                    1, 1, 1, 1, 0, 0, 0,
                    1, 1, 1, 0, 0, 0, 0,
                    1, 0, 0, 0, 0, 0,
                    0, 0, 0, 0, 0,
                    0, 0, 0, 0,
                    0, 0],
                    [0,
                    0, 0, 0, 0, 1, 1, 0, 0,
                    0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 1, 1, 0, 0,
                    0, 1, 1, 1, 0, 0,
                    1, 1, 1, 0, 0,
                    1, 0, 0, 0,
                    0, 0],
                    [0,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 1, 1,
                    0, 0, 0, 1, 1,
                    0, 1, 1, 1,
                    1, 1]
                    ]
            elif loading_pattern == "out_in":
                lp_maps = [
                    [0,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 1, 1,
                    0, 0, 0, 1, 1,
                    0, 1, 1, 1,
                    1, 1],
                    [0,
                    0, 0, 0, 0, 1, 1, 0, 0,
                    0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 1, 1, 0, 0,
                    0, 1, 1, 1, 0, 0,
                    1, 1, 1, 0, 0,
                    1, 0, 0, 0,
                    0, 0],
                    [1,
                    1, 1, 1, 1, 0, 0, 0, 0,
                    1, 1, 1, 1, 0, 0, 0,
                    1, 1, 1, 0, 0, 0, 0,
                    1, 0, 0, 0, 0, 0,
                    0, 0, 0, 0, 0,
                    0, 0, 0, 0,
                    0, 0]
                ]
            elif loading_pattern == "checkerboard":
                lp_maps = [
                    [0,
                    0, 0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1, 1,
                    0, 0, 0, 0, 1, 1,
                    0, 0, 0, 1, 1,
                    0, 1, 1, 1,
                    1, 1],
                    [1,
                    0, 1, 0, 1, 0, 1, 0, 0,
                    1, 0, 1, 0, 1, 0, 0,
                    0, 1, 0, 1, 0, 0, 0,
                    1, 0, 1, 0, 0, 0,
                    0, 1, 0, 0, 0,
                    1, 0, 0, 0,
                    0, 0],
                    [0,
                    1, 0, 1, 0, 1, 0, 0, 0,
                    0, 1, 0, 1, 0, 1, 0,
                    1, 0, 1, 0, 1, 0, 0,
                    0, 1, 0, 1, 0, 0,
                    1, 0, 1, 0, 0,
                    0, 0, 0, 0,
                    0, 0]
                    ]
            elif loading_pattern == "low_leakage":
                lp_maps = [
                    [0,
                    0, 0, 1, 0, 0, 0, 1, 0,
                    1, 1, 0, 0, 0, 1, 0,
                    0, 0, 0, 0, 1, 1, 0,
                    0, 0, 0, 1, 1, 0,
                    0, 0, 1, 1, 0,
                    1, 1, 0, 0,
                    0, 0],
                    [0,
                    0, 0, 0, 1, 1, 1, 0, 0,
                    0, 0, 1, 1, 1, 0, 0,
                    0, 1, 1, 1, 0, 0, 0,
                    1, 1, 1, 0, 0, 0,
                    0, 1, 0, 0, 0,
                    0, 0, 0, 0,
                    0, 0],
                    [1,
                    1, 1, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 0, 1,
                    1, 0, 0, 0, 0, 0, 1,
                    0, 0, 0, 0, 0, 1,
                    1, 0, 0, 0, 1,
                    0, 0, 1, 1,
                    1, 1]
                    ]
        else:
            raise ValueError("Unsupported number of assemblies for section map retrieval!")
        
    return lp_maps[section-1]

def LP_map_loader(input):
    """
    Takes an InputParser object and adds the needed maps to the genome.
    """
    if input.loading_pattern != 'none':
        print("Loading pattern is:",input.loading_pattern)
        for item in input.genome:
            if 'map' in input.genome[item]:
                logger.warning(f"Although a loading pattern has been chosen, a map has been defined in the input for {item}. Overriding the loading pattern map with the map given in the input.")
            elif 'section' in input.genome[item]:
                input.genome[item]['map'] = LP_map(input, input.genome[item]['section']) # copy LP from list, unless it is overridden
            else: # throw error if no section provided
                raise ValueError(f"Each fuel assembly in the genome must have a designated 'section' or an override map if a loading pattern is specified. {item} has neither.")
        for item in input.genome:
            if 'map' not in input.genome[item]:
                logger.warning(f"Neither a section or a map has been given for {item}. Filling with a default map.")
                input.genome[item]['map'] = LP_map(input, 0) # retrieve default map
    print("Here are the maps:") # print out maps to verify that they are correct
    for item in input.genome:
        print(item,input.genome[item]['map'])
                
    # check to make sure all the slots have at least 1 assembly assigned
    first_map = input.genome[next(iter(input.genome))]['map']
    for i in range(0,len(first_map)): # iterate through each assembly slot
        found = False
        for item in input.genome: # step through each assembly map assigned until a 1 value is foundi
            # print(f"Does {item} have position {i} covered?")
            if input.genome[item]['map'][i]:
                found = True
                    # print("Yes, proceeding to next position")
                break # if a 1 is found, position i is cleared. Proceed to next slot
                        # print("No, maybe the next one has it...")
        if not found:
            raise ValueError(f"Position {i} in the fuel assembly map does not have any possible options in the genome. Please ensure that this slot has at least one assigned fuel assembly.")
    return input # return the input object with the maps added to the genome, though the return is not necessary as they should be directly adjusted already

def obtain_prev_assembly_burnup(cycle_num,bu_idx):
    # takes cycles number and BURNUP LIST INDEX to pull
    cwd = Path(os.getcwd())

    cyc_loc = cwd / f"cycle_{cycle_num}/best_bumap"

    with open(cyc_loc,'r') as bu_file:
        bu_lines = bu_file.readlines()
    bu_line = bu_lines[bu_idx].replace("\n","").split(" ")
    bu_line = list(map(float,bu_line))

    return bu_line

def roll_result(options):
    """"
    Takes a dictionary of keys and corresponding weights (items). Rolls a random number and returns the corresponding key.
    """
    
    if len(options.keys()) == 0: # if the dictionary is empty
        raise Exception("No options given for the random roll. Check how the options are being determined.")

    total = 0
    for key in options.keys():
        total += options[key] # sum the total weights
    
    roll = np.random.uniform(0,total)
    roll_count = 0
    result = 0 # initialize result    
    
    for key in options.keys(): # "stacks" all the weights on top of each other, find where in this interval the float roll lies
        roll_count += options[key] # add the weight to roll_count
        if roll_count >= roll: # if roll is within the most recent interval upper bound and above the lower bound from the previous key, we have our result
            result = key
            break # result obtained, exit for loop
    # print(f"Result is {result} with a total weight of {total} and a rolled value of {roll}. The options: {options}")
    return result
