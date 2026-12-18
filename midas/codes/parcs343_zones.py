## Import Block ##
import os
import gc
import logging
import shutil
import numpy as np
from copy import deepcopy
from pathlib import Path
import subprocess
from subprocess import STDOUT
from midas.utils import optimizer_tools as optools
from midas_data import __parcs343exe__

from midas.codes.parcs343 import get_results

## Initialize logging for the present file
logger = logging.getLogger("MIDAS_logger")

## Functions ##
def evaluate(solution, input):
    """
    Interface used to run axial assembly optimizations using PARCSv343 calculations.
    
    evaluate function creates working directory and prepares depletion file.
    For the time being, axial assembly optimizations must be run using a template file.

    Written by Jake Mikouchi. 07/20/26
    """
    
## Create and move to unique directory for PARCS execution
    cwd = Path(os.getcwd())
    indv_dir = cwd.joinpath(input.results_dir_name / Path(solution.name))
    if not indv_dir.exists():
        logger.debug(f"Creating new results directory: {indv_dir}")
        os.mkdir(indv_dir)
    logger.debug(f"Changing to new working directory: {indv_dir}")
    os.chdir(indv_dir)

## Prepare depletion file template
    with open('boc_exp.dep',"w") as depfile:
        depfile.write("\n BEGIN STEP\n\n EXP 3D MAP 1.0E+00\n\n")
        columncount = 0
        for i in range(1,input.num_assemblies+1):
            ## write column headers
            if columncount == 0:
                depfile.write(" k lb ")
            depfile.write(str(i).ljust(8))
            columncount += 1
            ## write rows for every 10 columns
            if columncount == 10:
                depfile.write('\n')
                for j in range(input.number_axial-2,0,-1): #iterate in reverse; assume 1 node each top and bottom reflectors.
                    depfile.write(' '+str(j).ljust(3))
                    for k in range(columncount):
                        depfile.write('{:.3f}'.format(input.boc_exposure).rjust(8))
                    depfile.write('\n')
                depfile.write('\n')
                columncount = 0
        ## write rows for leftover columns
        if columncount!= 0:
            depfile.write('\n')
            for j in range(input.number_axial-2,0,-1): #iterate in reverse; assume 1 node each top and bottom reflectors.
                depfile.write(' '+str(j).ljust(3))
                for k in range(columncount):
                    depfile.write('{:.3f}'.format(input.boc_exposure).rjust(8))
                depfile.write('\n')
            depfile.write('\n')
        depfile.write(' END STEP\n')
    
        filename = solution.name + '.inp'
        # create input file based on if an input template is given
        if input.input_template['apply']:
            with_template(solution, input, cwd, filename)
        else: 
            raise ValueError("Axial Assembly optimization requires a template input file.")

    ## Run PARCS INPUT DECK #!TODO: separate the input writing and execution into two different functions that are called in sequence.
        parcscmd = __parcs343exe__
        try:
            output = subprocess.check_output([parcscmd, filename], stderr=STDOUT, timeout=input.code_walltime) #wait until calculation finishes
        ## Get Results
            if 'Finished' in str(output): #job completed
                logger.debug(f"Job {solution.name} completed successfully in PARCSv343.")
                solution.parameters = get_results(solution.parameters, solution.name, solution.chromosome, input)
            
            else: #job failed
                if input.calculation_type in ['eq_cycle']:
                    try:
                        solution.parameters = eq_cycle_convergence(input, solution, filename, parcscmd, input.code_walltime) #iteratively try to find an intial guess that will converge
                    except Exception as e:
                        logger.error(f"Job {solution.name} has failed to converge with the following exception: {e}")
                        solution.parameters = get_results(solution.parameters, solution.name, solution.chromosome, input, job_failed=True)
                        
                else: #standard execution pathway
                    logger.warning(f"Job {solution.name} has failed!")
                    solution.parameters = get_results(solution.parameters, solution.name, solution.chromosome, input, job_failed=True)
        
        except subprocess.TimeoutExpired: #job timed out
            os.system('rm -f {}.parcs_pin*'.format(solution.name))
            logger.error(f"Job {solution.name} has timed out!")
            solution.parameters = get_results(solution.parameters, solution.name, solution.chromosome, input, job_failed=True)
        except subprocess.CalledProcessError as e: #PARCS returned an abort signal
            logger.error(f"Job {solution.name} has failed with the following exception: {e}")
            solution.parameters = get_results(solution.parameters, solution.name, solution.chromosome, input, job_failed=True)
        
        logger.debug(f"Returning to original working directory: {cwd}")
        os.chdir(cwd)
        gc.collect()

        return solution

def with_template(solution, input, cwd, filename): 
    """
    Function to create parcs input file from template and populate input file with chromosome

    Written by Jake Mikouchi. 07/20/26
    """

## copy input file from template
    inp_template = str(cwd.joinpath(cwd / input.input_template['loc']))
    shutil.copy(inp_template, filename)

    with open(filename, "r") as file:
        lines = file.readlines()  

    with open(filename, "w") as ofile:
        num_nodes, fuel_nodes, total_nodes, fuel_zone = prepare_chromosome(input, solution.chromosome)
        const_zone_heights = []
        const_zone_name = []
        for name, props in input.zone_defintions.items():
            if 'num_nodes' in props.keys():
                const_zone_heights.append(props['node_height'])
            elif 'optimized' in props.keys():
                if props['optimized']:
                    const_zone_heights.append(0.0)
            const_zone_name.append(name)
        write_assemb_flag = False 
        for line in lines:
            ## change CaseID ##
            if "caseid" in line.lower():
                ofile.write('CASEID {}  \n'.format(solution.name))  
            ## apply th coupling
            elif 'int_th' in line.lower():
                if input.th_fdbk['apply']:
                    if input.th_fdbk['loc'] is None:
                        ofile.write("      TH_FDBK    T\n")
                        ofile.write("      INT_TH     T -1\n")
                    else: 
                        ofile.write(f"      INT_TH     T 1 '{input.th_fdbk['loc']}'\n")
                else:
                    ofile.write("      TH_FDBK    F\n")

            elif "geo_dim" in line.lower():
                ofile.write(f"   geo_dim   16 16 {total_nodes} 1 1") # parameterize this

            elif "assy_type    10" in line:
                write_assemb_flag = True 
                ofile.write(f"    assy_type    10   1*1  {total_nodes-2}*3  1*2  REFL \n") 
                assmb_type = 100
                assembly_index = 0 
                zone_keys = sorted(input.zone_defintions, key=lambda k: input.zone_defintions[k]['order'])
                for i in range(int(len(solution.chromosome)/input.zone_defintions[fuel_zone]['num_fuel_zones'])):
                    line = f"    assy_type    {assmb_type}"
                    # import pdb; pdb.set_trace()
                    for indx in range(len(const_zone_heights)):
                        if const_zone_heights[indx] != 0:
                            line += f"  {input.zone_defintions[const_zone_name[indx]]['num_nodes']}*{input.zone_defintions[zone_keys[indx]]["xs"]}"
                        else: 
                            main_fuel_xs = input.zone_defintions[zone_keys[indx]]["xs"][assembly_index:assembly_index+input.zone_defintions[fuel_zone]['num_fuel_zones']]
                            for fuel_indx in range(len(num_nodes[assembly_index:assembly_index+input.zone_defintions[fuel_zone]['num_fuel_zones']])):
                                line += f"  {num_nodes[assembly_index:assembly_index+input.zone_defintions[fuel_zone]['num_fuel_zones']][fuel_indx]}*{main_fuel_xs[fuel_indx]}"
                    line += "  FUEL \n"
                    ofile.write(line) 
                    assmb_type += 10
                    assembly_index += +input.zone_defintions[fuel_zone]['num_fuel_zones']


            elif "grid_z" in line.lower():
                new_line = "    grid_z   "
                for indx in range(len(const_zone_heights)):
                    if const_zone_heights[indx] != 0:
                        new_line += f"  {input.zone_defintions[const_zone_name[indx]]['num_nodes']}*{const_zone_heights[indx]}"
                    else: 
                        new_line += f"  {fuel_nodes}*{input.fuel_node_size}"
                new_line += "  \n"
                ofile.write(new_line)


            else:
                ofile.write(line)   

def prepare_chromosome(input_obj, chromosome):
    """
    Translates chromosome from representing the names of the cross-sections to the numeric 
    designation which parcs uses to map cross-sections to assemblies.
    
    Written by Jake Mikouchi. 07/21/2026
    """
    blanket_zones = sum([props['num_nodes'] for name, props in input_obj.zone_defintions.items() if 'num_nodes' in props.keys()]) # counts number of nodes in blankets and axial reflectors
    fuel_zone = [name for name, props in input_obj.zone_defintions.items() if props.get('optimized') is True][0]

    realized_chromosome = []
    assembly_index = 0 
    while assembly_index < len(chromosome):
        parial_chromosome = chromosome[assembly_index:assembly_index+input_obj.zone_defintions[fuel_zone]['num_fuel_zones']]
        Norm = np.sum(parial_chromosome)
        normalized_chromosome = [i/Norm for i in parial_chromosome]
        nh = input_obj.zone_defintions[fuel_zone]['node_height']
        zone_heights = [nh*i for i in normalized_chromosome]
        maximum_node_num = int(nh / input_obj.fuel_node_size)
        total_nodes = (maximum_node_num + blanket_zones)

        # determine the number of nodes in each zone
        true_node_per_zone = [zh / input_obj.fuel_node_size for zh in zone_heights]
        int_node_per_zone = [int(zh / input_obj.fuel_node_size) for zh in zone_heights]
        diff_node_per_zone = [true_node_per_zone[i] - int_node_per_zone[i] for i in range(len(true_node_per_zone))]
        sum_int_node_per_zone = sum(int_node_per_zone) 

        # correct number of nodes to align with maximum number of nodes
        while sum_int_node_per_zone < maximum_node_num:
            perturb_index = diff_node_per_zone.index(max(diff_node_per_zone))
            int_node_per_zone[perturb_index] += 1
            diff_node_per_zone[perturb_index] = 0.0
            sum_int_node_per_zone = sum(int_node_per_zone) 

        if 0 in int_node_per_zone: # update with full thingy
            while 0 in int_node_per_zone:
                max_ind = int_node_per_zone.index(max(int_node_per_zone))
                min_ind = int_node_per_zone.index(min(int_node_per_zone))

                int_node_per_zone[min_ind] += 1 
                int_node_per_zone[max_ind] -= 1

        realized_chromosome.extend(int_node_per_zone)
        assembly_index += input_obj.zone_defintions[fuel_zone]['num_fuel_zones']
    

    # determine how to split up nodes to reduce axial discretization in calculation
    # num_divisions = int(input_obj.max_node / input_obj.min_node)
    # node_sizes = [input_obj.min_node*i for i in range(1,num_divisions+1)][::-1]
    # zone_divions = [] 
    # for i in range(len(int_node_per_zone)):
    #     divisors = [0 for i in range(num_divisions)]
    #     remaining_nodes = int_node_per_zone[i]
    #     for j in range(len(divisors)):
    #         denom = len(divisors)-j
    #         nodes = int(remaining_nodes/denom)
    #         divisors[j] = nodes 
    #         remaining_nodes += -(nodes*denom)

    #     zone_divions.append(divisors)


    # ensure that the sum of all zones is even ... because parcs requires that for some reason.
    # if (sum([sum(i) for i in zone_divions]) + blanket_zones) % 2 != 0:
    #     for divisors in zone_divions[::-1]:
    #         for j in range(len(divisors)):
    #             if divisors[j] > 0 and j < len(divisors)-1:
    #                 denom = len(divisors)-j
    #                 pairs = [(denom - i, i) for i in range((denom // 2) + 1) if i != 0][-1]
    #                 divisors[j] = divisors[j]-1
    #                 for k in pairs:
    #                     indx  = -1*(k-len(divisors))
    #                     divisors[indx] += 1

    return realized_chromosome, maximum_node_num, total_nodes, fuel_zone
