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
from midas.codes.parcs343 import without_template, with_template, burnup_input_generation

## for surrogate model
import midas_data 
from pathlib import Path


### import surrogate model here 
import itertools
import pickle 
import joblib
import copy
import time as TT
import matplotlib.pyplot as plt
from surmodel.paralel_MLmodel import get_result

## Initialize logging for the present file
logger = logging.getLogger("MIDAS_logger")

def evaluate(solution, input,xsdict):
    """
    Interface used to run surrogate model calculations.
   
    evaluate function creates working directory and prepares depletion file.
    if a parcs input file template is provided by the user in the yaml file, the parcs input will be created in with_template()
    if no template is provided (base case) then the files will be created using without_template()

    Updated by Nicholas Rollins. 10/03/2024
    Updated by Jake Mikouchi. 03/18/2025
    """
    
    ## Create and move to unique directory for PARCS execution
    cwd = Path(os.getcwd())
    #indv_dir = cwd.joinpath(input.results_dir_name / Path(solution.name))
    indv_dir=cwd / input.results_dir_name / solution.name
    if not indv_dir.exists():
        logger.debug(f"Creating new results directory: {indv_dir}")
        # print(f"Creating new results directory: {indv_dir}")
        os.mkdir(indv_dir)
    logger.debug(f"Changing to new working directory: {indv_dir}")
    os.chdir(indv_dir)

    filename = solution.name + '.inp'
    # create input file based on if an input template is given
    # if not input.burnt_assemblies:
    if not input.input_template['apply']: 
        LPs = without_template(solution, input, cwd, filename)
    elif input.input_template['apply']:
        with_template(solution, input, cwd, filename)
    # else:
    #    LPs, initburnup = burnup_input_generation(solution, input, cwd, filename)
    # there is a way of generating a PARCS input file with burnt assemblies, but I don't think it's really needed here. Just the LPs is enoguh.

    ### surrogate depletion here 
    LPs = "".join(LPs).strip().split()
    ## initializing 
    # xsdict = pickle.load(open(midas_data.__path_xs_pickle__,'rb'))
    # xsdict = joblib.load(midas_data.__path_xs_pickle__,mmap_mode='r')
    fabulist = np.array([0, 0.1, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.5, 15.0, 
                         17.5, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 
                         60.0, 65.0, 70.0, 75.0, 80.0])
    faaxial = np.array([15.24, 10.16, 5.08, 30.48, 30.48, 30.48, 30.48, 30.48,
                        30.48, 30.48, 30.48, 30.48, 30.48, 5.08, 10.16, 15.24])
    total_height = np.sum(faaxial)
    corebulist = [0.1, 0.4, 0.5, 1.0, 1.0] + [1.0]*28 # modify later to get from input parser
    idx11 = [0]
    idx22 = [1,2,3,4,5,6,7,9,18,27,36,45,54,63]
    if not input.burnt_assemblies:
        initbumap = np.zeros((1,81,16))
    else:
        try:
            input.multicycle_suboptimization # if this is a multicycle suboptimization, BU data must be retrieved from the previous cycle
        except NameError: # not a multicycle suboptimization, but has burnt assemblies
            initbumap = initburnup # pull from the burnup_input_generation
        else: # multicycle suboptimization
            
            initbumap = np.zeros((1,81,16)) # initialize to zeroes for fresh assemblies
            
            for FA_num in range(len(solution.chromosome)):
                FA = solution.chromosome[FA_num]
                # obtain the latest cycle number from chromosome name
                split_segment = FA.split("-CYC")
                if len(split_segment) == 2: # fresh fuel should only have one CYC number on it
                    # print(f"{FA} is fresh fuel, skip")
                    continue
                else: 
                    prev_cyc_num = split_segment[len(split_segment)-2][0]
                    last_cyc_bumap = cwd / f"cycle_{prev_cyc_num}" / "best_bumap"
                    prev_idx_num = int(split_segment[len(split_segment)-2].split("_")[1])
                    # print("used index number",prev_idx_num)
                    with open(last_cyc_bumap) as ofile: # obtain full BU map from that cycle
                        bumap_tot = ofile.read().split("\n")
                   
                    # the BU map transfer is slighlty complicated due to the mirroring of the assemblies on the left side
                    # much easier to operate if we set these values based on the number of assemblies
                    if input.num_assemblies == 157:
                        mirrored_idxs = [1, 9, 16, 23, 29, 34, 38] # list of mirrored indexes that require special treatment
                        zeroes = [8,
                                 17, 
                                 25, 26,
                                 34, 35,
                                 42, 43, 44,
                                 50, 51, 52, 53,
                                 58, 59, 60, 61, 62,
                                 65, 66, 67, 68, 69, 70, 71,
                                 72, 73, 74, 75, 76, 77, 78, 79, 80]# index of bumap corresponding to zeroes
                        fa_to_bumap = {0:0,
                                       1:9, 2:10, 3:11, 4:12, 5:13, 6:14, 7:15, 8:16,
                                       9:18, 10:19, 11:20, 12:21, 13:22, 14:23, 15:24,
                                       16:27, 17:28, 18:29, 19:30, 20:31, 21:32, 22:33,
                                       23:36, 24:37, 25:38, 26:39, 27:40, 28:41,
                                       29:45, 30:46, 31:47, 32:48, 33:49,
                                       34:54, 35:55, 36:56, 37:57,
                                       38:63, 39:64} # key is the FA assembly index, value is the corresponding position in the 81 options for the initbumap
                    elif input.num_assemblies == 193:
                        mirrored_idxs = [1, 9, 17, 25, 32, 39, 45]
                        zeroes = [8,
                                  17,
                                  26,
                                  35,
                                  43, 44,
                                  52, 53,
                                  60, 61, 62,
                                  67, 68, 69, 70, 71,
                                  72, 73, 74, 75, 76, 77, 78, 79, 80]
                        fa_to_bumap = {0:0,
                                       1:9, 2:10, 3:11, 4:12, 5:13, 6:14, 7:15, 8:16,
                                       9:18, 10:19, 11:20, 12:21, 13:22, 14:23, 15:24, 16:25,
                                       17:27, 18:28, 19:29, 20:30, 21:31, 22:32, 23:33, 24:34,
                                       25:36, 26:37, 27:38, 28:39, 29:40, 30:41, 31:42,
                                       32:45, 33:46, 34:47, 35:48, 36:49, 37:50, 38:51,
                                       39:54, 40:55, 41:56, 42:57, 43:58, 44:59,
                                       45:63, 46:64, 47:65, 48:66}
                    else:
                        logger.error("This number of assemblies is not supported for multicycle calculations.")

                    # Step 1: Grab previous burnup info(s) for the assembly. There will be two if the assembly was mirrored
                    if prev_idx_num == 0: # First assembly is easy to grab, as you do not have to skip any zeroes for non-assembly portions
                        bu_assembly = bumap_tot[prev_idx_num].split() # split by space, since the entry in the bumap should be a list
                        bu_assembly = [float(i) for i in bu_assembly]
                        # print("BU data grabbed from line id 0:",bu_assembly)
                    else: # if it's any other index, we will have to skip the corresponding "zero" spaces in the burnup map to find the correct history
                        counter = 1
                        for line_idx in range(9,len(bumap_tot)): # skip the first nine as this is the "mirrored" row
                            current_line = bumap_tot[line_idx].split(" ")
                            current_line = [float(i) for i in current_line]
                            if current_line[0] == 0: # skip "zero" entries when trying to find the assembly
                                continue
                            else:
                                if counter == prev_idx_num:
                                    bu_assembly = current_line
                                    # print(f"BU data grabbed from line id {line_idx}:",bu_assembly)
                                    if prev_idx_num in mirrored_idxs:
                                        # also copy the corresponding mirrored line
                                        # it should be noted that assemblies taken from the "mirrored" section are taken on an especially rare basis
                                        bu_assembly_mirror = bumap_tot[1 + mirrored_idxs.index(prev_idx_num)].split(" ")
                                        bu_assembly_mirror = [float(i) for i in bu_assembly_mirror]
                                        # print("Mirrored BU data grabbed:",bu_assembly_mirror)
                                counter += 1 # use counter to track corresponding index of the assembly
                    
                    # Step 2: Assign the previous burnup info to the NEW location in initbumap
                    
                    # Find the position in bumap that corresponds with the new FA_num index
                    initbumap[0][fa_to_bumap[FA_num]] = bu_assembly
                    # if not, just add the assembly in the corresponding BU spot as usual
                    

                    if FA_num in mirrored_idxs: # if the NEW LOCATION is mirrored, you will have to add the assembly again
                        if prev_idx_num in mirrored_idxs:
                            initbumap[0][1 + mirrored_idxs.index(FA_num)] = bu_assembly_mirror
                        else: # if mirroring a non-mirrored assembly, copy the value over twice
                            initbumap[0][1 + mirrored_idxs.index(FA_num)] = bu_assembly 
                        # print("After mirror:",initbumap[0][1 + mirrored_idxs.index(FA_num)])
                        # print("FA is being moved into a mirrored index, so an additional entry should be added to the bumap")  
                    elif prev_idx_num in mirrored_idxs: # if the OLD LOCATION is mirrored, you have two options to choose from
                        # to give a 50% chance of each option being picked, we give a 50% chance to replace the assembly with the mirrored assembly BU instead
                        if np.random.rand() >= 0.5:
                            initbumap[0][fa_to_bumap[FA_num]] = bu_assembly_mirror
                            # print("Swap for the mirrored version b/c of 50% chance:",initbumap[0][fa_to_bumap[FA_num]])
                        # placed as an elif for logic reasons: otherwise, when both the OLD and NEW location were mirrored, there would be a 50% chance for both of the new location to be the same mirrored assembly
    
    # for debug: print initial burnup map - can safely remove later if needed         
    with open("init_bumap","w") as ofile:
        for burow_idx in range(len(initbumap[0])):
            for bu_idx in range(len(initbumap[0][burow_idx])-1):
                ofile.write(f"{initbumap[0][burow_idx][bu_idx]} ") # export the bumap into 81 rows
            ofile.write(f"{initbumap[0][burow_idx][-1]}") # the last one should have no space
            if burow_idx != (len(initbumap[0]) - 1):
                ofile.write("\n") # don't add a newline on the last entry 

    Fd_all, Fq_all, maxboron, cycle_length = get_result(LPs, corebulist, xsdict, fabulist, faaxial, total_height, idx11, idx22, initbumap, input.num_assemblies)
    
    solution.parameters["cycle_length"]['value'] = cycle_length
    solution.parameters["pinpowerpeaking"]['value'] = Fq_all
    solution.parameters["fdeltah"]['value'] = Fd_all
    solution.parameters["max_boron"]['value'] = maxboron
    logger.debug(f"Returning to original working directory: {cwd}")
    # print(f"Returning to original working directory: {cwd}")
    os.chdir(cwd)
    ## clean xsdict 
    # del xsdict 
    # gc.collect()

    return solution

def extract_data(solution, input, xsdict):
    """
    Optimized data extraction for retraining models using vectorization.
    """
    # 1. Configuration and Path Setup
    retrain_path = midas_data.__path_to_store_retrain_data__
    os.makedirs(retrain_path, exist_ok=True)
    
    cwd = Path(os.getcwd())
    fabulist = np.array([0, 0.1, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.5, 15.0, 
                         17.5, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 
                         60.0, 65.0, 70.0, 75.0, 80.0])

    # Pre-allocate master lists for this generation
    list_branch_data = [[] for _ in range(7)]
    list_outputRPF = []
    list_outputcore = []
    list_outputdata = [] # for storing true data to perform validation 
    if input.num_assemblies==193:
        flag17 = True
    else:
        flag17 = False

    # 2. Process each individual directory
    for dir_name in solution:
        folder_path = cwd.joinpath(input.results_dir_name / Path(dir_name))
        if not input.burnt_assemblies:
            output_path = os.path.join(folder_path, f"{dir_name}.parcs_cyc-02")## only run n+1 cycle for now
        else:
            output_path = os.path.join(folder_path, f"{dir_name}.parcs_dep")
        input_path = os.path.join(folder_path, f"{dir_name}.parcs_out")
        dplfile_path = os.path.join(folder_path, f"{dir_name}.parcs_dpl")

        if not os.path.exists(output_path):
            continue

        # Load data from PARCS files
        # Converting to numpy arrays immediately is key for speed
        if flag17:
            bu3d = np.array(get_burnup_17(output_path))     # Shape: (Steps, Active_FA, Nodes)
            rpf3d = np.array(get_rpf_17(output_path))       # Shape: (Steps, Active_FA, Nodes)
        else:
            bu3d = np.array(get_burnup_15(output_path))     # Shape: (Steps, Active_FA, Nodes)
            rpf3d = np.array(get_rpf_15(output_path))       # Shape: (Steps, Active_FA, Nodes)
        ## check if data is empty?
        if np.all(bu3d==0): ## if all zeros then skip extracting 
            continue
        coreparam = get_boron_cycle(output_path)     # List of (boron, cycle) for model 2 
        core_data = get_core_data(dplfile_path) ## array of [cyclelength, CBC,Fq,Fd] for retrain purpose
        if input.burnt_assemblies:
            LPs=getLPs_cyc(output_path)
        else:
            LPs = getLP(input_path)              
        

        n_steps, n_fa_active, nz = bu3d.shape
        n_locations = len(LPs)

        # Pre-allocate temporary arrays for this specific PARCS run
        # Using (Steps, 81, Nodes) to maintain spatial structure
        temp_gen_rpf = np.zeros((n_steps, n_locations, nz))
        temp_gen_xs = [np.zeros((n_steps, n_locations, nz)) for _ in range(7)]

        active_fa_idx = 0
        for loc, fa in enumerate(LPs):
            # Skip reflectors or empty slots
            if fa == '10' or fa == '00':
                continue

            # Vectorization starts here: Iterate nodes, but vectorize burnup steps
            for node in range(nz):
                # 1. Pull XS library data for all 25 burnup points in the library once per node
                # This removes the "float(xs[0])" list comprehension from the inner-most loop
                raw_difc = np.array(getXSlist(xsdict, fa, 'difc', str(node)), dtype=float)
                raw_nufis = np.array(getXSlist(xsdict, fa, 'nufission', str(node)), dtype=float)
                raw_abs = np.array(getXSlist(xsdict, fa, 'absorption', str(node)), dtype=float)
                raw_rem = np.array(getXSlist(xsdict, fa, 'removal', str(node)), dtype=float)

                # 2. Get burnup values for ALL steps at this specific node
                bu_values = bu3d[:, active_fa_idx, node]

                # 3. Vectorized Interpolation: np.interp handles the whole array at once
                temp_gen_xs[0][:, loc, node] = np.interp(bu_values, fabulist, raw_difc[:, 0])
                temp_gen_xs[1][:, loc, node] = np.interp(bu_values, fabulist, raw_difc[:, 1])
                temp_gen_xs[2][:, loc, node] = np.interp(bu_values, fabulist, raw_nufis[:, 0])
                temp_gen_xs[3][:, loc, node] = np.interp(bu_values, fabulist, raw_nufis[:, 1])
                temp_gen_xs[4][:, loc, node] = np.interp(bu_values, fabulist, raw_abs[:, 0])
                temp_gen_xs[5][:, loc, node] = np.interp(bu_values, fabulist, raw_abs[:, 1])
                temp_gen_xs[6][:, loc, node] = np.interp(bu_values, fabulist, raw_rem[:, 0])

                # Store RPF values across all steps
                temp_gen_rpf[:, loc, node] = rpf3d[:, active_fa_idx, node]

            active_fa_idx += 1
        # Collect successful data blocks
        list_outputcore.extend(coreparam)
        list_outputdata.append(core_data)
        list_outputRPF.append(temp_gen_rpf)
        for i in range(7):
            list_branch_data[i].append(temp_gen_xs[i])
    # 3. Final Aggregation and Disk Saving
    if not list_outputRPF:
        raise ValueError("Extraction failed: No valid PARCS data found. Check your .parcs_dep files.")
    # Combine new data with existing .npy files on disk
    # We load them, stack them, and save them.
    # Note: load_or_empty is your helper that returns an empty array if file missing.
    try:
        # Process RPF and Core parameters
        outputRPF = np.vstack((load_or_empty(os.path.join(retrain_path, 'outputRFP.npy'), (0, 81, 16)), 
                               np.vstack(list_outputRPF)))
        outputcore = np.vstack((load_or_empty(os.path.join(retrain_path, 'outputcore.npy'), (0, 2)), 
                                np.array(list_outputcore)))
        outputdata = np.vstack((load_or_empty(os.path.join(retrain_path, 'outputdata.npy'), (0, 4)), 
                                np.array(list_outputdata)))


        np.save(os.path.join(retrain_path, 'outputRFP.npy'), outputRPF)
        np.save(os.path.join(retrain_path, 'outputcore.npy'), outputcore)
        np.save(os.path.join(retrain_path, 'outputdata.npy'), outputdata)

        # Process the 7 XS branches
        for i in range(7):
            filename = f'branchXS_{i+1}.npy'
            current_stacked = np.vstack(list_branch_data[i])
            existing_data = load_or_empty(os.path.join(retrain_path, filename), (0, 81, 16))
            
            final_branch = np.vstack((existing_data, current_stacked))
            np.save(os.path.join(retrain_path, filename), final_branch)
            
            # Explicit cleanup to keep RAM low during large stacks
            del existing_data, final_branch, current_stacked

        print(f"Data extraction complete. Current RPF shape: {outputRPF.shape}")

    except Exception as e:
        print(f"Error during final data save: {e}")
        raise

def load_or_empty(file_path, shape=(0,)):
    """Loads a numpy file if it exists, otherwise returns an empty array."""
    if os.path.exists(file_path):
        return np.load(file_path)
    else:
        return np.empty(shape)

def get_results(parameters, filename, job_failed=False): #!TODO: implement pin power reconstruction.
    """
    Currently supports cycle length, F_q, F_dh, max boron, keff, critical power ratio,
    linear heat generation rate, average planar linear heat generation rate.
    
    Updated by Nicholas Rollins. 09/27/2024
    Updated by Jake Mikouchi. 03/25/2025
    """
    ## Prepare container for results
    results_dict = {}
    for res in ["cycle_length", "pinpowerpeaking", "fdeltah",'pxyz', 'pxy', "max_boron", 
                        "keff_min", "keff_max", "keff_diff", "cpr", "lhgr", "aplhgr", "chfr"]:
        results_dict[res] = {}
        results_dict[res]['value'] = []
        
    if not job_failed:
        ## Read file for parsing
        with open(filename + ".parcs_dpl", "r") as ofile:
            filestr = ofile.read()
        
        ## Split file by section
        res_str = filestr.split('===============================================================================')
        res_str = res_str[-1].split('_______________________________________________________________________________')
        res_str = res_str[0].split('\n')
        
        ## Parse raw values by timestep
        efpd_list = []; boron_list = []; keff_list = []; pxy_list = []; pxyz_list = []; fq_list = []; fdh_list = []; chfr = []
        for i in range(2, len(res_str)-1):
            res_val=res_str[i].split()
            
            efpd_list.append(float(res_val[9]))
            boron_list.append(float(res_val[14]))
            keff_list.append(float(res_val[2]))            
            pxyz_list.append(float(res_val[7]))
            pxy_list.append(float(res_val[6]))
            fdh_list.append(float(res_val[21]))
            fq_list.append(float(res_val[22]))
            chfr.append(float(res_val[23]))
        
        del filestr, res_str, res_val #unload file contents to clean up memory
        
        results_dict["cycle_length"]["value"] = calc_cycle_length(efpd_list,boron_list,keff_list)
        results_dict["pxy"]["value"] = max(pxy_list)
        results_dict["pxyz"]["value"] = max(pxyz_list)
        results_dict["pinpowerpeaking"]["value"] = max(fq_list)
        results_dict["fdeltah"]["value"] = max(fdh_list)
        results_dict["max_boron"]["value"] = max(boron_list)
        results_dict["chfr"]["value"] = min(chfr)
        
        results_dict["keff_min"]["value"] = min(keff_list)
        results_dict["keff_max"]["value"] = max(keff_list)
        results_dict["keff_diff"]["value"] = max(keff_list) - min(keff_list)
        if "cpr" in parameters.keys(): 
            results_dict["cpr"]["value"] = calc_cpr(filename, parameters)
        if "lhgr" in parameters.keys(): 
            results_dict["lhgr"]["value"] = calc_lhgr(fq_list, parameters)
        if "aplhgr" in parameters.keys(): 
            results_dict["aplhgr"]["value"] = calc_aplhgr(filename, parameters)


        ## Correct Boron value if non-critical
        sorted_boron = sorted(boron_list,reverse=True)
        if sorted_boron[0] == sorted_boron[1]: #multiple values exceed maximum value in XS library, which is not reported by PARCS.
            new_max_boron = sorted_boron[0] #initialize variable
            for i in range(len(boron_list)): #!TODO: I think this serves to line up boron_list with keff_list. Could be replaced by index()
                if boron_list[i]== sorted_boron[0]:
                    boron_worth = 10.0 #pcm/ppm; assumed value.
                    excess_rho = (keff_list[i] - 1.0)*10**5 #pcm; excess reactivity
                    excess_boron = excess_rho/boron_worth #ppm
                    max_boron_corrected = sorted_boron[0] + excess_boron
                    if max_boron_corrected > new_max_boron:
                        new_max_boron = max_boron_corrected
            results_dict["max_boron"]["value"] = new_max_boron
    
    else: #job has failed; fill parameters with absurdly negative values.
        results_dict["cycle_length"]["value"] = 0.0
        results_dict["pinpowerpeaking"]["value"] = 10.0
        results_dict["fdeltah"]["value"] = 10.0
        results_dict["pxy"]["value"] = 10.0
        results_dict["pxyz"]["value"] = 10.0
        results_dict["max_boron"]["value"] = 10000
        results_dict["chfr"]["value"] = 0.0
        results_dict["keff_min"]["value"] = 0.0
        results_dict["keff_max"]["value"] = 10.0
        results_dict["keff_diff"]["value"] = 10.0
        results_dict["cpr"]["value"] = 0.0
        results_dict["lhgr"]["value"] = 100.0
        results_dict["aplhgr"]["value"] = 100.0
    
    for param in parameters.keys():
        if param in results_dict:
            parameters[param]['value'] = results_dict[param]["value"]
        #!else: #!TODO: is this practical? It would need to have all the TRACE parameters whitelisted as well.
        #!    if param not in ['cost_fuelcycle','av_fuelenrichment']: #check whitelist
        #!        logger.warning(f"Parameter '{param}' not supported in PARCS343 results parsing.")
    
    return parameters

def calc_cycle_length(efpd,boron,keff):
    if boron[-1]==0.1: #boron went to zero before end of cycle.
        eoc1_ind = 0
        eco2_ind = len(efpd)-1
        for i in range(len(efpd)):
            if boron[i] > 0.1 and boron[i+1] == 0.1:
                eoc1_ind = i
                eco2_ind = i+1
                break
        if eoc1_ind != 0:
            dbor = abs(boron[eoc1_ind]-boron[eoc1_ind-1])
            defpd = abs(efpd[eoc1_ind]-efpd[eoc1_ind-1])
        else:
            dbor = abs(boron[eco2_ind]-boron[eoc1_ind])
            defpd = abs(efpd[eco2_ind]-efpd[eoc1_ind])
        try:
            def_dbor = defpd/dbor
        except ZeroDivisionError:
            def_dbor = 0.0
        eoc = efpd[eoc1_ind] + def_dbor*(boron[eoc1_ind]-boron[eco2_ind]) #linear extrapolation to efpd at boron=0.1
    elif boron[-1]==boron[0]: #true boron exceeds initial guess
        drho_dcb=10 #pcm/ppm
        drho1 = (keff[-2]-1.0)*10**5 #pcm
        cb1= boron[-2] + drho1/drho_dcb #corrected boron concentration
        drho2 = (keff[-1]-1.0)*10**5 #pcm
        cb2= boron[-1] + drho2/drho_dcb #corrected boron concentration
        dbor = abs(cb1-cb2) #ppm
        defpd = abs(efpd[-2]-efpd[-1]) #efpd
        def_dbor = defpd/dbor #efpd/ppm
        eoc = efpd[-1] + def_dbor*(cb2-0.1)
    else: #EOC boron is greater than 0.1
        dbor = abs(boron[-2]-boron[-1])
        defpd = abs(efpd[-2]-efpd[-1])
        def_dbor = defpd/dbor #slope
        eoc = efpd[-1] + def_dbor*(boron[-1]-0.1) #linear extrapolation
    return eoc

def calc_cpr(filename, parameters): #TODO update this to use CHFR output by parcs
    # maximum relative power fraction at each depletion step
    with open(f"{filename}.parcs_out","r") as f:
        lines = f.readlines()
        active_read = False
        peak_assembly_power = []
        for line in lines:
            if " assembly power distribution" in line.lower():
                active_read = True

            if "(" in line.lower() and active_read:
                peak_assembly_power.append(float(line.split()[-1]))
                active_read = False

    # single highest assembly power throughout cycle
    max_ap = max(peak_assembly_power) 

    #determines critical power ratio
    try: 
        cpr =  parameters['cpr']['critical_power'] / max_ap 
    except:
        cpr = 1 / max_ap

    return cpr

def calc_lhgr(fq_list, parameters):
    # max pin power
    max_pp = max(fq_list)

    #determines maximum linear heat generation rate
    lhgr = parameters['lhgr']['linear_power'] * max_pp

    return lhgr

def calc_aplhgr(filename, parameters):

    direct = os.getcwd()
    peakval = 0
    # retrieve average planar lhgr from each assembly
    for i  in os.listdir(direct):
        if os.path.isfile(os.path.join(direct,i)) and "parcs_pin" in i:
            with open(i, "r") as pin_file:
                lines = pin_file.readlines()
                fq = 0
                step = []
                counts = 0
                read = False
                for line in lines:
                    if read:
                        step.append(line.split()[1:])

                    if "Case:" in line and counts == 2:
                        read = True
                        counts = 0  

                    if "Case:" in line and float(line.split()[-1]) == 0.0:
                        try:
                            if counts == 0 and step:
                                pin_count = 1
                                for j in range(len(step[1:-1])):
                                    for k in step[j]:
                                        if float(k) > 0.0:
                                            fq += float(k)
                                            pin_count += 1 

                                fq = fq / pin_count
                                if fq > peakval:
                                    peakval = fq

                        except: 
                            pass

                        step = []
                        read = False
                        counts += 1 

    aplhgr = parameters['aplhgr']['linear_power'] * peakval

    return aplhgr

def prepare_shuffling_map(input, chromosome):
    """
    Prepares the formatted full-core shuffling scheme for the MCYCL block.
    
    Written by Nicholas Rollins. 10/16/2024
    """
    # map with labels that much the format in input.core_dict
    full_core_lattice = deepcopy(input.full_core_locs)
    for i in range(len(full_core_lattice)):
        for j in range(len(full_core_lattice[i])):
            full_core_lattice[i][j] = full_core_lattice[i][j].replace('-','')

    # array to hold the final map for printing
    soln_full_core_lattice = deepcopy(full_core_lattice)
    soln_labels_list = []
    for key in input.core_dict.keys():
        if key[0] != "R":
            soln_labels_list.append(key)        

    # fill map with shuffling scheme
    for i in range(len(chromosome)):
        labels = [soln_labels_list[i]] #which loc/FA we're pulling from
        labels.extend(input.core_dict[labels[0]]['Symmetric_Assemblies'])
        try:
            source_labels = [soln_labels_list[chromosome[i][1]]]
            source_labels.extend(input.core_dict[source_labels[0]]['Symmetric_Assemblies'])
            tags = []
            for loc in source_labels:
                tags.append(loc[0]+'-'+loc[1:]) #value to print in loc
        except TypeError:
            for fueltype in input.tag_list['fuel']:
                if fueltype[1] == chromosome[i][1]:
                    tags = [' -'+fueltype[0]]*len(labels)
                    break

        for idx in range(len(labels)):
            for irow in range(len(full_core_lattice)):
                for jcol in range(len(full_core_lattice[irow])):
                    if full_core_lattice[irow][jcol] == labels[idx]:
                        soln_full_core_lattice[irow][jcol] = tags[idx]
    
    return soln_full_core_lattice

def eq_cycle_convergence(input, solution, filename, parcscmd, walltime):
    boc_exp = input.boc_exposure
    conv_list = [[],[]] #track convergence
    skip_convwrite = False
    ## fetch best cycle from previous attempt
    depfiles_list = []
    for file in os.listdir('./'):
        if '.parcs_cyc-' in file:
            depfiles_list.append(file)
    if not depfiles_list:
        raise ValueError("PARCS failed without generating any depletion results.")
    if os.path.getsize(depfiles_list[-1]) < 20000: #if file is too small the cycle didn't initialize
        lastcycle_dep = depfiles_list[-2]
    else:
        lastcycle_dep = depfiles_list[-1]
    ## reattempt convergence
    convergence_attempts = 0
    while convergence_attempts < 8: # number of attempts to make
        convergence_attempts += 1
    ## fetch best cycle from previous attempt
        depfiles_list = []
        for file in os.listdir('./'):
            if '.parcs_cyc-' in file:
                depfiles_list.append(file)
        if os.path.getsize(depfiles_list[-1]) < 20000: #if file is too small the cycle didn't initialize
            lastcycle_dep = depfiles_list[-2]
            os.replace(depfiles_list[-2],'restart_exp.dep')
        else:
            lastcycle_dep = depfiles_list[-1]
            os.replace(depfiles_list[-1],'restart_exp.dep')
        os.system("rm *.parcs_cyc-*") #delete old cycle results in case they don't get overwritten
    ## Update convergence tracking list
        if not skip_convwrite:
            conv_list[0].append(float(boc_exp))
            conv_list[1].append(int(lastcycle_dep[-2:]))
        else:
            skip_convwrite = False
    ## decide restart pathway
        if int(lastcycle_dep[-2:]) >= 5:
            skip_convwrite = True
            #restart from the new file
            logger.debug(f"Job {solution.name} has failed to converge {convergence_attempts} time(s). Retrying from cycle {int(lastcycle_dep[-2:])}...")
        ## edit inp file
            with open(filename, 'r+') as file:
                lines = file.readlines()  # Read all lines
                for i, line in enumerate(lines):
                    if line.strip().startswith("INP_HST"):
                        line = line.replace("'./boc_exp.dep' -2","'./restart_exp.dep' 1")
                        lines[i] = line # Update the line in the list
                # Move back to the start of the file and truncate to overwrite
                file.seek(0)
                file.writelines(lines)
                file.truncate()  # Ensures any remaining old content is removed if file size decreases
        else:
            #restart with new boc exposure
            boc_exp = next_binary_search(conv_list) #try a new boc exposure
            logger.debug(f"Job {solution.name} has failed to converge {convergence_attempts} time(s). Retrying with a BOC exposure of {boc_exp} GWd/MTU...")
        ## rewrite boc_exp.dep file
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
                                depfile.write('{:.3f}'.format(boc_exp).rjust(8))
                            depfile.write('\n')
                        depfile.write('\n')
                        columncount = 0
                ## write rows for leftover columns
                if columncount!= 0:
                    depfile.write('\n')
                    for j in range(input.number_axial-2,0,-1): #iterate in reverse; assume 1 node each top and bottom reflectors.
                        depfile.write(' '+str(j).ljust(3))
                        for k in range(columncount):
                            depfile.write('{:.3f}'.format(boc_exp).rjust(8))
                        depfile.write('\n')
                    depfile.write('\n')
                depfile.write(' END STEP\n')
        ## edit inp file
            with open(filename, 'r+') as file:
                lines = file.readlines()  # Read all lines
                for i, line in enumerate(lines):
                    if line.strip().startswith("INP_HST"):
                        line = line.replace("'./restart_exp.dep' 1","'./boc_exp.dep' -2")
                        lines[i] = line # Update the line in the list
                # Move back to the start of the file and truncate to overwrite
                file.seek(0)
                file.writelines(lines)
                file.truncate()  # Ensures any remaining old content is removed if file size decreases
        
        #try again with new starting point
        output = subprocess.check_output([parcscmd, filename], stderr=STDOUT, timeout=walltime) #wait until calculation finishes
    if 'Finished' in str(output): #job completed
        logger.debug(f"Job {solution.name} completed successfully in PARCSv343.")
        solution.parameters = get_results(solution.parameters, solution.name)
    else:
        logger.warning(f"Job {solution.name} has failed!")
        solution.parameters = get_results(solution.parameters, solution.name, job_failed=True)
    
    return solution.parameters

def next_binary_search(search_list):
    """
    Find the next value to try in a binary search.
    
    search_list = list; should contain 2 arrays, the first continuing the already tried
                x values and the second should try the resulting y values.
    
    Written by Nicholas Rollins. 11/11/2024
    """
    #lower and upper bounds
    lower_bound = 0.0
    upper_bound = 25.0
    
    # Sort the lists by the elements of the first list
    x_list, y_list = zip(*sorted(list(zip(search_list[0], search_list[1])), key=lambda a: a[0]))
    if int(lower_bound) not in [int(x) for x in x_list]:
        return lower_bound
    elif int(upper_bound) not in [int(x) for x in x_list]:
        return upper_bound

    best_index = y_list.index(max(y_list))
    x1 = x_list[best_index] # get best x from index of best y
    if best_index == 0:
        x2 = x_list[best_index+1]
    elif best_index == len(x_list)-1:
        x2 = x_list[best_index-1]
    else:
        x2 = x_list[best_index+1] if y_list[best_index+1] > y_list[best_index-1] else x_list[best_index-1]

    if x1 >= x2:
        return float(x1 - (x1-x2)/2)
    else:
        return float(x2 - (x2-x1)/2)
    

## function to get EXPOSURE each step for surrogate 

def getLP(inpfile):
    """
    Extract LPs from input
    
    :param inpfile: inputfile path
    """
    with open(inpfile,'r') as f:
        txt = f.readlines()
    for i,line in enumerate(txt):
        if line.find("GEO_DIM")>=0:
            coresize = int(float(line.split()[1]))
        elif line.find('RAD_CONF')>=0:
            st = i+1
            break
    LPs=''
    for ii in range(st, st+coresize):
        LPs+=txt[ii]
    LPs = "".join(LPs).strip().split()

    return LPs

def getLPs_cyc(ofile):
    """
    Extract LPs from cycle file in PARCS in case of multi-cycle calculation
    
    :param ofile: outputfile path
    """
    with open(ofile,'r') as f:
        txt = f.readlines()
    for i,line in enumerate(txt):
        if line.find("Assembly Type Layout")>=0:
            st=i+2
            coresize = len(txt[st].strip().split())
            break
    LPs=''
    for ii in range(st, st+coresize):
        ## add '00' if not equal to xore size
        temp = txt[ii]
        parts = temp.strip().split()
        linenew = ' '.join(parts + ['00'] * (9 - len(parts)))
        LPs+=linenew+'\n'
    LPs = "".join(LPs).strip().split()

    return LPs

def get_boron_cycle(ofile):
    """
    Get boron and cycle at all burn up step 
    
    :param ofile: depletion file 
    """
    with open(ofile,'r') as f:
        txt = f.readlines()
    bo_cyc = []
    key = 'PT   RE     Keff '
    for i,line in enumerate(txt):
        if line.find(key)>=0:
            temp = line.split()
            bor_idx = temp.index("ppm")
            cyc_idx = temp.index("Days")
            val = txt[i+1].split()
            bo_cyc.append([float(val[bor_idx]), float(val[cyc_idx])])
    return bo_cyc

def get_burnup_17(ofile,FULL_CORE=False):
    '''
    3D burnup from PARCS .dep output files
    Some geometry predefined parameters are required.
    '''
    nfa=56
    z_id=[2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17]
    nz=len(z_id)
    refl_id=[9,18,27,36,44,45,53,60,61,66,67,68,69,70,71,72,73]
    if FULL_CORE:
        refl_id=[1,2,3,4,5,6,7,8,9,10,11,12,
                    20,21,22,23,24,
                    36,37,38,
                    52,53,54,
                    68,69,70,
                    86,87,
                    103,104,
                    120,121,
                    137,138,
                    154,155,
                    171,172,
                    188,189,190,
                    204,205,206,
                    220,221,222,
                    234,235,236,237,238,
                    246,247,248,249,250,251,252,253,254,255,256,257]
    with open(ofile,'r') as f:
        txt = f.readlines()
    alldeplines = []
    k_sta = 'EXP 3D MAP'
    k_end = ' I_D 2D MAP'
    for i,line in enumerate(txt):
        if line.find(k_sta)>=0:
            i_sta = i+1
        if line.find(k_end)>=0:
            i_end = i-1
            depline = [txt[ii] for ii in range(i_sta, i_end+1)]
            depline = "".join(depline)
            alldeplines.append(depline)
    nbu=len(alldeplines)
    bu_3d=np.zeros((nbu,nfa,nz))
    for bu,step in enumerate(alldeplines):
        txt_dep=step.split('\n')
        txt_dep=list(filter(lambda a: a != '', txt_dep))
        txt_dep=list(filter(lambda a: a != ' ', txt_dep))
        asb_counter=0
        fasb_counter=0
        ifass = 0
        iass = 0
        for i in range(1,len(txt_dep)):
            line_dep = txt_dep[i].split()
            if line_dep[0]=='k':
                asb_counter=copy.deepcopy(iass)
                fasb_counter=copy.deepcopy(ifass)
            elif int(line_dep[0]) not in z_id: 
                pass
            else:
                iz = z_id[-1] - int(line_dep[0])
                ifass = copy.deepcopy(fasb_counter)
                iass = copy.deepcopy(asb_counter)
                for j in range(1,len(line_dep)):
                    iass +=1
                    if iass in refl_id:
                        pass
                    else:
                        ifass +=1
                        val = float(line_dep[j])
                        bu_3d[bu, ifass-1, iz]=val
    
    return bu_3d

def get_rpf_17(ofile,FULL_CORE=False):
    '''
    3D RPF from PARCS .dep output files
    Some geometry predefined parameters are required.
    '''
    nfa=56
    z_id=[2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17]
    nz=len(z_id)
    refl_id=[9,18,27,36,44,45,53,60,61,66,67,68,69,70,71,72,73]
    if FULL_CORE:
        refl_id=[1,2,3,4,5,6,7,8,9,10,11,12,
                    20,21,22,23,24,
                    36,37,38,
                    52,53,54,
                    68,69,70,
                    86,87,
                    103,104,
                    120,121,
                    137,138,
                    154,155,
                    171,172,
                    188,189,190,
                    204,205,206,
                    220,221,222,
                    234,235,236,237,238,
                    246,247,248,249,250,251,252,253,254,255,256,257]
    with open(ofile,'r') as f:
        txt = f.readlines()
    alldeplines = []
    k_sta = ' RPF 3D MAP'
    k_end = ' EXP 2D MAP'
    for i,line in enumerate(txt):
        if line.find(k_sta)>=0:
            i_sta = i+1
        if line.find(k_end)>=0:
            i_end = i-1
            depline = [txt[ii] for ii in range(i_sta, i_end+1)]
            depline = "".join(depline)
            alldeplines.append(depline)
    nbu=len(alldeplines)
    rpf_3d=np.zeros((nbu,nfa,nz))
    for bu,step in enumerate(alldeplines):
        txt_dep=step.split('\n')
        txt_dep=list(filter(lambda a: a != '', txt_dep))
        txt_dep=list(filter(lambda a: a != ' ', txt_dep))
        asb_counter=0
        fasb_counter=0
        ifass = 0
        iass = 0
        for i in range(1,len(txt_dep)):
            line_dep = txt_dep[i].split()
            if line_dep[0]=='k':
                asb_counter=copy.deepcopy(iass)
                fasb_counter=copy.deepcopy(ifass)
            elif int(line_dep[0]) not in z_id: 
                pass
            else:
                iz = z_id[-1] - int(line_dep[0])
                ifass = copy.deepcopy(fasb_counter)
                iass = copy.deepcopy(asb_counter)
                for j in range(1,len(line_dep)):
                    iass +=1
                    if iass in refl_id:
                        pass
                    else:
                        ifass +=1
                        val = float(line_dep[j])
                        rpf_3d[bu, ifass-1, iz]=val
    return rpf_3d

def get_burnup_15(ofile,FULL_CORE=False):
    '''
    3D burnup from PARCS .dep output files
    Some geometry predefined parameters are required.
    '''
    nfa=47
    z_id=[2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17]
    nz=len(z_id)
    refl_id=[9, 18, 26, 27, 35, 42, 43, 49, 50, 55, 56, 59, 60, 61, 62, 63, 64]
    if FULL_CORE:
        refl_id=[1,2,3,4,5,6,7,8,9,10,11,12,
                    20,21,22,23,24,
                    36,37,38,
                    52,53,54,
                    68,69,70,
                    86,87,
                    103,104,
                    120,121,
                    137,138,
                    154,155,
                    171,172,
                    188,189,190,
                    204,205,206,
                    220,221,222,
                    234,235,236,237,238,
                    246,247,248,249,250,251,252,253,254,255,256,257]
    with open(ofile,'r') as f:
        txt = f.readlines()
    alldeplines = []
    k_sta = 'EXP 3D MAP'
    k_end = ' I_D 2D MAP'
    for i,line in enumerate(txt):
        if line.find(k_sta)>=0:
            i_sta = i+1
        if line.find(k_end)>=0:
            i_end = i-1
            depline = [txt[ii] for ii in range(i_sta, i_end+1)]
            depline = "".join(depline)
            alldeplines.append(depline)
    nbu=len(alldeplines)
    bu_3d=np.zeros((nbu,nfa,nz))
    for bu,step in enumerate(alldeplines):
        txt_dep=step.split('\n')
        txt_dep=list(filter(lambda a: a != '', txt_dep))
        txt_dep=list(filter(lambda a: a != ' ', txt_dep))
        asb_counter=0
        fasb_counter=0
        ifass = 0
        iass = 0
        for i in range(1,len(txt_dep)):
            line_dep = txt_dep[i].split()
            if line_dep[0]=='k':
                asb_counter=copy.deepcopy(iass)
                fasb_counter=copy.deepcopy(ifass)
            elif int(line_dep[0]) not in z_id: 
                pass
            else:
                iz = z_id[-1] - int(line_dep[0])
                ifass = copy.deepcopy(fasb_counter)
                iass = copy.deepcopy(asb_counter)
                for j in range(1,len(line_dep)):
                    iass +=1
                    if iass in refl_id:
                        pass
                    else:
                        ifass +=1
                        val = float(line_dep[j])
                        bu_3d[bu, ifass-1, iz]=val
    
    return bu_3d

def get_rpf_15(ofile,FULL_CORE=False):
    '''
    3D RPF from PARCS .dep output files
    Some geometry predefined parameters are required.
    '''
    nfa=47
    z_id=[2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17]
    nz=len(z_id)
    refl_id=[9, 18, 26, 27, 35, 42, 43, 49, 50, 55, 56, 59, 60, 61, 62, 63, 64]
    if FULL_CORE:
        refl_id=[1,2,3,4,5,6,7,8,9,10,11,12,
                    20,21,22,23,24,
                    36,37,38,
                    52,53,54,
                    68,69,70,
                    86,87,
                    103,104,
                    120,121,
                    137,138,
                    154,155,
                    171,172,
                    188,189,190,
                    204,205,206,
                    220,221,222,
                    234,235,236,237,238,
                    246,247,248,249,250,251,252,253,254,255,256,257]
    with open(ofile,'r') as f:
        txt = f.readlines()
    alldeplines = []
    k_sta = ' RPF 3D MAP'
    k_end = ' EXP 2D MAP'
    for i,line in enumerate(txt):
        if line.find(k_sta)>=0:
            i_sta = i+1
        if line.find(k_end)>=0:
            i_end = i-1
            depline = [txt[ii] for ii in range(i_sta, i_end+1)]
            depline = "".join(depline)
            alldeplines.append(depline)
    nbu=len(alldeplines)
    rpf_3d=np.zeros((nbu,nfa,nz))
    for bu,step in enumerate(alldeplines):
        txt_dep=step.split('\n')
        txt_dep=list(filter(lambda a: a != '', txt_dep))
        txt_dep=list(filter(lambda a: a != ' ', txt_dep))
        asb_counter=0
        fasb_counter=0
        ifass = 0
        iass = 0
        for i in range(1,len(txt_dep)):
            line_dep = txt_dep[i].split()
            if line_dep[0]=='k':
                asb_counter=copy.deepcopy(iass)
                fasb_counter=copy.deepcopy(ifass)
            elif int(line_dep[0]) not in z_id: 
                pass
            else:
                iz = z_id[-1] - int(line_dep[0])
                ifass = copy.deepcopy(fasb_counter)
                iass = copy.deepcopy(asb_counter)
                for j in range(1,len(line_dep)):
                    iass +=1
                    if iass in refl_id:
                        pass
                    else:
                        ifass +=1
                        val = float(line_dep[j])
                        rpf_3d[bu, ifass-1, iz]=val
    return rpf_3d

def getXSlist(xsdict,fatype,xstype,axialnode):
    bukeys=xsdict[fatype].keys()
    xsval = [xsdict[fatype][key][xstype][axialnode] for key in bukeys]
    return xsval

def get_core_data(dplfile):
    '''
    Get cycle length, CBC, Fq,Fd for retrain purpose
    '''
    with open(dplfile) as ofile:
        filestr = ofile.read()
        
    ## Split file by section
    res_str = filestr.split('===============================================================================')
    res_str = res_str[-1].split('_______________________________________________________________________________')
    res_str = res_str[0].split('\n')
    
    ## Parse raw values by timestep
    efpd_list = []; boron_list = []; keff_list = []; pxy_list = []; pxyz_list = []; fq_list = []; fdh_list = []; chfr = []
    for i in range(2, len(res_str)-1):
        res_val=res_str[i].split()
        
        efpd_list.append(float(res_val[9]))
        boron_list.append(float(res_val[14]))
        keff_list.append(float(res_val[2]))            
        pxyz_list.append(float(res_val[7]))
        pxy_list.append(float(res_val[6]))
        fdh_list.append(float(res_val[21]))
        fq_list.append(float(res_val[22]))
        chfr.append(float(res_val[23]))
    cycle = calc_cycle_length(efpd_list,boron_list,keff_list)
    cbc = max(boron_list)
    fq = max(fq_list)
    fd = max(fdh_list)
    return np.array([cycle,cbc,fq,fd])

