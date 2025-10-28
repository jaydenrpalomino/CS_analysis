########################################################
#   run_analysis.py is the 'main' file for
#   LANSCE data analysis →  see yaml file
#   analysis_config.yml for analysis settings and parameters
#   
#   JRP
########################################################


import ROOT
import sys
import os
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from colorama import Fore, Style, init
from protonscalers import protonscalers
from yieldsubtract import yieldsubtract
from sum_hists import sum_hists_primary
from sum_hists import sum_hists_subisotope
from sum_hists import sum_hists_backg
from backg_subtract import backg_subtract
from get_directory import get_directory
from get_directory import save_yaml
from beammonitors import beammonitors
import yaml




def run_analysis():
    init(autoreset = True) # for coloring output

    # First argument given on command line is an integer for the Cadmium isotope we want to use as the primary analysis
    # All other arguments will be used for subtraction from the primary analysis isotope
    if len(sys.argv) < 3:
        print("Proper usage is:  run_analysis.py elementsymbol(Cd) primary# sub# sub#  ...(at least 3 arguments required) ") ### make more general so that it can be as many subisotopes as user wants
        exit(-1)

    # name of yaml file containing analysis metadata
    yaml_file = 'analysis_config.yml'
    
    # open and read yaml file
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    

    # Read in primary element symbol
    primaryelement = str(sys.argv[1])
    # Read in primary isotope number
    primaryisotope = int(sys.argv[2])

 
    
   
    
    print("\n************************* BEGINNING ANALYSIS *************************\n")
    analysis_start_time = time.perf_counter()
    print("primary analysis of nucleus:", primaryelement, primaryisotope)

    # Read in subordinate isotopes
    subisotope = []
    for i in range(3, len(sys.argv)):
        subisotope.append(int(sys.argv[i]))

    if len(subisotope)>0:
        info['primary_and_subisotope_same'] = primaryisotope == subisotope[0]
        for i in range(len(subisotope)):
            print("subordinate analysis of nucleus:", primaryelement, subisotope[i])
    else:
        info['primary_and_subisotope_same'] == False
    
    save_yaml(yaml_file, info)

    
    yearofdata = info['yearofdata']
    backg_sample = info[f'year{yearofdata}']['backg_sample'] # backg_sample ==> Pb208, etc.
    

    

    if info['do_yield_subtraction'] == True or info['do_backg_subtraction'] == True:
        start_time = time.perf_counter()
        ratios = [] # uses protonscalers()  function
        primaryisotope_handled = False # used to ensure primary isotope information not asked for repetitively in loop
        for i in range(len(subisotope)):
            ratios.append(protonscalers(yaml_file, primaryelement, primaryisotope, subisotope[i],backg_sample, primaryisotope_handled)) #proton scalers needed for subtraction
            primaryisotope_handled = True
        end_time = time.perf_counter()
        print(f"Proton Scaler -- Time Elapsed: {end_time - start_time:.6f} seconds")
    
        #sum histograms
            
        with open(yaml_file,'r') as file:
            info = yaml.safe_load(file)   
        

        if info['sumhists_settings']['sumhists_primary'] == True:
            print("\n\n******************** SUMMING PRIMARY HISTOGRAMS  *************************\n\n")
            start_time = time.perf_counter()
            sum_hists_primary(yaml_file, primaryelement, primaryisotope)
            end_time = time.perf_counter()
            print(f"Sum Hists Primary -- Time Elapsed: {end_time - start_time:.6f} seconds")
            info['sumhists_settings']['sumhists_primary'] == False # to avoid summing again later if doing multiple analyses 
        
        if info['sumhists_settings']['sumhists_subisotope'] == True:
            print("\n\n******************** SUMMING SUBISOTOPE HISTOGRAMS  *************************\n\n")
            start_time = time.perf_counter()
            sum_hists_subisotope(yaml_file, primaryelement, subisotope)
            end_time = time.perf_counter()
            print(f"Sum Hists Subisotope -- Time Elapsed: {end_time - start_time:.6f} seconds")

        
        if info['sumhists_settings']['sumhists_backg'] == True:
            start_time = time.perf_counter()
            print("\n\n******************** SUMMING BACKGROUND HISTOGRAMS  *************************\n\n")
            sum_hists_backg(yaml_file, backg_sample)
            end_time = time.perf_counter()
            print(f"Sum Hists Background -- Time Elapsed: {end_time - start_time:.6f} seconds")

    
        print("******************** READING IN HISTOGRAMS  *************************\n")   
        start_time = time.perf_counter()  
        with open(yaml_file,'r') as file:
            info = yaml.safe_load(file)
        subfilepath = {}
        if info['primary_and_subisotope_same'] == False:
            key_path = f'sumfilepath_{primaryelement}{primaryisotope}'
        else:
            key_path = f'sumfilepath_{primaryelement}{primaryisotope}_subset1'
        primfilepath = str(get_directory(yearofdata, info, key_path, yaml_file, 'get_summed_hists'))
        #print(f"primfilepath: {primfilepath} \n")
    
    
        for i in range(len(subisotope)):
            if info['primary_and_subisotope_same'] == False:
                key_path = f'sumfilepath_{primaryelement}{subisotope[i]}'
            else:
                key_path = f'sumfilepath_{primaryelement}{subisotope[i]}_subset2'
            subfilepath[i] = str(get_directory(yearofdata, info, key_path, yaml_file, 'get_summed_hists'))
            #print(f"subfilepath: {subfilepath[i]} \n")
                                
        key_path = f'sumfilepath_{backg_sample}'
        backg_filepath = str(get_directory(yearofdata, info, key_path, yaml_file, 'get_summed_hists'))

        # getting histograms
        #### takes up too much memory; need to open each hist in each function and not all at once!
        '''primaryname = primaryelement + str(primaryisotope)
        primaryhistname = primaryname + "_En_Etot_Mcl"'''
        #primaryhist = ROOT.TH3D(primaryhistname, f"Histogram for {primaryname}")
        '''primaryhist = ROOT.TH3D()'''

        '''subhistograms = {}
        subname = []
        for i in range(len(subisotope)):
            subname.append(primaryelement+str(subisotope[i]))
            #subhistname = subname[i] + "_En_Etot_Mcl"
            #subhistograms[i] = ROOT.TH3D(subhistname, f"Histogram for {i}")
            subhistograms[i] = ROOT.TH3D()'''

    

        '''primary_file = ROOT.TFile(primfilepath)
        sub_file = []
        for i in range(len(subisotope)):
            sub_file_temp = ROOT.TFile(subfilepath[i])
            sub_file.append(sub_file_temp)'''


        #### takes up too much memory; need to open each hist in each function and not all at once!
        # get primary 3d histogram
        '''hist3D_primary = primary_file.Get("En_Etot_Mcl")
        print(Fore.GREEN + f"primary 3D histogram for {primaryname} is loaded \n" )'''

        # get sub isotope 3d histograms
        '''hist3D_subisotope = {}
        for i in range(len(subisotope)):
            hist3D_subisotope[i] = sub_file[i].Get("En_Etot_Mcl")
            print(Fore.GREEN + f"subordinate isotope 3D histogram for {subname[i]} is loaded \n" )'''
        '''if hist3D_primary.GetEntries()>0:
            print(f"Primary histogram has {hist3D_primary.GetEntries()} entries.")
        else:
            print("Primary histogram has no entries.")'''


        # see which contaminants are being subtracted out of all possible
        all_isotopes = info[f'year{yearofdata}'][f'all_{primaryelement}_isotopes']
        selected_contaminants = [str(iso) for iso in all_isotopes if iso != primaryisotope and iso in subisotope]

        # Create a string with underscores.
        contaminants = "_".join(selected_contaminants)

        # Compare against the full list of possible contaminants (all isotopes except the primary)
        full_contaminants = [str(iso) for iso in all_isotopes if iso != primaryisotope]
        if info['primary_and_subisotope_same'] == False:
            # if subtracting all or some contaminants, make unique output file so not to overwrite
            if set(selected_contaminants) == set(full_contaminants):
                key_path = f'contam_subtr_{primaryelement}{primaryisotope}'
                contam_subtr_txtoutputfile = f"yieldsubtract_output_{primaryelement}{primaryisotope}_{yearofdata}.txt"
            else:
                key_path = f'contam_subtr_{primaryelement}{primaryisotope}_minus_{contaminants}'
                if info['subtraction_settings']['use_scalefactor'] == True:
                    contam_subtr_txtoutputfile = f"yieldsubtract_output_{primaryelement}{primaryisotope}_minus_{contaminants}_{yearofdata}.txt"
                else:
                    contam_subtr_txtoutputfile = f"yieldsubtract_output_{primaryelement}{primaryisotope}_minus_{contaminants}_{yearofdata}_noscalefactor.txt"

        else:
            key_path = f'self_subtr_{primaryelement}{primaryisotope}'
            contam_subtr_txtoutputfile = f"selfsubtract_output_{primaryelement}{primaryisotope}_{yearofdata}.txt"
        contam_subtr_filepath = str(get_directory(yearofdata, info, key_path, yaml_file, 'contam_subtr'))
        print(Fore.MAGENTA + f"contamsubtr filepath: {contam_subtr_filepath}")
        print(Fore.MAGENTA + f"contamsubtr output txt file: {contam_subtr_txtoutputfile}\n")
        end_time = time.perf_counter()
        print(f"Get File Paths -- Time Elapsed: {end_time - start_time:.6f} seconds")
    
    # contaminant subtraction
    if info['do_yield_subtraction'] == True:
        yieldsubtract(yaml_file, primfilepath, subfilepath, primaryelement, primaryisotope, subisotope, ratios, contam_subtr_filepath, contam_subtr_txtoutputfile)
        print(Fore.BLUE + "Contaminant subtraction is complete.")
        #yieldsubt_fout.Write()
    
    # background subtraction
    if info['do_backg_subtraction'] == True:
        backg_file = ROOT.TFile(backg_filepath)
        hist3D_backg = backg_file.Get("En_Etot_Mcl")
        if hist3D_backg.GetEntries() == 0:
            print(Fore.RED + "Background histogram has no entries.")

        contamsubtract_path = ROOT.TFile(contam_subtr_filepath)
        hprimary_subtract = contamsubtract_path.Get("hprimary_subtract")
        hprimary = contamsubtract_path.Get("hprimary")

        if not hprimary_subtract:
            print(Fore.RED + f"ERROR: hprimary_subtract not found in file {contam_subtr_filepath}.")
            print("Keys in file:")
            contamsubtract_path.ls()
            sys.exit(1)
        backg_subtract(yaml_file, hprimary, hprimary_subtract,primaryelement,primaryisotope,hist3D_backg)
        print(Fore.BLUE + "Background subtraction is complete.")
    
    # beam monitor analysis 
    if info['do_beammonitor_analysis'] == True:
        if info['sumhists_settings']['sumhists_primary'] == True:
            print("\n\n******************** SUMMING PRIMARY HISTOGRAMS  *************************\n\n")
            start_time = time.perf_counter()
            sum_hists_primary(primaryelement, primaryisotope, subisotope)
            end_time = time.perf_counter()
            print(f"Sum Hists Primary -- Time Elapsed: {end_time - start_time:.6f} seconds")
        beammonitors(yaml_file, primaryelement, primaryisotope)

    if info['do_Au_normalization'] == True:
        Au_sumfile = info[f'year{yearofdata}']['filepaths']['sumfilepath_Au197']
        outfile = info[f'year{yearofdata}']['filepaths']['']
        norm_Au(yaml_file, Au_sumfile, outfile,)

    if info['do_yield_subtraction'] == True or info['do_backg_subtraction'] == True or info['do_beammonitor_analysis'] == True:
        print(Fore.BLUE+ "Analysis complete.")
        analysis_end_time = time.perf_counter()
        print(f"Elapsed time: {analysis_end_time - analysis_start_time:.4f} seconds")
    else:
        print(Fore.BLUE + "Code execution complete. No analysis was performed.")
        analysis_end_time = time.perf_counter()
        print(f"Elapsed time: {analysis_end_time - analysis_start_time:.4f} seconds")
    
if __name__ == "__main__":
    run_analysis()

