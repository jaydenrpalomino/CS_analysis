########################################################
#   proton scalers accounts for time spent by the 
#   sample in the beam and the fluctuating beam 
#   currents while taking measurements
#   JRP
########################################################


import ROOT
from ROOT import TFile
import yaml
import re
from colorama import Fore, Style, init
from get_directory import save_yaml
from get_run_ranges import get_run_ranges

def protonscalers(yaml_file, primaryelement, primaryisotope, subisotope, backg_sample, primaryisotope_handled):
    init(autoreset = True) # for coloring output
    threshold_runs_primary = []
    threshold_runs_subisotope = []
    threshold_runs_backg = []
    primary_scalers = []
    subisotope_scalers = []
    backg_scalers = []


    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)

    
    yearofdata = info['yearofdata']
    backg_sample = info[f'year{yearofdata}']['backg_sample']

    pathtofile = info[f'year{yearofdata}']['filepaths']['pathtofiles_forprotonscalers']
    infile = ""

    hist_prefix = info[f'year{yearofdata}']['histnames']['stage0prefix']
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage0suffix']


    # get run numbers from yaml
    # run numbers are dealt with differently depending on whether the primary and subisotope are the same
    [startrun_prim, endrun_prim, startrun_sub, endrun_sub] = get_run_ranges(primaryelement, primaryisotope, subisotope, primaryisotope_handled)
    
            

    #print(startrun_sub, endrun_sub)
    #startrun_sub1 = [116417, 116615]  # 2019 data for Cd 111
    #endrun_sub1 =   [116443, 116631]  # 2019 data for Cd 111

    #startrun_sub0 = [116389, 116586]  # 2019 data for Cd 110
    #endrun_sub0 =   [116414, 116603]  # 2019 data for Cd 110

    startrun_backgscat = info[f'year{yearofdata}']['runnums'][f'startrun_{backg_sample}'] 
    endrun_backgscat = info[f'year{yearofdata}']['runnums'][f'endrun_{backg_sample}'] 

    primary_proton_scaler_total = 0
    primary_proton_scaler = 0
    subisotope_proton_scaler_total = 0
    subisotope_proton_scaler = 0
    backgscat_proton_scaler = 0
    backgscat_proton_scaler_total = 0
    


    ratio = 0.0

    count_threshold = info[f'year{yearofdata}']['protonscalers_countthreshold']



    for j in range(len(startrun_prim)):
        for i in range(startrun_prim[j], endrun_prim[j]+1):
            infile = pathtofile + hist_prefix + str(i) + hist_suffix
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")
            primary_proton_scaler = hScaler.GetBinContent(6)
            if primary_proton_scaler >= count_threshold:
                primary_scalers.append(primary_proton_scaler)
                primary_proton_scaler_total += primary_proton_scaler
                threshold_runs_primary.append(i) 
            rootfiles.Close()

    for j in range(len(startrun_sub)):
        for i in range(startrun_sub[j], endrun_sub[j]+1):
            infile = pathtofile + hist_prefix + str(i) + hist_suffix
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")            
            subisotope_proton_scaler = hScaler.GetBinContent(6)
            if subisotope_proton_scaler >= count_threshold:
                subisotope_scalers.append(subisotope_proton_scaler)
                subisotope_proton_scaler_total += subisotope_proton_scaler
                threshold_runs_subisotope.append(i)
            rootfiles.Close()


    for j in range(len(startrun_backgscat)):
        for i in range(startrun_backgscat[j], endrun_backgscat[j]+1):
            infile = pathtofile + hist_prefix + str(i) + hist_suffix
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")            
            backgscat_proton_scaler = hScaler.GetBinContent(6)
            if backgscat_proton_scaler >= count_threshold:
                backg_scalers.append(backgscat_proton_scaler)
                backgscat_proton_scaler_total += backgscat_proton_scaler
                threshold_runs_backg.append(i)
            rootfiles.Close()
    
    #print(f"{primaryelement}{primaryisotope} threshold runs: ", threshold_runs_primary)
    #print(f"{primaryelement}{subisotope} threshold runs: ", threshold_runs_subisotope)
    #print(f"{backg_sample} threshold runs: ")
    if info['primary_and_subisotope_same'] == False:
        with open(f"threshold_runs_{primaryelement}{primaryisotope}_{yearofdata}.txt","w+") as output:
            for index in range(len(threshold_runs_primary)):
                output.write(f'{threshold_runs_primary[index]} {primary_scalers[index]}\n')
        with open(f"threshold_runs_{primaryelement}{subisotope}_{yearofdata}.txt","w+") as output:
            for index in range(len(threshold_runs_subisotope)):
                output.write(f'{threshold_runs_subisotope[index]} {subisotope_scalers[index]}\n')
        with open(f"threshold_runs_{backg_sample}_{yearofdata}.txt", "w+") as output:
            for index in range(len(threshold_runs_backg)):
                output.write(f'{threshold_runs_backg[index]} {backg_scalers[index]}\n')
    else:
        with open(f"threshold_runs_{primaryelement}{primaryisotope}_primary_{yearofdata}.txt","w+") as output:
            for index in range(len(threshold_runs_primary)):
                output.write(f'{threshold_runs_primary[index]} {primary_scalers[index]}\n')
        with open(f"threshold_runs_{primaryelement}{subisotope}_subisotope_{yearofdata}.txt","w+") as output:
            for index in range(len(threshold_runs_subisotope)):
                output.write(f'{threshold_runs_subisotope[index]} {subisotope_scalers[index]}\n')
        with open(f"threshold_runs_{backg_sample}_{yearofdata}.txt", "w+") as output:
            for index in range(len(threshold_runs_backg)):
                output.write(f'{threshold_runs_backg[index]} {backg_scalers[index]}\n')

    ratio = float(primary_proton_scaler_total) / float(subisotope_proton_scaler_total) 
    print(Fore.GREEN + f"\nObtained Proton Scaler Ratio: {ratio} \n")
    return ratio
            

            

