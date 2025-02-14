import ROOT
from ROOT import TFile
import yaml
import re
import ast

def protonscalers(primaryelement, primaryisotope, subisotope, backg_sample):
    threshold_runs_primary = []
    threshold_runs_subisotope = []
    threshold_runs_backg = []
    

    with open('primary_and_subordinate_isotope_info.yml','r') as file:
        info = yaml.safe_load(file)

    
    yearofdata = info['yearofdata']
    backg_sample = info[f'year{yearofdata}']['backg_sample']

    pathtofile = info[f'year{yearofdata}']['filepaths']['pathtofiles_forprotonscalers']
    infile = ""

    hist_prefix = info[f'year{yearofdata}']['histnames']['stage0prefix']
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage0suffix']

    if info['primary_and_subisotope_same'] == False:
        startrun_prim = info[f'year{yearofdata}']['runnums'][f'startrun_{primaryelement}{primaryisotope}']  
        endrun_prim =   info[f'year{yearofdata}']['runnums'][f'endrun_{primaryelement}{primaryisotope}']
        startrun_sub = info[f'year{yearofdata}']['runnums'][f'startrun_{primaryelement}{subisotope}'] 
        endrun_sub =   info[f'year{yearofdata}']['runnums'][f'endrun_{primaryelement}{subisotope}']
    else:
        user_choice_primary = input(
                        "What runs would you like to use as the primary? (format: '[start1, end1] [start2, end2]' or '[108040, 108043] [108500, 108503]')\n"
                            ).strip()   
        try:
            numbers = list(map(int, re.findall(r"\d+", user_choice_primary)))  # Extract all numbers
            if len(numbers) % 2 != 0:
                raise ValueError("Uneven number of values. Each entry must be a pair [start, end].")

        
            startrun_prim = numbers[::2]  # even indices
            endrun_prim = numbers[1::2]    # odd indices
            print("Start Runs Primary:", startrun_prim)
            print("End Runs Primary:", endrun_prim)

        except ValueError as e:
            print(f"\n❌ Invalid input: {e}\n")

        user_choice_sub = input(
                        "What runs would you like to use as the subisotope? (format: '[starting runs] [ending runs]' or '[108040, 108500] [108043, 108503]')\n"
                            ).strip()
        try:
            numbers = list(map(int, re.findall(r"\d+", user_choice_sub)))  # Extract all numbers
            if len(numbers) % 2 != 0:
                raise ValueError("Uneven number of values. Each entry must be a pair [start, end].")

        
            startrun_sub = numbers[::2]  # even indices
            endrun_sub = numbers[1::2]    # odd indices
            print("Start Runs Subisotope:", startrun_sub)
            print("End Runs Subisotope:", endrun_sub)

        except ValueError as e:
            print(f"\n❌ Invalid input: {e}\n")
            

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
                backgscat_proton_scaler_total += backgscat_proton_scaler
                threshold_runs_backg.append(i)
            rootfiles.Close()
    
    #print(f"{primaryelement}{primaryisotope} threshold runs: ", threshold_runs_primary)
    #print(f"{primaryelement}{subisotope} threshold runs: ", threshold_runs_subisotope)
    #print(f"{backg_sample} threshold runs: ")
    if info['primary_and_subisotope_same'] == False:
        with open(f"threshold_runs_{primaryelement}{primaryisotope}_{yearofdata}.txt","w+") as output:
            for items in threshold_runs_primary:
                output.write('%s\n' %items)
        with open(f"threshold_runs_{primaryelement}{subisotope}_{yearofdata}.txt","w+") as output:
            for items in threshold_runs_subisotope:
                output.write('%s\n' %items)
        with open(f"threshold_runs_{backg_sample}_{yearofdata}.txt", "w+") as output:
            for items in threshold_runs_backg:
                output.write('%s\n' %items)
    else:
        with open(f"threshold_runs_{primaryelement}{primaryisotope}_primary_{yearofdata}.txt","w+") as output:
            for items in threshold_runs_primary:
                output.write('%s\n' %items)
        with open(f"threshold_runs_{primaryelement}{subisotope}_subisotope_{yearofdata}.txt","w+") as output:
            for items in threshold_runs_subisotope:
                output.write('%s\n' %items)
        with open(f"threshold_runs_{backg_sample}_{yearofdata}.txt", "w+") as output:
            for items in threshold_runs_backg:
                output.write('%s\n' %items)

    ratio = float(primary_proton_scaler_total) / float(subisotope_proton_scaler_total)
    return ratio
            

            

