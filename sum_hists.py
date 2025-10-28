########################################################
#   sum_hists.py sums primary, subordinate, and 
#   background histograms if 
#   sum_hists_{primary/subisotope/backg}: True
#   in yaml file
#   JRP
########################################################



import ROOT
from ROOT import TFile
import yaml
from colorama import Fore, Style, init
from get_directory import get_directory
from get_directory import save_yaml
import sys
import os





def sum_hists_primary(yaml_file, primaryelement, primaryisotope):
    init(autoreset = True) # for coloring output
    input_primary_files = []
    
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    key_path = 'pathtofiles_forsum'
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'forsum'))
    infile = ""
    if info['primary_and_subisotope_same'] == False:
        key_path = f'sumfilepath_{primaryelement}{primaryisotope}'
        outputfile_primary = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile'))
    else:
        key_path = f'sumfilepath_{primaryelement}{primaryisotope}_subset1'
        outputfile_primary = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile'))
    
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix']
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']
    #get primary run from txt outputted in protonscalers
    if info['primary_and_subisotope_same'] == False:
        file_path = f'threshold_runs_{primaryelement}{primaryisotope}_{yearofdata}.txt'
    else:
        file_path = f'threshold_runs_{primaryelement}{primaryisotope}_primary_{yearofdata}.txt'
    primary_runs = []
    with open(file_path, 'r') as file:
        for line in file:
            value = line.split()
            primary_runs.append(int(value[0]))

    
    #get primary input file names 
    for i in range(len(primary_runs)):
        infile = f'{pathtofile}{hist_prefix}{int(primary_runs[i])}{hist_suffix}'
        input_primary_files.append(infile)

    
    #print(input_primary_files)
    add_primary_hists_command = f"hadd -f {outputfile_primary} {' '.join(input_primary_files)}"
    ROOT.gSystem.Exec(add_primary_hists_command) 
    print(Fore.GREEN + "Finished adding primary histograms")
    





def sum_hists_subisotope(yaml_file, primaryelement, subisotope):
    init(autoreset = True) # for coloring output
    subisotope_runs = {}
    input_subisotope_files = {}
    input_sub_files = {}

    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    key_path = 'pathtofiles_forsum'
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'forsum'))
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix']
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']
    #get subisotope runs from txt outputted in protonscalers
    
    if info['primary_and_subisotope_same'] == False:
        for i in range(len(subisotope)):
            subruns_list = []
            file_path = f'threshold_runs_{primaryelement}{subisotope[i]}_{yearofdata}.txt'
            with open(file_path, 'r') as file:
                for line in file:
                    value = line.split()
                    subruns_list.append(int(value[0]))
                subisotope_runs[i] = subruns_list
    else:
        for i in range(len(subisotope)):
            subruns_list = []
            file_path = f'threshold_runs_{primaryelement}{subisotope[i]}_subisotope_{yearofdata}.txt'
            with open(file_path, 'r') as file:
                for line in file:
                    value = line.split()
                    subruns_list.append(int(value[0]))
                subisotope_runs[i] = subruns_list

    print(primaryelement, subisotope[i], "subisotope_runs: (* example: ([Cd111_runs],[Cd112_runs],...) *) ", subisotope_runs)
    
    #get subisotope input file names
    for j in range(len(subisotope_runs)):
        placeholderlist = []
        for i in range(len(subisotope_runs[j])):
            infile = f'{pathtofile}{hist_prefix}{int(subisotope_runs[j][i])}{hist_suffix}'
            placeholderlist.append(infile)
        input_sub_files[j] = placeholderlist  
    
    for i in range(len(subisotope)):
        if info['primary_and_subisotope_same'] == False:
            key_path = f'sumfilepath_{primaryelement}{subisotope[i]}'
            outputfile_sub = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile'))
        else: 
            key_path = f'sumfilepath_{primaryelement}{subisotope[i]}_subset2'
            outputfile_sub = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile'))
    
        add_sub_hists_command = f"hadd -f {outputfile_sub} {' '.join(input_sub_files[i])}"
        ROOT.gSystem.Exec(add_sub_hists_command)
    print(Fore.GREEN + "Finished adding subordinate histograms")




def sum_hists_backg(yaml_file, backg_sample):
    init(autoreset = True) # for coloring output
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    key_path = 'pathtofiles_forsum'
    yearofdata = info['yearofdata']
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'forsum'))
    infile = ""
    key_path = f'sumfilepath_{backg_sample}'
    outputfile = str(get_directory(yearofdata, info, key_path, yaml_file), 'sumfile')
    input_backg_files = []
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix']
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']

    file_path = f'threshold_runs_{backg_sample}.txt'
    backg_runs = []
    with open(file_path, 'r') as file:
        for line in file:
            value = line.split()
            backg_runs.append(int(value[0]))
    for i in range(len(backg_runs)):
        infile = f'{pathtofile}{hist_prefix}{int(backg_runs[i])}{hist_suffix}'
        input_backg_files.append(infile)
    
    add_backg_hists_command = f"hadd -f {outputfile} {' '.join(input_backg_files)}"
    ROOT.gSystem.Exec(add_backg_hists_command) 
    print(Fore.GREEN + "Finished adding background histograms")





def sum_isotope_group(yaml_file, element, isotope_list, yearofdata):
    init(autoreset = True) # for coloring output
    with open(yaml_file, 'r') as file:
        info = yaml.safe_load(file)
    key_path = 'pathtofiles_forsum'
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'forsum'))
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix']
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']

    for isotope in isotope_list:
        threshold_file = f"threshold_runs_{element}{isotope}_{yearofdata}.txt"
        run_nums = []

        if os.path.exists(threshold_file):
            with open(threshold_file, 'r') as f:
                run_nums = [int(line.strip().split()[0]) for line in f if line.strip()]
            print(Fore.CYAN + f"Using {threshold_file} to get runs for {element}{isotope}.")
        else:
            print(Fore.YELLOW + f"{threshold_file} not found.")
            print(Fore.YELLOW + "Enter run ranges manually (e.g., 116417-116443, 116471-116478). Press Enter when finished.")
            user_input = input("> ").strip().lower()


            parts = user_input.split(",")
            for part in parts:
                try:
                    start, end = map(int, part.strip().split("-"))
                    run_nums.extend(range(start, end + 1))
                except ValueError:
                    print(Fore.YELLOW + f"Invalid format: '{part.strip()}'. Use format like 116417-116443 with run ranges separated by a comma.")


        input_files = [f"{pathtofile}{hist_prefix}{run}{hist_suffix}" for run in run_nums]

        key_path = f'sumfilepath_{element}{isotope}'
        outputfile = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile'))

        add_command = f"hadd -f {outputfile} {' '.join(input_files)}"
        print(Fore.CYAN + f"Running: {add_command}")
        ROOT.gSystem.Exec(add_command)
        print(Fore.GREEN + f"Finished summing histograms for {element}{isotope}")






# if user just wants to sum hists without doing any analysis
def main():
    if len(sys.argv) < 5 or not sys.argv[-2].startswith("--") or not sys.argv[-1].endswith(".yml"):
        print(
         "Usage: python3 sum_hists.py Cd 110 111 112 --2018 analysis_config.yml\n"
         "(The YAML file is required to get stage1 histogram names and file paths based on the provided year.\n"
         "Note: the year specified on the command line overrides the 'yearofdata' value in the YAML file.)"
        )
        sys.exit(1)

    element = sys.argv[1]
    try:
        isotopes = [int(arg) for arg in sys.argv[2:-1]]
    except ValueError:
        print(Fore.YELLOW+"Error: Isotopes must be integers.")
        sys.exit(1)

    try:
        yearofdata = int(sys.argv[-2].lstrip("--"))
    except ValueError:
        print(Fore.YELLOW+f"Error: Invalid year format '{sys.argv[-2]}'. Use --YYYY.")
        sys.exit(1)

    yaml_file = sys.argv[-1]
    print(f"Element: {element}, Isotopes: {isotopes}, Year: {yearofdata}")
    sum_isotope_group(yaml_file, element, isotopes, yearofdata)



if __name__ == "__main__":
    main()