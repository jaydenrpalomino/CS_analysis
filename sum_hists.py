import ROOT
from ROOT import TFile
import yaml
from get_directory import get_directory
from get_directory import save_yaml
#from yieldsubtract_run.py import get_directory


yaml_file = 'primary_and_subordinate_isotope_info.yml'

def sum_hists_primary(primaryelement, primaryisotope, subisotope):
    input_primary_files = []
    

    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    key_path = 'pathtofiles_forsum'
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'other', primaryelement, primaryisotope, subisotope))
    infile = ""
    key_path = f'sumfilepath_{primaryelement}{primaryisotope}'
    outputfile_primary = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile', primaryelement, primaryisotope, subisotope))
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix'] 
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']
    #get primary run from txt outputted in protonscalers
    if info['primary_and_subisotope_same'] == False:
        file_path = f'threshold_runs_{primaryelement}{primaryisotope}_{yearofdata}.txt'
    else:
        file_path = f'threshold_runs_{primaryelement}{primaryisotope}_primary_{yearofdata}.txt'
    with open(file_path, 'r') as file:
        primary_runs = list(file.readlines())

    
    #get primary input file names 
    for i in range(len(primary_runs)):
        infile = pathtofile + hist_prefix + str(primary_runs[i]) + hist_suffix
        input_primary_files.append(infile)

    
    #print(input_primary_files)
    add_primary_hists_command = f"hadd -f {outputfile_primary} {' '.join(input_primary_files)}"
    ROOT.gSystem.Exec(add_primary_hists_command) 
    print("Finished adding primary histograms")
    





def sum_hists_subisotope(primaryelement, primaryisotope, subisotope):
    subisotope_runs = {}
    input_subisotope_files = {}
    input_sub_files = {}

    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    key_path = 'pathtofiles_forsum'
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'other', primaryelement, primaryisotope, subisotope))
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix'] 
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']
    #get subisotope runs from txt outputted in protonscalers
    if info['primary_and_subisotope_same'] == False:
        for i in range(len(subisotope)):
            file_path = f'threshold_runs_{primaryelement}{subisotope[i]}_{yearofdata}.txt'
        with open(file_path, 'r') as file:
            subisotope_runs[i] = list(file.readlines())
    else:
        file_path = f'threshold_runs_{primaryelement}{primaryisotope}_subisotope_{yearofdata}.txt'

    #print(subisotope_runs)
    
    #get subisotope input file names
    for j in range(len(subisotope_runs)):
        placeholderlist = []
        for i in range(len(subisotope_runs[j])):
            infile = pathtofile + hist_prefix + str(subisotope_runs[j][i]) + hist_suffix
            placeholderlist.append(infile)
        input_sub_files[j] = placeholderlist  
    
    for i in range(len(subisotope)):
        key_path = f'sumfilepath_{primaryelement}{subisotope[i]}'
        outputfile_sub = str(get_directory(yearofdata, info, key_path, yaml_file, 'sumfile', primaryelement, primaryisotope, subisotope))
        add_sub_hists_command = f"hadd -f {outputfile_sub} {' '.join(input_sub_files[i])}"
        ROOT.gSystem.Exec(add_sub_hists_command)
    print("Finished adding subordinate histograms")




def sum_hists_backg(backg_sample, primaryelement, primaryisotope, subisotope):
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    key_path = 'pathtofiles_forsum'
    pathtofile = str(get_directory(yearofdata, info, key_path, yaml_file, 'other', primaryelement, primaryisotope, subisotope))
    infile = ""
    key_path = f'sumfilepath_{backg_sample}'
    outputfile = str(get_directory(yearofdata, info, key_path, yaml_file), 'sumfile', primaryelement, primaryisotope, subisotope)
    input_backg_files = []
    hist_prefix = info[f'year{yearofdata}']['histnames']['stage1prefix'] 
    hist_suffix = info[f'year{yearofdata}']['histnames']['stage1suffix']

    file_path = f'threshold_runs_{backg_sample}.txt'
    with open(file_path, 'r') as file:
        backg_runs = list(file.readlines())
    for i in range(len(backg_runs)):
        infile = pathtofile + hist_prefix + str(backg_runs[i]) + hist_suffix
        input_backg_files.append(infile)
    
    add_backg_hists_command = f"hadd -f {outputfile} {' '.join(input_backg_files)}"
    ROOT.gSystem.Exec(add_backg_hists_command) 
    print("Finished adding background histograms")