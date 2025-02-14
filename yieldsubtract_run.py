# be sure to include all the header files
#this is just to help me understand what I am doing


import ROOT
import sys
import os
from pathlib import Path
from protonscalers import protonscalers
from yieldsubtract import yieldsubtract
from sum_hists import sum_hists_primary
from sum_hists import sum_hists_subisotope
from sum_hists import sum_hists_backg
from backg_subtract import backg_subtract
from get_directory import get_directory
from get_directory import save_yaml
import yaml


def yieldsubtract_run():
    

    # First argument given on command line is an integer for the Cadmium isotope we want to use as the primary analysis
    # All other arguments will be used for subtraction from the primary analysis isotope
    if len(sys.argv) < 4:
        print("Proper usage is:  filename.py elementsymbol(Cd) primary# sub# sub#  ...(at least 4 arguments required)") ### make more general so that it can be as many subisotopes as user wants
        exit(-1)

    yaml_file = 'primary_and_subordinate_isotope_info.yml'
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    # Read in primary element symbol
    primaryelement = str(sys.argv[1])

    # Read in primary isotope number
    primaryisotope = int(sys.argv[2])
 
    
   
    

    print("primary analysis nucleus =", primaryelement, primaryisotope)

    # Read in subordinate isotopes
    subisotope = []
    for i in range(3, len(sys.argv)):
        subisotope.append(int(sys.argv[i]))
  
    info['primary_and_subisotope_same'] = primaryisotope == subisotope[0]
    save_yaml(yaml_file, info)
    # Print out subordinate isotopes
    for i in range(len(subisotope)):
        print("subordinate analysis of nucleus: ", primaryelement, subisotope[i])

    
    
    yearofdata = info['yearofdata']
    backg_sample = info[f'year{yearofdata}']['backg_sample']
    
    
        
        
    '''histofyield = ROOT.TH1D()
    histofyield_rebinned = ROOT.TH1D()
    histofrawprim1D = ROOT.TH1D()
    histofrawprim1D_rebinned = ROOT.TH1D()
    NeutronFlux_pereVfinal = ROOT.TH1D()
    NeutronFluxfinal = ROOT.TH1D()
    NeutronFlux_pereVfinal_rebinned = ROOT.TH1D()
    NeutronFluxfinal_rebinned = ROOT.TH1D() '''




    
    

    print("Beginning Analysis")

    
    ratios = []

    #uses protonscalers()  function
    for i in range(len(subisotope)):
        ratios.append(protonscalers(primaryelement, primaryisotope, subisotope[i],backg_sample))
    
    #sum histograms
    
    if info['sumhists_primary'] == True:
        print("\n\n******************** SUMMING PRIMARY HISTOGRAMS  *************************\n\n")
        sum_hists_primary(primaryelement, primaryisotope)

    if info['sumhists_subisotope'] == True:
        print("\n\n******************** SUMMING SUBISOTOPE HISTOGRAMS  *************************\n\n")
        sum_hists_subisotope(primaryelement, subisotope)
        
    if info['sumhists_backg'] == True:
        print("\n\n******************** SUMMING BACKGROUND HISTOGRAMS  *************************\n\n")
        sum_hists_backg(backg_sample)

    subfilepath = {}

    key_path = f'sumfilepath_{primaryelement}{primaryisotope}'
    primfilepath = str(get_directory(yearofdata, info, key_path, yaml_file, 'get_summed_hists', primaryelement, primaryisotope, subisotope))
    print("primfilepath: ", primfilepath)
    
    
    for i in range(len(subisotope)):
        key_path = f'sumfilepath_{primaryelement}{subisotope[i]}'
        subfilepath[i] = str(get_directory(yearofdata, info, key_path, yaml_file, 'get_summed_hists', primaryelement, primaryisotope, subisotope))
        print("subfilepath: ", subfilepath[i])
                             
    key_path = f'sumfilepath_{backg_sample}'
    backg_filepath = str(get_directory(yearofdata, info, key_path, yaml_file, 'get_summed_hists', primaryelement, primaryisotope, subisotope))

    # Histograms
    primaryname = primaryelement + str(primaryisotope)
    primaryhistname = primaryname + "_En_Etot_Mcl"
    #primaryhist = ROOT.TH3D(primaryhistname, f"Histogram for {primaryname}")
    primaryhist = ROOT.TH3D()

    subhistograms = {}
    subname = []
    for i in range(len(subisotope)):
        subname.append(primaryelement+str(subisotope[i]))
        #subhistname = subname[i] + "_En_Etot_Mcl"
        #subhistograms[i] = ROOT.TH3D(subhistname, f"Histogram for {i}")
        subhistograms[i] = ROOT.TH3D()


    print("\n\n******************** READING IN HISTOGRAMS  *************************\n\n")      

    primary_file = ROOT.TFile(primfilepath)
    sub_file = []
    for i in range(len(subisotope)):
        sub_file_temp = ROOT.TFile(subfilepath[i])
        sub_file.append(sub_file_temp)


    # get primary 3d histogram
    hist3D_primary = primary_file.Get("En_Etot_Mcl")
    print("primary 3D histogram for", primaryname, "is loaded" )




    # get sub isotope 3d histograms
    hist3D_subisotope = {}
    for i in range(len(subisotope)):
        hist3D_subisotope[i] = sub_file[i].Get("En_Etot_Mcl")
        print("subordinate isotope 3D histogram for", subname[i], "is loaded" )
    if hist3D_primary.GetEntries()>0:
        print(f"Primary histogram has {hist3D_primary.GetEntries()} entries.")
    else:
        print("Primary histogram has no entries.")

    
    
    
    #subtraction
    if info['do_yield_subtraction'] == True:
        yieldsubtract(hist3D_primary, hist3D_subisotope, primaryelement, primaryisotope, subisotope, ratios)
        print("Contaminant subtraction is complete.")
        #yieldsubt_fout.Write()
        backg_file = ROOT.TFile(backg_filepath)
        hist3D_backg = backg_file.Get("En_Etot_Mcl")
        '''if hist3D_backg.GetEntries()>0:
            print(f"Background histogram has {hist3D_backg.GetEntries()} entries")
        else:
            print("Background histogram has no entries.")'''

        key_path = f'contam_subtr_{primaryelement}{primaryisotope}'
        contam_subtract_path = (get_directory(yearofdata, info, key_path, yaml_file, 'other', primaryelement, primaryisotope, subisotope)) 
        contamsubtract_path = ROOT.TFile(contam_subtract_path)
        hprimary_subtract = contamsubtract_path.Get("hprimary_subtract")
        hprimary = contamsubtract_path.Get("hprimary")
    if info['do_backg_subtraction'] == True:
        backg_subtract(hprimary, hprimary_subtract,primaryelement,primaryisotope,hist3D_backg)
        print("Background subtraction is complete.")
    if info['do_yield_subtraction'] == True or info['do_backg_subtraction'] == True:
        print("Analysis complete.")
    else:
        print("No analysis was done.")
    
if __name__ == "__main__":
    yieldsubtract_run()

