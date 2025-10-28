########################################################
#   yieldsubtract.py scales (using scale factor; depends 
#   on proton scaler, target mass, target assay info) 
#   and subtracts the contaminanting isotopes from the  
#   primary isotope's spectrum
#   JRP
########################################################


import ROOT
import math
from math import sqrt
from ROOT import TH1D, TH2D, TH3D, TCanvas, TFile, TGraph, TLegend, gPad, Form, kBlack, kBlue, kRed, kCyan, kViolet, kGreen
import yaml
import numpy as np
import array as arr
from datetime import datetime
from colorama import Fore, Style, init
from get_directory import get_directory, save_yaml
from get_run_ranges import get_run_ranges
import time
import pytz

import sys






def yieldsubtract(yaml_file, primfilepath, subfilepath, primaryelement, primaryisotope, subisotope, ratios, filepath, txtoutputfile):
    init(autoreset = True) # for coloring output
    #open yaml file as info[]
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    fileout = ROOT.TFile(filepath, "RECREATE")


    

    #open txt file to print output
    with open(txtoutputfile, "w") as f:
        start_time_section = time.perf_counter()
        print("Section Start -- time starting now\n")
        #print date and time in output log file
        # Set the desired timezone
        central = pytz.timezone('US/Central')
        # Get the current time
        now = datetime.now(central)
        formatted_date = now.strftime("%m-%d-%Y") 
        formatted_time = now.strftime("%H:%M") 
        start_time = time.perf_counter()
        print("Date and time of analysis: ", formatted_date, formatted_time, file=f)
        print("\n", file=f)
        end_time = time.perf_counter()
        print(f"Printing date and time to output -- Time Elapsed: {end_time - start_time:.6f} seconds")
        print(f"Printing date and time to output -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)


        # Open the ROOT file and get the 3D histogram
        start_time = time.perf_counter()
        print(f"*primary file path* {primfilepath}")
        print(f"*subisotope file path* {subfilepath}")
        primary_file = ROOT.TFile.Open(primfilepath, "READ")
        mid_time = time.perf_counter()
        hist3D_primary = primary_file.Get("En_Etot_Mcl")
        end_time = time.perf_counter()
        print(f"TFile.Open(primfilepath) -- Time Elapsed: {mid_time - start_time:.3f} s")
        print(f"primary_file.Get(En_Etot_Mcl) -- Time Elapsed: {end_time - mid_time:.3f} s")
        #print(f"Get primary {primaryisotope}{primaryelement} hist -- Time Elapsed: {end_time - start_time:.6f} seconds")
        #print(f"Get primary {primaryisotope}{primaryelement} hist -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
        
        if not hist3D_primary:
            print(Fore.RED + f"Could not find 'En_Etot_Mcl' in {primfilepath}")
            primary_file.Close()
            sys.exit(1)  # Or handle gracefully

        lowenfactor = 1
        start_time = time.perf_counter()
        hprimary = hist3D_primary.Clone("hprimary")
        hprimary.RebinX(lowenfactor)
        
        hprimary_subtract = hist3D_primary.Clone("hprimary_subtract")
        hprimary_subtract.RebinX(lowenfactor)
        end_time = time.perf_counter()
        print(f"Cloning/rebinning hprimary & hprimary_subtract -- Time Elapsed: {end_time - start_time:.6f} seconds")
        print(f"Cloning/rebinning hprimary & hprimary_subtract -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
        
        # verify successful loading
        if hprimary and hprimary_subtract:
            print(Fore.GREEN + f"primary 3D histogram for {primaryelement}{primaryisotope} has loaded\n" )
        else:
            print(Fore.RED + f"primary 3D histogram for {primaryelement}{primaryisotope} has NOT loaded\n")


        EsumAxis = hprimary.GetYaxis()
        end_time_section = time.perf_counter()
        print(f"Section End -- Time Elapsed: {end_time_section - start_time_section:.6f} seconds\n")


        print("\n******************** SUBTRACTING CONTAMINANTS TO GET YIELD *************************\n")
        print("*** Contaminant Subtraction ***", file=f)
        #Relative atomic masses of Cd isotopes: published by M. Wang, G. Audi, A.H. Wapstra, F.G. Kondev, M. MacCormick, X. Xu, and B. Pfeiffer in The AME2012 Atomic Mass Evaluation
        start_time = time.perf_counter()
        primary_targmass = info['targetmass'][f'{primaryelement}{primaryisotope}']
        primary_targmass_err = info['targetmass_err'][f'{primaryelement}{primaryisotope}']
        primary_molarmass = info['molarmass'][f'{primaryelement}{primaryisotope}']
        
        #define subisotope target mass(in mg) and molar mass
        subisotope_targmass = {}
        subisotope_targmass_err = {}
        subisotope_molarmass = {}
        for i in range(len(subisotope)):
            subisotope_targmass[i] = info['targetmass'][f'{primaryelement}{subisotope[i]}']
            subisotope_targmass_err[i] = info['targetmass_err'][f'{primaryelement}{subisotope[i]}']
            subisotope_molarmass[i] = info['molarmass'][f'{primaryelement}{subisotope[i]}']
        #for i in range(len(subisotope)):
            #print(f"{primaryelement}{subisotope[i]}: \ntarget mass = {subisotope_targmass[i]} +/- {subisotope_targmass_err[i]}\nmolarmass = {subisotope_molarmass[i]}")
        end_time = time.perf_counter()
        print(f"Get sample mass info from yaml -- Time Elapsed: {end_time - start_time:.6f} seconds")
        print(f"Get sample mass info from yaml -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
        # Get ratios
        # Ratios will be calculated based on proton scalers such that
        # the first element of ratios will be primary/subisotope[0],
        # the second element of ratios will be primary/subisotope[1], ...
        # Ratios of proton scalers
        print("ratios length", len(ratios), file=f)
        for i in range(len(ratios)):
            print("ratio of proton scalers: " + str(primaryisotope)+"/"+str(subisotope[i]) +" = "+ str(ratios[i]), file=f)

        #ratios come from proton scalers
        scalefactors = []
        for i in range(0, len(subisotope)):
            # get subisotope histograms
            start_time = time.perf_counter()
            sub_file = ROOT.TFile.Open(subfilepath[i], "READ")
            #get and write histograms
            hist3D_subisotope = sub_file.Get("En_Etot_Mcl")
            end_time = time.perf_counter()
            print(f"Get subisotope {subisotope[i]}{primaryelement} histogram -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"Get subisotope {subisotope[i]}{primaryelement} histogram -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
            # check entries
            #if hist3D_primary.GetEntries()>0:
                #print(f"Primary histogram has {hist3D_primary.GetEntries()} entries.")
            #else:
                #print("Primary histogram has no entries.")

            


            # clone, project, write histograms
            start_time = time.perf_counter()
            hist3D_subisotope = hist3D_subisotope.Clone("hsubisotope3D_"+str(primaryelement)+str(subisotope[i]))
            hist3D_subisotope.RebinX(lowenfactor)
            end_time = time.perf_counter()
            print(f"Cloning/rebinning subisotope histogram -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"Cloning/rebinning subisotope histogram -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
            
            # verify successful loading
            if hist3D_subisotope:
                print(Fore.GREEN + f"subordinate isotope 3D histogram for {primaryelement}{subisotope[i]} has loaded \n" )
            #hist3D_subisotope.Write()
            
            start_time = time.perf_counter()
            hist3D_subisotope_yx = hist3D_subisotope.Project3D("yx")
            hist3D_subisotope_yx_projx= hist3D_subisotope_yx.ProjectionX(f"hsubisotope_{primaryelement}{subisotope[i]}_yx_projx")
    

            subisotope_highbin = hist3D_subisotope.GetYaxis().FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_highbinE'])
            subisotope_lowbin = hist3D_subisotope.GetYaxis().FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_lowbinE'])
            hist3D_subisotope_yx_projx_qval_cut = hist3D_subisotope_yx.ProjectionX(f"hsubisotope_{primaryelement}{subisotope[i]}_yx_projx_qval_cut", subisotope_lowbin, subisotope_highbin)
            end_time = time.perf_counter()
            print(f"Projecting subisotope hist + with q-value cuts  -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"Projecting subisotope hist + with q-value cuts  -- Time Elapsed: {end_time - start_time:.6f} seconds",file=f)


            
            fileout.cd()
            if info['subtraction_settings']['write_subisotope_histograms'] == True: # false to save time
                start_time = time.perf_counter()
                hist3D_subisotope_yx_projx.Write()
                hist3D_subisotope_yx_projx_qval_cut.Write()
                end_time = time.perf_counter()
                print(f"writing subisotope hists (two: with and without q_val cut) -- Time Elapsed: {end_time - start_time:.6f} seconds")
                print(f"writing subisotope hists (two: with and without q_val cut) -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)

            if info['subtraction_settings']['use_scalefactor'] == True:
                start_time=time.perf_counter()
                #check binning
                print(f"Subisotope Histogram Name (before alteration): {hist3D_subisotope.GetName()}", file=f)
                print(f"X-axis Bins: {hist3D_subisotope.GetNbinsX()}, Range: ({hist3D_subisotope.GetXaxis().GetXmin()}, {hist3D_subisotope.GetXaxis().GetXmax()})", file=f)
                print(f"Y-axis Bins: {hist3D_subisotope.GetNbinsY()}, Range: ({hist3D_subisotope.GetYaxis().GetXmin()}, {hist3D_subisotope.GetYaxis().GetXmax()})", file=f)
                print(f"Z-axis Bins: {hist3D_subisotope.GetNbinsZ()}, Range: ({hist3D_subisotope.GetZaxis().GetXmin()}, {hist3D_subisotope.GetZaxis().GetXmax()})", file=f)
                x_low_edge = hist3D_subisotope.GetXaxis().GetBinLowEdge(1)
                y_low_edge = hist3D_subisotope.GetYaxis().GetBinLowEdge(1)
                z_low_edge = hist3D_subisotope.GetZaxis().GetBinLowEdge(1)
                print(f"X-axis first bin low edge: {x_low_edge}", file=f)
                print(f"Y-axis first bin low edge: {y_low_edge}", file=f)
                print(f"Z-axis first bin low edge: {z_low_edge}", file=f)

                # initialize Scalefactor
                Scalefactor = 0.0
            
                # define assay info from yaml file
                primary_assay = info['assay'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{primaryisotope}_sample'] #percent of subisotope in primary sample
                subisotope_assay = info['assay'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{subisotope[i]}_sample'] #percent of subisotope in subisotope sample
                
                #*** calculate scale factor from proton scalers and target compositions and masses
                print("Calculating Scalefactors ...\n")
                print("\n", file=f)
                print("***subisotope is = "+str(subisotope[i])+str(primaryelement), file=f)
                print("calculating Scalefactor:", file=f)
                print("ratio", ratios[i], file=f)
                print("primary_assay (percent of sub in primary)", primary_assay, file=f)
                print(f"subisotope {primaryelement}{subisotope[i]} assay (percent of sub in sub)", subisotope_assay, file=f)
                print("primary targmass", primary_targmass, file=f)
                print(f"subisotope {primaryelement}{subisotope[i]} molar mass", subisotope_molarmass[i], file=f)
                print(f"subisotope {primaryelement}{subisotope[i]} targmass", subisotope_targmass[i], "mg", file=f)

                Scalefactor = ((ratios[i] * primary_assay) / subisotope_assay) * (primary_targmass * subisotope_molarmass[i]) / (subisotope_targmass[i] * primary_molarmass)
                scalefactors.append([Scalefactor, subisotope[i]])
                print("Scalefactor = (("+str(ratios[i])+" * "+str(primary_assay)+") /"+str(subisotope_assay)+") * (" +str(primary_targmass)+" * "+str(subisotope_molarmass[i])+") / ("+str(subisotope_targmass[i])+" * "+ str(primary_molarmass)+")", file=f)
                print("Scalefactor for "+str(primaryelement)+str(subisotope[i])+" = "+str(Scalefactor)+"\n", file=f)
                print("Scalefactor for "+str(primaryelement)+str(subisotope[i])+" = "+str(Scalefactor))
                #*** scale factor uncertainty
                Scalefactor_error = 0
                ScalefactorforbinUncertainty = 0
                print("Calculating Scalefactor uncertainty:", file=f)
            
                #Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((0.01*assay[primary_assay][subisotope_assay[i]]/assay[primary_assay][subisotope_assay[i]]),2) + pow((0.01*assay[subisotope_assay[i]][subisotope_assay[i]]/assay[subisotope_assay[i]][subisotope_assay[i]]),2)));
                #cout << "Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((0.01*assay[primary_assay][subisotope_assay[i]]/assay[primary_assay][subisotope_assay[i]]),2) + pow((0.01*assay[subisotope_assay[i]][subisotope_assay[i]]/assay[subisotope_assay[i]][subisotope_assay[i]]),2)));" << endl;
                #cout << "Scalefactor_uncertainty = sqrt(pow(" << Scalefactor << ",2) * " << "(pow((0.01*" << assay[primary_assay][subisotope_assay[i]] << "/" << assay[primary_assay][subisotope_assay[i]] << "),2)" << " + pow((0.01*" <<assay[subisotope_assay[i]][subisotope_assay[i]]<< "/" << assay[subisotope_assay[i]][subisotope_assay[i]] << "),2))" << endl;
                #cout << "Scalefactor uncertainty for " << subisotope[i] << " = " <<  Scalefactor_error << endl;
                #ScalefactorforbinUncertainty = 1 + Scalefactor_error/Scalefactor;
                #cout << "Scalefactor for bin uncertainty = " << ScalefactorforbinUncertainty << "%" << endl << endl;*/
                primary_assay_err = info['assay_err'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{primaryisotope}_sample']
                subisotope_assay_err = info['assay_err'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{subisotope[i]}_sample']
                
                Scalefactor_error = math.sqrt(math.pow(Scalefactor, 2) * (math.pow((primary_assay_err / primary_assay), 2) + math.pow((subisotope_assay_err / subisotope_assay), 2) + math.pow((primary_targmass_err / primary_targmass), 2) + math.pow((subisotope_targmass_err[i] / subisotope_targmass[i]), 2)))
                print("Scalefactor_error = math.sqrt(math.pow(Scalefactor, 2) * (math.pow(("+str(primary_assay_err)+" / " +str(primary_assay)+"), 2) + math.pow(("+str(subisotope_assay_err)+" / "+str(subisotope_assay)+"), 2) + math.pow(("+str(primary_targmass_err)+" / "+str(primary_targmass)+"), 2) + math.pow(("+str(subisotope_targmass_err[i])+" / "+str(subisotope_targmass[i])+"), 2)))", file=f)
                print("Scalefactor_error = math.sqrt(math.pow("+str(Scalefactor)+", 2) * (math.pow(("+str(primary_assay_err)+" / "+str(primary_assay)+"), 2) + math.pow(("+str(subisotope_assay_err)+ " / "+str(subisotope_assay)+"), 2) + math.pow(("+str(primary_targmass_err)+" / "+str(primary_targmass)+"), 2) + math.pow(("+str(subisotope_targmass_err[i])+" / "+str(subisotope_targmass[i])+"), 2)))", file=f)
                print("Scalefactor uncertainty for "+str(primaryelement)+str(subisotope[i])+" = "+str(Scalefactor_error), file=f)
                print("Scalefactor uncertainty for "+str(primaryelement)+str(subisotope[i])+" = "+str(Scalefactor_error))
                ScalefactorforbinUncertainty = 1 + (Scalefactor_error / Scalefactor)
                print("Scalefactor for bin uncertainty = "+str(ScalefactorforbinUncertainty)+"%\n", file=f)
                end_time = time.perf_counter()
                print(f"Get scalefactor for {subisotope[i]}{primaryelement} -- Time Elapsed: {end_time - start_time:.6f} seconds")
                print(f"Get scalefactor for {subisotope[i]}{primaryelement} -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
            
            if info['use_scalefactor'] == False:
                start_time = time.perf_counter()
                Scalefactor = 0
                energy_min = 1  # Lower bound in keV
                energy_max = 1000  # Upper bound in keV
                
                bin_min = hist3D_subisotope.GetXaxis().FindBin(energy_min)
                bin_max = hist3D_subisotope.GetXaxis().FindBin(energy_max)
    
                # Find max resonance height within the range
                max_resonance = 0
                for x in range(bin_min, bin_max + 1):
                    for y in range(1, hist3D_subisotope.GetNbinsY() + 1):
                        for z in range(1, hist3D_subisotope.GetNbinsZ() + 1):
                            content = hist3D_subisotope.GetBinContent(x, y, z)
                            if content > max_resonance:
                                max_resonance = content
    
                Scalefactor = 550*ratios[i]/max_resonance
                scalefactors.append([Scalefactor, subisotope[i]])
                Scalefactor_error = 0
                ScalefactorforbinUncertainty = 1 + Scalefactor_error / Scalefactor
                end_time = time.perf_counter()
                print(f"process for use_scalefactor == False -- Time Elapsed: {end_time - start_time:.6f} seconds")
                print(f"process for use_scalefactor == False -- Time Elapsed: {end_time - start_time:.6f} seconds",file=f)

            #*** call sumw2() sum weights
            start_time = time.perf_counter()
            hprimary_subtract.Sumw2()
            end_time = time.perf_counter()
            print(f"hprimary_subtract.Sumw2() -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"hprimary_subtract.Sumw2() -- Time Elapsed: {end_time - start_time:.6f} seconds",file=f)

            start_time= time.perf_counter()
            hist3D_subisotope.Sumw2()
            end_time = time.perf_counter()
            print(f"hist3D_subisotope.Sumw2() -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"hist3D_subisotope.Sumw2() -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
            
            #*** cloning unscaled hist before scaling
            start_time = time.perf_counter()
            hsubisotope_unsc_err = hist3D_subisotope.Clone("hsubisotope_unsc_err")
            end_time = time.perf_counter()
            print(f"clone unscaled hists before scaling -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"clone unscaled hists before scaling -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)

            #*** scaling subisotope histogram by scalefactor
            print(f"Scaling contaminant {subisotope[i]}'s histogram by {Scalefactor}", file=f)
            print(f"Scaling contaminant {subisotope[i]}'s histogram by {Scalefactor}")
            start_time = time.perf_counter()
            hist3D_subisotope.Scale(Scalefactor)
            end_time = time.perf_counter()
            print(f"scaling contaminant {subisotope[i]}'s histogram by scalefactor -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"scaling contaminant {subisotope[i]}'s histogram by scalefactor -- Time Elapsed: {end_time - start_time:.6f} seconds", file=f)
                            
            hsubisotope_scaled_err = ROOT.TH3D(f"hsubisotope_scaled_err_{subisotope[i]}", f"hsubisotope_scaled_err_{subisotope[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
            hsubisotope_scaled_err.Reset() #clear contents

            #scale the subisotope hist uncertainties by the scalefactor uncertainty
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):

                        # info before scaling
                        sub_bincont_raw = hsubisotope_unsc_err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_raw = hsubisotope_unsc_err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                                
                        #info after scaling
                        sub_bincont_scaled = hist3D_subisotope.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_scaled = hist3D_subisotope.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_scaled_corr = sub_binconterror_scaled * ScalefactorforbinUncertainty
    
                        hsubisotope_scaled_err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                        hsubisotope_scaled_err.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)

                        # fix error in this histogram
                        hist3D_subisotope.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                        hist3D_subisotope.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)
                
                
            # a check  
            if hprimary_subtract.GetEntries() == 0:
                print(Fore.RED + "ERROR: hprimary_subtract has no entries.", file=f)
                print(Fore.RED + "ERROR: hprimary_subtract has no entries.")

            start_time = time.perf_counter()
            #now propagate the uncertainty: new prim = old prim - scaled subisotope ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
            print("\nSubtracting from primary ...")
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        #print("hprimary X bins", hprimary_subtract.GetNbinsX())
                        #print("hprimary Y bins", hprimary_subtract.GetNbinsY())
                        #print("hprimary Z bins", hprimary_subtract.GetNbinsZ())
                        # to check to be sure hist info hasn't changed
                        #prim_bincont = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        #print("prim bin_cont", prim_bincont)
                        prim_binconterr = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        #sub_bincont = hist3D_subisotope.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterr = hist3D_subisotope.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        #prop_uncer = sqrt(pow(prim_binconterr, 2) + pow(sub_binconterr, 2))
                        '''print(
                                "prim bincont =", prim_bincont,
                                "error =", prim_binconterr,
                                "sub bincont =", sub_bincont,
                                "error =", sub_binconterr,
                                "prop unc =", prop_uncer
                            )'''
                            
                        #info before scaling
                        prim_bincont_raw = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        prim_binconterror_raw = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_bincont_raw = hsubisotope_unsc_err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_raw = hsubisotope_unsc_err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            
                        #info after scaling
                        sub_bincont_scaled = hsubisotope_scaled_err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_scaled_corr = hsubisotope_scaled_err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
    
                        # //* subtract *//
                        prim_minus_sub = prim_bincont_raw - sub_bincont_scaled

                        '''if prim_bincont_raw !=0 and sub_bincont_scaled != 0:
                            print(f"prim_bincont_raw - sub_bincont_scaled = {prim_bincont_raw} - {sub_bincont_scaled}", file=f)'''
                        # propagating uncertainty
                        #approach 1: total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
                        #prop_uncertainty = math.sqrt(pow(prim_binconterror_raw, 2) + pow(sub_binconterror_scaled_corr, 2))
    
                        # Approach 2: Scaling error = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor)^2)
                        #               Total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
                        #print(ScalefactorforbinUncertainty, sub_bincont_scaled, Scalefactor)
                        if sub_bincont_scaled != 0:
                            error_scaling_sub = sub_bincont_scaled * math.sqrt(pow((sub_binconterror_scaled_corr / ScalefactorforbinUncertainty / sub_bincont_scaled), 2) + pow((Scalefactor_error / Scalefactor), 2))
                        else:
                            error_scaling_sub = 0                    
                        prop_uncert_total = math.sqrt(pow(prim_binconterror_raw, 2) + pow(error_scaling_sub, 2))
    
                        # Subtract and set error
                        # got rid of this if statement 5/9/2025 to test
                        #if prim_bincont_raw > 0 and sub_bincont_raw > 0:
                        hprimary_subtract.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sub)
                        # hprimary_sub.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncertainty)
                        hprimary_subtract.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                        hprimary_subtract.SetDrawOption("box")
                                
                        
            
            end_time = time.perf_counter()
            print(f"Subtracting contaminant from primary -- Time Elapsed: {end_time - start_time:.6f} seconds")
            print(f"Subtracting contaminant from primary -- Time Elapsed: {end_time - start_time:.6f} seconds",file=f)
            
            #check the errors after Cd subtractions
            # removing to save time, can add back 
            '''for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        # before scaling and subtraction
                        prim_bincont_raw = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        prim_binconterror_raw = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        # after scaling and subtraction
                        prim_bincont = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        prim_binconterr = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        if prim_bincont_raw > 0 and prim_bincont > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            print("****bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", subisotope[i], "sub =", prim_bincont_raw, ", error =", prim_binconterror_raw, ", error cal =", sqrt(prim_bincont_raw), ", %error =", (prim_binconterror_raw / prim_bincont_raw) * 100, ", prim bincont af", subisotope[i], "sub =", prim_bincont, ", error =", prim_binconterr, ", error cal =", sqrt(prim_bincont), ", %error =", (prim_binconterr / prim_bincont) * 100, file=f)'''
                    
            
            # check binning
            # removing to save time, can add back
            '''print(f"Subisotope Histogram Name (after scaling): {hist3D_subisotope.GetName()}", file=f)
            print(f"X-axis Bins: {hist3D_subisotope.GetNbinsX()}, Range: ({hist3D_subisotope.GetXaxis().GetXmin()}, {hist3D_subisotope.GetXaxis().GetXmax()})", file=f)
            print(f"Y-axis Bins: {hist3D_subisotope.GetNbinsY()}, Range: ({hist3D_subisotope.GetYaxis().GetXmin()}, {hist3D_subisotope.GetYaxis().GetXmax()})", file=f)
            print(f"Z-axis Bins: {hist3D_subisotope.GetNbinsZ()}, Range: ({hist3D_subisotope.GetZaxis().GetXmin()}, {hist3D_subisotope.GetZaxis().GetXmax()})", file=f)
            x_low_edge = hist3D_subisotope.GetXaxis().GetBinLowEdge(1)
            y_low_edge = hist3D_subisotope.GetYaxis().GetBinLowEdge(1)
            z_low_edge = hist3D_subisotope.GetZaxis().GetBinLowEdge(1)
            print(f"X-axis first bin low edge: {x_low_edge}", file=f)
            print(f"Y-axis first bin low edge: {y_low_edge}", file=f)
            print(f"Z-axis first bin low edge: {z_low_edge}", file=f)'''
            
        


            # **** REBINNED SUBTRACTION **** #
            print() 
            print("\n", file=f)
            if info['subtraction_settings']['do_rebinned_subtraction'] == True:
                print("Now subtracting rebinned primary ...\n", file=f)

                # ************* Preparing Rebinned subtraction
                # Get histogram to be subtracted; hprimary is be used as a check of subtractions
                hprimary_rebinned = hist3D_primary.Clone("hprimary_rebinned")
                hprimary_rebinned.RebinX(20)
                hprimary_subtract_rebinned = hist3D_primary.Clone("hprimary_subtract_rebinned")
                hprimary_subtract_rebinned.RebinX(20)
                vprimary_histsbbb_rebinned = []
                vsubisotope_histsbbb_rebinned = []
                
                hsub3D = hist3D_subisotope.Clone("hsub3D_" + str(subisotope[i]))
                hsub3D.RebinX(20)
                hist3D_subisotope_rebinned = hsub3D
                print(f"Subisotope Histogram Name (for rebinned subtraction): {hist3D_subisotope_rebinned.GetName()}", file=f)
                print(f"X-axis Bins: {hist3D_subisotope_rebinned.GetNbinsX()}, Range: ({hist3D_subisotope_rebinned.GetXaxis().GetXmin()}, {hist3D_subisotope_rebinned.GetXaxis().GetXmax()})", file=f)
                print(f"Y-axis Bins: {hist3D_subisotope_rebinned.GetNbinsY()}, Range: ({hist3D_subisotope_rebinned.GetYaxis().GetXmin()}, {hist3D_subisotope_rebinned.GetYaxis().GetXmax()})", file=f)
                print(f"Z-axis Bins: {hist3D_subisotope_rebinned.GetNbinsZ()}, Range: ({hist3D_subisotope_rebinned.GetZaxis().GetXmin()}, {hist3D_subisotope_rebinned.GetZaxis().GetXmax()})", file=f)
                x_low_edge = hist3D_subisotope_rebinned.GetXaxis().GetBinLowEdge(1)
                y_low_edge = hist3D_subisotope_rebinned.GetYaxis().GetBinLowEdge(1)
                z_low_edge = hist3D_subisotope_rebinned.GetZaxis().GetBinLowEdge(1)
                print(f"X-axis first bin low edge: {x_low_edge}", file=f)
                print(f"Y-axis first bin low edge: {y_low_edge}", file=f)
                print(f"Z-axis first bin low edge: {z_low_edge}", file=f)

                print("ratio of proton scalers " + str(primaryisotope) + "/" + str(subisotope[i]) + " = " + str(ratios[i]), file=f)
                Scalefactor = 0
                
                
                #print("subisotope[" + str(i) + "] =", subisotope[i], ", subisotope_assay[" + str(i) + "] =", subisotope_assay[i])
                primary_assay = info['assay'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{primaryisotope}_sample']
                subisotope_assay = info['assay'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{subisotope[i]}_sample']
                primary_assay_err = info['assay_err'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{primaryisotope}_sample']
                subisotope_assay_err = info['assay_err'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{subisotope[i]}_sample']
                # *** calculate scale factor from proton scalers and target compositions and masses
                print("****subisotope is ="+str(subisotope[i])+str(primaryelement), file=f)
                print("primary_assay =", primary_assay, ", subisotope_assay =", subisotope_assay, file=f)
                print("calculating Scalefactor:", file=f)
                print("Scalefactor = ((ratios[i] * primary_assay)/subisotope_assay) * (primary_mass * subisotope_molarmass[i])/(subisotope_targmass[i] * primary_molarmass);", file=f)
                Scalefactor = ((ratios[i] * primary_assay) / subisotope_assay) * ((primary_targmass * subisotope_molarmass[i]) / (subisotope_targmass[i] * primary_molarmass))
                print("Scalefactor = ((" + str(ratios[i]) + " * " + str(primary_assay) + ")/" + str(subisotope_assay) + ")" + " * (" + str(primary_targmass) + " * " + str(subisotope_molarmass[i]) + ")/(" + str(subisotope_targmass[i]) + " * " + str(primary_molarmass) + ")", file=f)
                print("Scalefactor for " + str(subisotope[i]) +str(primaryelement)+ " =", Scalefactor, file=f)
                
                
                # *** scale factor uncertainty
                Scalefactor_error = 0
                ScalefactorforbinUncertainty = 0
                print("calculating Scalefactor uncertainty:", file=f)
                Scalefactor_error = sqrt(pow(Scalefactor, 2) * (pow((primary_assay_err / primary_assay), 2) + pow((subisotope_assay_err / subisotope_assay), 2) + pow((primary_targmass_err / primary_targmass), 2) + pow((subisotope_targmass_err[i] / subisotope_targmass[i]), 2)))
                print("Scalefactor_error = sqrt(pow(Scalefactor, 2) * (pow((primary_assay_err / primary_assay), 2) + pow((subisotope_assay_err / subisotope_assay), 2) + pow((primary_targmass_err / primary_targmass), 2) + pow((subisotope_targmass_err / subisotope_targmass[i]), 2)))", file=f)
                print("Scalefactor_error = sqrt(pow(" + str(Scalefactor) + ", 2) * (pow((" + str(primary_assay_err) + "/" + str(primary_assay) + "), 2) + pow((" + str(subisotope_assay_err) + "/" + str(subisotope_assay) + "), 2) + pow((" + str(primary_targmass_err) + "/" + str(primary_targmass) + "), 2) + pow((" + str(subisotope_targmass_err[i]) + "/" + str(subisotope_targmass[i]) + "), 2)))", file=f)
                print("Scalefactor uncertainty for " + str(subisotope[i]) + " =", Scalefactor_error, file=f)
                ScalefactorforbinUncertainty = 1 + Scalefactor_error / Scalefactor
                print("Scalefactor for bin uncertainty =", ScalefactorforbinUncertainty, "%", file=f)
                
                # *** call sumw2()
                hprimary_subtract_rebinned.Sumw2()
                hist3D_subisotope_rebinned.Sumw2()

                hprimary_subtract = TH3D("hprimary_subtract_sub" + str(subisotope[i]), "hprimary_subtract_sub" + str(subisotope[i]), hprimary_subtract_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_subtract_rebinned.GetNbinsY(), 0, 20, hprimary_subtract_rebinned.GetNbinsZ(), 0, 20)
                hprimary_subtract.Reset()
                hsubisotope_unsc_err = TH3D("hsubisotope_unsc_err" + str(subisotope[i]), "hsubisotope_unsc_err" + str(subisotope[i]), hprimary_subtract_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_subtract_rebinned.GetNbinsY(), 0, 20, hprimary_subtract_rebinned.GetNbinsZ(), 0, 20)
                hsubisotope_unsc_err.Reset()
                hsubisotope_scaled_err = TH3D("hsubisotope_scaled_err" + str(subisotope[i]), "hsubisotope_scaled_err" + str(subisotope[i]), hprimary_subtract_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_subtract_rebinned.GetNbinsY(), 0, 20, hprimary_subtract_rebinned.GetNbinsZ(), 0, 20)
                hsubisotope_scaled_err.Reset()

                prim_bincont_raw = 0
                prim_binconterror_raw = 0
                sub_bincont_raw = 0
                sub_binconterror_raw = 0
                sub_bincont_scaled = 0
                sub_binconterror_scaled = 0
                sub_binconterror_scaled_corr = 0
                prop_uncertainty = 0

                for numofbinsx in range(hprimary_subtract_rebinned.GetNbinsX()):
                    for numofbinsy in range( hprimary_subtract_rebinned.GetNbinsY()):
                        for numofbinsz in range( hprimary_subtract_rebinned.GetNbinsZ()):

                            prim_bincont_raw = hprimary_subtract_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterror_raw = hprimary_subtract_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont_raw = hist3D_subisotope_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_raw = hist3D_subisotope_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            hprimary_subtract.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_bincont_raw)
                            hprimary_subtract.SetBinError(numofbinsx, numofbinsy, numofbinsz, prim_binconterror_raw)
                            hsubisotope_unsc_err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_raw)
                            hsubisotope_unsc_err.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_raw)
                            #if prim_bincont_raw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            #    print("*bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincont_raw, ", error raw =", prim_binconterror_raw, ", %error =", (prim_binconterror_raw / prim_bincont_raw) * 100, ", error cal =", sqrt(prim_bincont_raw), ", sec", subisotope[i], "bincont =", sub_bincont_raw, ", error raw =", sub_binconterror_raw, ", error cal =", sqrt(sub_bincont_raw))

                # Scale contaminant 3D by scalefactor
                hist3D_subisotope_rebinned.Scale(Scalefactor)

                # Scale the uncertainties by the scalefactor uncertainty
                # print("**subisotope is =", subisotope[i])

                for numofbinsx in range(hprimary_subtract_rebinned.GetNbinsX()):
                    for numofbinsy in range(hprimary_subtract_rebinned.GetNbinsY()):
                        for numofbinsz in range(hprimary_subtract_rebinned.GetNbinsZ()):
                            # Info before scaling
                            prim_bincont_raw = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterror_raw = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont_raw = hsubisotope_unsc_err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_raw = hsubisotope_unsc_err.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            # Info after scaling
                            sub_bincont_scaled = hist3D_subisotope_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_scaled = hist3D_subisotope_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_scaled_corr = sub_binconterror_scaled * ScalefactorforbinUncertainty

                            hsubisotope_scaled_err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                            hsubisotope_scaled_err.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)

                            hist3D_subisotope_rebinned.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                            hist3D_subisotope_rebinned.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)

                for numofbinsx in range(hprimary_subtract_rebinned.GetNbinsX()):
                    for numofbinsy in range(hprimary_subtract_rebinned.GetNbinsY()):
                        for numofbinsz in range(hprimary_subtract_rebinned.GetNbinsZ()):
                            # To check if histogram info hasn't changed
                            prim_bincont = hprimary_subtract_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterr = hprimary_subtract_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont = hist3D_subisotope_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterr = hist3D_subisotope_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            prop_uncer = sqrt(pow(prim_binconterr, 2) + pow(sub_binconterr, 2))

                            # Info before scaling
                            prim_bincont_raw = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterror_raw = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont_raw = hsubisotope_unsc_err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_raw = hsubisotope_unsc_err.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            # Info after scaling
                            sub_bincont_scaled = hsubisotope_scaled_err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_scaled_corr = hsubisotope_scaled_err.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            # Propagating uncertainty
                            prim_minus_sec = prim_bincont_raw - sub_bincont_scaled
                            prop_uncertainty = sqrt(pow(prim_binconterror_raw, 2) + pow(sub_binconterror_scaled_corr, 2))
                            if sub_bincont_scaled != 0:
                                error_scaling_sub = sub_bincont_scaled * sqrt(
                                    pow((sub_binconterror_scaled_corr / ScalefactorforbinUncertainty / sub_bincont_scaled), 2) +
                                    pow((Scalefactor_error / Scalefactor), 2)
                                    )
                            else:
                                error_scaling_sub = 0.0
                            prop_uncert_total = sqrt(pow(prim_binconterror_raw, 2) + pow(error_scaling_sub, 2))

                            if prim_bincont_raw > 0 and sub_bincont_raw > 0:
                                hprimary_subtract_rebinned.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sec)
                                # hprimary_subtract_rebinned.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncertainty)
                                hprimary_subtract_rebinned.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                                hprimary_subtract_rebinned.SetDrawOption("box")
                
                            if prim_bincont_raw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                                # Few lines to check scaling
                                # print("***check subtraction...")
                                print(f"***bin x,y,z = {numofbinsx},{numofbinsy},{numofbinsz}, prim bincont = {prim_bincont_raw}, error raw = {prim_binconterror_raw}, %error = {(prim_binconterror_raw / prim_bincont_raw) * 100}, error cal = {sqrt(prim_bincont_raw)}, subisotope {subisotope[i]}, bincont = {sub_bincont_raw}, error = {sub_binconterror_raw}, cal error = {sqrt(sub_bincont_raw)}, scaled subisotope bincont = {sub_bincont_scaled}, scaled subisotope error = {(sub_binconterror_scaled_corr / ScalefactorforbinUncertainty)}, total scaling error (scalef err + bincont err) = {error_scaling_sub}, bincont of 114 af {subisotope[i]} sub = {prim_minus_sec}, error (prop_uncert) = {prop_uncert_total}, %error = {(prop_uncert_total / prim_minus_sec) * 100}", file=f)
                                # To check to be sure hist info hasn't changed
                                # print("^^^bin xyz ", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincont, ", error =", prim_binconterr, ", sec =", sub_bincont, ", error =", sub_binconterr, ", prop error =", prop_uncer)
                
                #write rebinned histograms
                primary_highbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_highbinE'])
                primary_lowbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_lowbinE'])
                #hprimary_rebinned.Write()
            
                hprimary_rebinned_yx = hprimary_rebinned.Project3D("yx")
                hprimary_rebinned_yx_projx_qval_cut = hprimary_rebinned_yx.ProjectionX("hprimary_rebinned_yx_projx", primary_lowbin, primary_highbin)
            

                #hprimary_subtract_rebinned.Write()
                hprimary_subtract_rebinned_yx = hprimary_subtract_rebinned.Project3D("yx")
                hprimary_subtract_rebinned_yx_projx_qval_cut = hprimary_subtract_rebinned_yx.ProjectionX("hprimary_subtract_rebinned_yx_projx", primary_lowbin, primary_highbin)
            

                #fileout.cd()
                hprimary_rebinned_yx_projx_qval_cut.Write()
                hprimary_subtract_rebinned_yx_projx_qval_cut.Write()
            
        #q-value cuts
        primary_highbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_highbinE'])
        primary_lowbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_lowbinE'])
        
        print("Writing histograms ...\n")
        #write histograms
        start_time = time.perf_counter()
        hprimary_yx = hprimary.Project3D("yx")
        hprimary_yx_projx = hprimary_yx.ProjectionX("hprimary_yx_projx")
        hprimary_yx_projx_qval_cut = hprimary_yx.ProjectionX("hprimary_yx_projx_qval_cut", primary_lowbin, primary_highbin)
        
        fileout.cd()
        hprimary_yx_projx.Write()
        hprimary_yx_projx_qval_cut.Write()
        
        hprimary.Write()
        hprimary_subtract.Write()
        subtracted_highbin = hprimary_subtract.GetYaxis().FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_highbinE'])
        subtracted_lowbin = hprimary_subtract.GetYaxis().FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_lowbinE'])
        hprimary_subtract_yx = hprimary_subtract.Project3D("yx")
        hprimary_subtract_yx_projx = hprimary_subtract_yx.ProjectionX("hprimary_subtract_yx_projx")
        hprimary_subtract_yx_projx_qval_cut = hprimary_subtract_yx.ProjectionX("hprimary_subtract_yx_projx_qval_cut", subtracted_lowbin, subtracted_highbin)
        
        fileout.cd()
        hprimary_subtract_yx_projx.Write()
        hprimary_subtract_yx_projx_qval_cut.Write()
        end_time = time.perf_counter()
        print(f"projecting and writing final histograms -- Time Elapsed: {end_time - start_time:.6f} seconds")
        print(f"projecting and writing final histograms -- Time Elapsed: {end_time - start_time:.6f} seconds",file=f)

    if info['use_scalefactor'] == True:
        with open('scalefactors.txt', 'w') as f:
            for line in scalefactors:
            # Unpack the elements in the list or tuple
                f.write(f"{line[0]} {line[1]}\n")

    fileout.Write()
    return filepath