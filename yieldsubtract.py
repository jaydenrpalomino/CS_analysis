import ROOT
import math
from math import sqrt
from ROOT import TH1D, TH2D, TH3D, TCanvas, TFile, TGraph, TLegend, gPad, Form, kBlack, kBlue, kRed, kCyan, kViolet, kGreen
import yaml
import numpy as np
import array as arr
from datetime import datetime
from get_directory import get_directory
from get_directory import save_yaml
import sys

yaml_file = 'primary_and_subordinate_isotope_info.yml'


# convert En (eV) to TOF (ns)
# TOF = sqrt((0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/(En1 * speedoflight * speedoflight))*1e9;
def En22tof(En1):
    return 20.234 * math.sqrt(939.565379e6 / (2 * En1 * math.pow(2.997924589e8, 2))) * 1e9


# convert TOF (ns) to En (eV)
# En = (0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/((tof1)/1e9)/((tof1)/1e9)/(speedoflight * speedoflight)
def tof22En(tof1):
    return (0.5 * 939.565379e6 * 20.234 * 20.234)/((tof1)/1e9)/((tof1)/1e9)/(2.99792458e8 * 2.99792458e8)



def yieldsubtract(hist3D_primary, hist3D_subisotope, primaryelement, primaryisotope, subisotope, ratios):

    #open yaml file as info[]
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)

    yearofdata = info['yearofdata']
    key_path = f'contam_subtr_{primaryelement}{primaryisotope}'
    filepath = str(get_directory(yearofdata, info, key_path, yaml_file, 'contam_subtr', primaryelement, primaryisotope, subisotope))
    print("contamsubtr filepath ", filepath)
    fileout = ROOT.TFile(filepath, "RECREATE")

    #open txt file to print output
    with open(f"yieldsubtract_output_{primaryelement}{primaryisotope}_{yearofdata}.txt", "w") as f:

        #print date and time in output file
        now = datetime.now()
        formatted_date = now.strftime("%m-%d-%Y") 
        formatted_time = now.strftime("%H:%M") 
        print("Date and time of analysis: ", formatted_date, formatted_time, file=f)
        print("\n", file=f)


        #define histograms
        hprimary = TH3D()
        hprimary_subtract = TH3D()
        hprimaryn = TH3D()
        hprimary_rebinned = TH3D()
        hprimary_subtract_rebinned = TH3D()
        hprimary_yx = TH2D()
        hprimary_subtract_yx = TH2D()
        hprimary_yx_projx = TH1D()
        hprimary_subtract_yx_projx = TH1D()
        hist3D_subisotope_orig = {}

        
        #q value windows
        #primary_low = info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_low']
        #primary_high = info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_high']
        primarylowbin = []
        primaryhighbin = []
        


        #get histograms: hprimary and all the subisotope hists
        lowenfactor = 1
        hprimary = hist3D_primary.Clone("hprimary")
        hprimary.RebinX(lowenfactor)
        hprimary_subtract = hist3D_primary.Clone("hprimary_subtract")
        hprimary_subtract.RebinX(lowenfactor)


        for i in range(0,len(subisotope)):
            hsubisotope3D_orig = hist3D_subisotope[i].Clone("hsub3D_orig_"+str(primaryelement)+str(subisotope[i]))
            hsubisotope3D_orig.RebinX(lowenfactor)
            hist3D_subisotope_orig[i] = hsubisotope3D_orig
            hist3D_subisotope_orig[i].Write()
            

        #hist for axes setting
        #hprimaryn = (TH3D*)hist3D_primary->Clone("hprimarynn");   #set axis and vector sizes
        hprimaryn = hprimary.Clone("hprimarynn")
        EsumAxis = hprimaryn.GetYaxis()

        
        #primary window bins
        #for qvwindow in range(len(primary_low)):
            #primarylowbin.append(EsumAxis.FindBin(primary_low[qvwindow]))
            #primaryhighbin.append(EsumAxis.FindBin(primary_high[qvwindow]))
        

        
        print("\n")

        print("\n******************** SUBTRACTING CONTAMINANTS TO GET YIELD *************************\n")
        print("***Contaminant Subtraction***", file=f)
        #Relative atomic masses of Cd isotopes: published by M. Wang, G. Audi, A.H. Wapstra, F.G. Kondev, M. MacCormick, X. Xu, and B. Pfeiffer in The AME2012 Atomic Mass Evaluation
        primary_targmass = info['targetmass'][f'targmass_{primaryelement}{primaryisotope}']
        primary_targmass_err = info['targetmass_err'][f'targmass_{primaryelement}{primaryisotope}']
        primary_molarmass = info['molarmass'][f'molarmass_{primaryelement}{primaryisotope}']
        
        #define subisotope target mass(in mg) and molar mass
        subisotope_targmass = {}
        subisotope_targmass_err = {}
        subisotope_molarmass = {}
        for i in range(len(subisotope)):
            subisotope_targmass[i] = info['targetmass'][f'targmass_{primaryelement}{subisotope[i]}']
            subisotope_targmass_err[i] = info['targetmass_err'][f'targmass_{primaryelement}{subisotope[i]}']
            subisotope_molarmass[i] = info['molarmass'][f'molarmass_{primaryelement}{subisotope[i]}']
    
        # Get ratios
        # Ratios will be calculated based on proton scalers such that
        # the first element of ratios will be primary/subisotope[0],
        # the second element of ratios will be primary/subisotope[1], ...
        # Ratios of proton scalers
        
        print("ratios length", len(ratios), file=f)
        for i in range(len(ratios)):
            print("ratio of proton scalers: " + str(primaryisotope)+"/"+str(subisotope[i]) +" = "+ str(ratios[i]), file=f)

        #define primary and subordinate assays based on the samples' assay documents
        # Normalize subisotopes to primary and subtract using calculated scale factor
        #primary_assay = {}
        #subisotope_assay = {}
        #primary_assay_err = {}
        #subisotope_assay_err = {}

        #ratios come from proton scalers
        
        scalefactors = []
        for i in range(0, len(ratios)):
            #check binning
            print(f"Subisotope Histogram Name (before alteration): {hist3D_subisotope_orig[i].GetName()}", file=f)
            print(f"X-axis Bins: {hist3D_subisotope_orig[i].GetNbinsX()}, Range: ({hist3D_subisotope_orig[i].GetXaxis().GetXmin()}, {hist3D_subisotope_orig[i].GetXaxis().GetXmax()})", file=f)
            print(f"Y-axis Bins: {hist3D_subisotope_orig[i].GetNbinsY()}, Range: ({hist3D_subisotope_orig[i].GetYaxis().GetXmin()}, {hist3D_subisotope_orig[i].GetYaxis().GetXmax()})", file=f)
            print(f"Z-axis Bins: {hist3D_subisotope_orig[i].GetNbinsZ()}, Range: ({hist3D_subisotope_orig[i].GetZaxis().GetXmin()}, {hist3D_subisotope_orig[i].GetZaxis().GetXmax()})", file=f)
            x_low_edge = hist3D_subisotope_orig[i].GetXaxis().GetBinLowEdge(1)
            y_low_edge = hist3D_subisotope_orig[i].GetYaxis().GetBinLowEdge(1)
            z_low_edge = hist3D_subisotope_orig[i].GetZaxis().GetBinLowEdge(1)
            print(f"X-axis first bin low edge: {x_low_edge}", file=f)
            print(f"Y-axis first bin low edge: {y_low_edge}", file=f)
            print(f"Z-axis first bin low edge: {z_low_edge}", file=f)

            # initialize Scalefactor
            Scalefactor = 0.0
        
            # define assay info from yaml file
            primary_assay = info['assay'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{primaryisotope}_sample'] #percent of subisotope in primary sample
            subisotope_assay = info['assay'][f'percent_of_{primaryelement}{subisotope[i]}_in_{primaryelement}{subisotope[i]}_sample'] #percent of subisotope in subisotope sample
            
            #*** calculate scale factor from proton scalers and target compositions and masses
            print("calculating Scalefactors ...")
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
            print("Scalefactor for "+str(subisotope[i])+str(primaryelement)+" = "+str(Scalefactor)+"\n", file=f)
            print("Scalefactor for "+str(subisotope[i])+str(primaryelement)+" = "+str(Scalefactor)+"\n")
            #*** scale factor uncertainty
            Scalefactor_error = 0
            ScalefactorforbinUncertainty = 0
            print("calculating Scalefactor uncertainty:", file=f)
        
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
            print("Scalefactor uncertainty for "+str(subisotope[i])+str(primaryelement)+" = "+str(Scalefactor_error), file=f)
            print("Scalefactor uncertainty for "+str(subisotope[i])+str(primaryelement)+" = "+str(Scalefactor_error))
            ScalefactorforbinUncertainty = 1 + Scalefactor_error / Scalefactor
            print("Scalefactor for bin uncertainty = "+str(ScalefactorforbinUncertainty)+"%\n", file=f)
            
        
            #*** call sumw2()
            hprimary_subtract.Sumw2()

            hist3D_subisotope_orig[i].Sumw2()

            #*** check the errors before Cd scaling and subtractions
            #output_file = open("output_file.txt", "w")
            #output_file2 = open("output_file2.txt", "w")

            hprim_con_n_Err = ROOT.TH3D(f"hprim_con_n_Err_subtract_{subisotope[i]}", f"hprim_con_n_Err_subtract_{subisotope[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
            hprim_con_n_Err.Reset()
            hsub_con_n_Err_unsc = ROOT.TH3D(f"hsub_con_n_Err_unsc_{subisotope[i]}", f"hsub_con_n_Err_unsc_{subisotope[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
            hsub_con_n_Err_unsc.Reset()
            hsub_con_n_Err_scaled = ROOT.TH3D(f"hsub_con_n_Err_scaled_{subisotope[i]}", f"hsub_con_n_Err_scaled_{subisotope[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
            hsub_con_n_Err_scaled.Reset()

            prim_bincont_raw = 0
            prim_binconterror_raw = 0
            sub_bincont_raw = 0
            sub_binconterror_raw = 0
            sub_bincont_scaled = 0
            sub_binconterror_scaled = 0
            sub_binconterror_scaled_corr = 0
            prop_uncertainty = 0

            
        
            #output_file = open(f"/data2/lansce/jr2514/yields/errortracking_before_{subisotope[i]}{primaryelement}_subtract_jr2514.txt", "w")
            #output_file2 = open(f"/data2/lansce/jr2514/yields/errortracking_after_{subisotope[i]}{primaryelement}_subtract_jr2514.txt", "w")

            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                #print("first loop")
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    #print("middle loop")
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        #print("lowest loop")
                    
                        prim_bincont_raw = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz) #zero
                        prim_binconterror_raw = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_bincont_raw = hist3D_subisotope_orig[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_raw = hist3D_subisotope_orig[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        hprim_con_n_Err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_bincont_raw)
                        hprim_con_n_Err.SetBinError(numofbinsx, numofbinsy, numofbinsz, prim_binconterror_raw)
                        hsub_con_n_Err_unsc.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_raw)
                        hsub_con_n_Err_unsc.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_raw)
                        #if prim_bincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            #print("*bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincontraw,
                                    #", error raw =", prim_binconterrorraw, ", %error =", (prim_binconterrorraw / prim_bincontraw) * 100,
                                    #", error cal =", math.sqrt(prim_bincontraw), ", sub", subisotope[i], "bincont =", subbincontraw,
                                    #", error raw =", subbinconterrorraw, ", error cal =", math.sqrt(subbincontraw))
                            
                            
            # scale contaminant 3d by scalefactor
            print(f"Scaling {subisotope[i]}'s histogram by {Scalefactor}", file=f)
            hist3D_subisotope_orig[i].Scale(Scalefactor)
                            

             #scale the uncertainties by the scalefactor uncertainty
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        # info before scaling
                    
                        prim_bincont_raw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        #print("prim_bincont_raw", prim_bincont_raw)
                        prim_binconterror_raw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_bincont_raw = hsub_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        #print("sub_bincont_raw", sub_bincont_raw)
                        sub_binconterror_raw = hsub_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            
                        #info after scaling
                        sub_bincont_scaled = hist3D_subisotope_orig[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_scaled = hist3D_subisotope_orig[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_scaled_corr = sub_binconterror_scaled * ScalefactorforbinUncertainty

                        hsub_con_n_Err_scaled.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                        hsub_con_n_Err_scaled.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)

                        #if prim_bincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            #print("**check scaling...")
                            #print("**bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincontraw, ", error raw =", prim_binconterrorraw, ", %error =", (prim_binconterrorraw / prim_bincontraw) * 100, ", error cal =", sqrt(prim_bincontraw), ", sub", subisotope[i], ", bincont =", subbincontraw, ", error =", subbinconterrorraw, ", cal error =", sqrt(subbincontraw), ", scaled sub bincont =", subbincontscaled, ", scaled sub error =", subbinconterrorscaled, ", scaled sub error corrected =", subbinconterrorscaled_corr)

                        #if prim_bincontraw > 0:
                            #output_file.write("bin x,y,z = " + str(numofbinsx) + "," + str(numofbinsy) + "," + str(numofbinsz) + ", prim bincont = " + str(prim_bincontraw) + ", error raw = " + str(prim_binconterrorraw) + ", error cal = " + str(sqrt(prim_bincontraw)) + ", sub " + str(subisotope[i]) + ", bincont = " + str(subbincontraw) + ", error = " + str(subbinconterrorraw) + ", cal error = " + str(sqrt(subbincontraw)) + ", scaled sub bincont = " + str(subbincontscaled) + ", scaled sub error = " + str(subbinconterrorscaled) + ", scaled sub error corrected = " + str(subbinconterrorscaled_corr) + "\n")

                        hist3D_subisotope_orig[i].SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                        hist3D_subisotope_orig[i].SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)
            
                
            #now propagate the uncertainty: new prim = old prim - scaled subisotope ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
            if hprimary_subtract.GetEntries()>0:
                print(f"Checkpoint: hprimary_subtract has {hprimary_subtract.GetEntries()} entries.")
            else:
                print("ERROR: hprimary_subtract has no entries.", file=f)
                print("ERROR: hprimary_subtract has no entries.")
            
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        #print("hprimary X bins", hprimary_subtract.GetNbinsX())
                        #print("hprimary Y bins", hprimary_subtract.GetNbinsY())
                        #print("hprimary Z bins", hprimary_subtract.GetNbinsZ())
                        # to check to be sure hist info hasn't changed
                        prim_bincont = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        #print("prim bin_cont", prim_bincont)
                        prim_binconterr = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_bincont = hist3D_subisotope_orig[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterr = hist3D_subisotope_orig[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        prop_uncer = sqrt(pow(prim_binconterr, 2) + pow(sub_binconterr, 2))
                        '''print(
                                "prim bincont =", prim_bincont,
                                "error =", prim_binconterr,
                                "sub bincont =", sub_bincont,
                                "error =", sub_binconterr,
                                "prop unc =", prop_uncer
                            )'''
                            
                        #info before scaling
                        prim_bincont_raw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        prim_binconterror_raw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        sub_bincont_raw = hsub_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_raw = hsub_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            
                        #info after scaling
                        sub_bincont_scaled = hsub_con_n_Err_scaled.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        sub_binconterror_scaled_corr = hsub_con_n_Err_scaled.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        #*** propagating uncertainty
                        #approach 1: total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
                        prim_minus_sub = prim_bincont_raw - sub_bincont_scaled
                        prop_uncertainty = math.sqrt(pow(prim_binconterror_raw, 2) + pow(sub_binconterror_scaled_corr, 2))

                        # Approach 2: Scaling error = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor)^2)
                        #               Total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
                        #print(ScalefactorforbinUncertainty, sub_bincont_scaled, Scalefactor)
                        if sub_bincont_scaled != 0:
                            error_scaling_sub = sub_bincont_scaled * math.sqrt(pow((sub_binconterror_scaled_corr / ScalefactorforbinUncertainty / sub_bincont_scaled), 2) + pow((Scalefactor_error / Scalefactor), 2))
                        else:
                            error_scaling_sub = 0                    
                        prop_uncert_total = math.sqrt(pow(prim_binconterror_raw, 2) + pow(error_scaling_sub, 2))

                        # Subtract and set error
                        if prim_bincont_raw > 0 and sub_bincont_raw > 0:
                            hprimary_subtract.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sub)
                            # hprimary_sub.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncertainty)
                            hprimary_subtract.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                            hprimary_subtract.SetDrawOption("box")
                                
                        """
                        if numofbinsx >= 400 and numofbinsx <= 440:
                            # if prim_bincontraw != 0 and subbincontraw != 0:
                            print("$$$$***bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincontraw, ", error raw =", prim_binconterrorraw, ", error cal =", math.sqrt(prim_bincontraw), ", sub", subisotope[i], ", bincont =", subbincontraw, ", error =", subbinconterrorraw, ", cal error =", math.sqrt(subbincontraw), ", scaled sub bincont =", subbincontscaled, ", scaled sub error =", (subbinconterrorscaled_corr / ScalefactorforbinUncertainty), ", total scaling error (scalef err + bincont err) =", error_scaling_sub, ", bincont of 114 af", subisotope[i], "sub =", prim_minus_sub, ", prop uncert approach 1 =", prop_uncertainty, ", scaling error =", error_scaling_sub, ", prop_uncert approach 2 =", prop_uncert_total)
                        """

                        if prim_bincont_raw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            # Few lines to check scaling ...
                            # print("***check subtraction...")
                            # print("***bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincontraw, ", error raw =", prim_binconterrorraw, ", error cal =", math.sqrt(prim_bincontraw), ", sub", subisotope[i], ", bincont =", subbincontraw, ", error =", subbinconterrorraw, ", cal error =", math.sqrt(subbincontraw), ", scaled sub bincont =", subbincontscaled, ", scaled sub error =", (subbinconterrorscaled_corr / ScalefactorforbinUncertainty), ", scaled sub error corrected =", subbinconterrorscaled_corr, ", bincont of 114 af", subisotope[i], "sub =", prim_minus_sub, ", prop uncert approach 1 =", prop_uncertainty, ", scaling error =", error_scaling_sub, ", prop_uncert approach 2 =", prop_uncert_total)
                            print("***bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincont_raw, ", error raw =", prim_binconterror_raw, ", %error =", (prim_binconterror_raw/prim_bincont_raw)*100, ", error cal =", math.sqrt(prim_bincont_raw), ", sub", subisotope[i], ", bincont =", sub_bincont_raw, ", error =", sub_binconterror_raw, ", cal error =", math.sqrt(sub_bincont_raw), ", scaled sub bincont =", sub_bincont_scaled, ", scaled sub error =", (sub_binconterror_scaled_corr/ScalefactorforbinUncertainty), ", total scaling error (scalef err + bincont err) =", error_scaling_sub, ", bincont of 114 af", subisotope[i], "sub =", prim_minus_sub, ", error (prop_uncert) =", prop_uncert_total, ", %error =", (prop_uncert_total/prim_minus_sub)*100, file=f)
                            # To check and be sure hist info hasn't changed
                            # print("^^^bin xyz", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincont, ", error =", prim_binconterr, ", sub =", subbincont, ", error =", subbinconterr, ", prop error =", prop_uncer)

                        '''if prim_bincont_raw > 0:
                            output_file.write(">bin x,y,z = " + str(numofbinsx) + "," + str(numofbinsy) + "," + str(numofbinsz) + ", prim bincont = " + str(prim_bincont_raw) + ", error raw = " + str(prim_binconterror_raw) + ", error cal = " + str(math.sqrt(prim_bincont_raw)) + ", sub " + str(subisotope[i]) + ", bincont = " + str(sub_bincont_raw) + ", error = " + str(sub_binconterror_raw) + ", cal error = " + str(math.sqrt(sub_bincont_raw)) + ", scaled sub bincont = " + str(sub_bincont_scaled) + ", scaled sub error = " + str(sub_binconterror_scaled_corr/ScalefactorforbinUncertainty) + ", scaled sub error corrected = " + str(sub_binconterror_scaled_corr) + ", bincont of 114 af " + str(subisotope[i]) + " sub = " + str(prim_minus_sub) + ", prop uncert approach 1 = " + str(prop_uncertainty) + ", scaling error = " + str(error_scaling_sub) + ", prop_uncert approach 2 = " + str(prop_uncert_total) + "\n")
    '''
            #check the errors after Cd subtractions
            print()
            
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        # before scaling and subtraction
                        prim_bincont_raw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        prim_binconterror_raw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        # after scaling and subtraction
                        prim_bincont = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        prim_binconterr = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        if prim_bincont_raw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            print("****bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", subisotope[i], "sub =", prim_bincont_raw, ", error =", prim_binconterror_raw, ", error cal =", sqrt(prim_bincont_raw), ", %error =", (prim_binconterror_raw / prim_bincont_raw) * 100, ", prim bincont af", subisotope[i], "sub =", prim_bincont, ", error =", prim_binconterr, ", error cal =", sqrt(prim_bincont), ", %error =", (prim_binconterr / prim_bincont) * 100, file=f)
                        '''if prim_bincont_raw > 0:
                            output_file2.write("bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", subisotope[i], "sub =", prim_bincont_raw, ", error =", prim_binconterror_raw, ", error cal =", sqrt(prim_bincont_raw), ", %error =", (prim_binconterror_raw / prim_bincont_raw) * 100, ", prim bincont af", subisotope[i], "sub =", prim_bincont, ", error =", prim_binconterr, ", error cal =", sqrt(prim_bincont), ", %error =", (prim_binconterr / prim_bincont) * 100, file=f)
                    '''
        for i in range(len(subisotope)):    
            print(f"Subisotope Histogram Name (after scaling): {hist3D_subisotope_orig[i].GetName()}", file=f)
            print(f"X-axis Bins: {hist3D_subisotope_orig[i].GetNbinsX()}, Range: ({hist3D_subisotope_orig[i].GetXaxis().GetXmin()}, {hist3D_subisotope_orig[i].GetXaxis().GetXmax()})", file=f)
            print(f"Y-axis Bins: {hist3D_subisotope_orig[i].GetNbinsY()}, Range: ({hist3D_subisotope_orig[i].GetYaxis().GetXmin()}, {hist3D_subisotope_orig[i].GetYaxis().GetXmax()})", file=f)
            print(f"Z-axis Bins: {hist3D_subisotope_orig[i].GetNbinsZ()}, Range: ({hist3D_subisotope_orig[i].GetZaxis().GetXmin()}, {hist3D_subisotope_orig[i].GetZaxis().GetXmax()})", file=f)
            x_low_edge = hist3D_subisotope_orig[i].GetXaxis().GetBinLowEdge(1)
            y_low_edge = hist3D_subisotope_orig[i].GetYaxis().GetBinLowEdge(1)
            z_low_edge = hist3D_subisotope_orig[i].GetZaxis().GetBinLowEdge(1)
            print(f"X-axis first bin low edge: {x_low_edge}", file=f)
            print(f"Y-axis first bin low edge: {y_low_edge}", file=f)
            print(f"Z-axis first bin low edge: {z_low_edge}", file=f)
        
        print() 
        print("\n", file=f)
        if info['do_rebinned_subtraction'] == True:
            print("Now subtracting rebinned primary ...\n", file=f)

            # ************* Preparing Rebinned subtraction
            # Get histogram to be subtracted; hprimary is be used as a check of subtractions
            hprimary_rebinned = hist3D_primary.Clone("hprimary_rebinned")
            hprimary_rebinned.RebinX(20)
            hprimary_subtract_rebinned = hist3D_primary.Clone("hprimary_subtract_rebinned")
            hprimary_subtract_rebinned.RebinX(20)

            hist3D_subisotope_rebinned = {}
            vprimary_histsbbb_rebinned = []
            vsubisotope_histsbbb_rebinned = []
            
            for i in range(len(subisotope)):
                hsub3D = hist3D_subisotope[i].Clone("hsub3D_" + str(subisotope[i]))
                hsub3D.RebinX(20)
                hist3D_subisotope_rebinned[i] = hsub3D
                print(f"Subisotope Histogram Name (for rebinned subtraction): {hist3D_subisotope_rebinned[i].GetName()}", file=f)
                print(f"X-axis Bins: {hist3D_subisotope_rebinned[i].GetNbinsX()}, Range: ({hist3D_subisotope_rebinned[i].GetXaxis().GetXmin()}, {hist3D_subisotope_rebinned[i].GetXaxis().GetXmax()})", file=f)
                print(f"Y-axis Bins: {hist3D_subisotope_rebinned[i].GetNbinsY()}, Range: ({hist3D_subisotope_rebinned[i].GetYaxis().GetXmin()}, {hist3D_subisotope_rebinned[i].GetYaxis().GetXmax()})", file=f)
                print(f"Z-axis Bins: {hist3D_subisotope_rebinned[i].GetNbinsZ()}, Range: ({hist3D_subisotope_rebinned[i].GetZaxis().GetXmin()}, {hist3D_subisotope_rebinned[i].GetZaxis().GetXmax()})", file=f)
                x_low_edge = hist3D_subisotope_rebinned[i].GetXaxis().GetBinLowEdge(1)
                y_low_edge = hist3D_subisotope_rebinned[i].GetYaxis().GetBinLowEdge(1)
                z_low_edge = hist3D_subisotope_rebinned[i].GetZaxis().GetBinLowEdge(1)
                print(f"X-axis first bin low edge: {x_low_edge}", file=f)
                print(f"Y-axis first bin low edge: {y_low_edge}", file=f)
                print(f"Z-axis first bin low edge: {z_low_edge}", file=f)
            #get ratios
            for i in range(len(ratios)):
                print("ratio of proton scalers " + str(primaryisotope) + "/" + str(subisotope[i]) + " = " + str(ratios[i]), file=f)

            for i in range(len(ratios)):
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
                Scalefactor = ((ratios[i] * primary_assay) / subisotope_assay) * (primary_targmass * subisotope_molarmass[i]) / (subisotope_targmass[i] * primary_molarmass)
                print("Scalefactor = ((" + str(ratios[i]) + " * " + str(primary_assay) + ")/" + str(subisotope_assay) + ")" + " * (" + str(primary_targmass) + " * " + str(subisotope_molarmass[i]) + ")/(" + str(subisotope_targmass[i]) + " * " + str(primary_molarmass) + ")", file=f)
                print("Scalefactor for " + str(subisotope[i]) +str(primaryelement)+ " =", Scalefactor, file=f)
                print()
                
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
                print()
                
                # *** call sumw2()
                hprimary_subtract_rebinned.Sumw2()
                hist3D_subisotope_rebinned[i].Sumw2()

                hprim_con_n_Err = TH3D("hprim_con_n_Err_sub_reb_" + str(subisotope[i]), "hprim_con_n_Err_sub_reb_" + str(subisotope[i]), hprimary_subtract_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_subtract_rebinned.GetNbinsY(), 0, 20, hprimary_subtract_rebinned.GetNbinsZ(), 0, 20)
                hprim_con_n_Err.Reset()
                hsub_con_n_Err_unsc = TH3D("hsub_con_n_Err_unsc_reb_" + str(subisotope[i]), "hsub_con_n_Err_unsc_reb_" + str(subisotope[i]), hprimary_subtract_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_subtract_rebinned.GetNbinsY(), 0, 20, hprimary_subtract_rebinned.GetNbinsZ(), 0, 20)
                hsub_con_n_Err_unsc.Reset()
                hsub_con_n_Err_scaled = TH3D("hsub_con_n_Err_scaled_reb_" + str(subisotope[i]), "hsub_con_n_Err_scaled_reb_" + str(subisotope[i]), hprimary_subtract_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_subtract_rebinned.GetNbinsY(), 0, 20, hprimary_subtract_rebinned.GetNbinsZ(), 0, 20)
                hsub_con_n_Err_scaled.Reset()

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
                            sub_bincont_raw = hist3D_subisotope_rebinned[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_raw = hist3D_subisotope_rebinned[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            hprim_con_n_Err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_bincont_raw)
                            hprim_con_n_Err.SetBinError(numofbinsx, numofbinsy, numofbinsz, prim_binconterror_raw)
                            hsub_con_n_Err_unsc.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_raw)
                            hsub_con_n_Err_unsc.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_raw)
                            #if prim_bincont_raw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            #    print("*bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", prim_bincont_raw, ", error raw =", prim_binconterror_raw, ", %error =", (prim_binconterror_raw / prim_bincont_raw) * 100, ", error cal =", sqrt(prim_bincont_raw), ", sec", subisotope[i], "bincont =", sub_bincont_raw, ", error raw =", sub_binconterror_raw, ", error cal =", sqrt(sub_bincont_raw))

                # Scale contaminant 3D by scalefactor
                hist3D_subisotope_rebinned[i].Scale(Scalefactor)

                # Scale the uncertainties by the scalefactor uncertainty
                # print("**subisotope is =", subisotope[i])

                for numofbinsx in range(hprimary_subtract_rebinned.GetNbinsX()):
                    for numofbinsy in range(hprimary_subtract_rebinned.GetNbinsY()):
                        for numofbinsz in range(hprimary_subtract_rebinned.GetNbinsZ()):
                            # Info before scaling
                            prim_bincont_raw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterror_raw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont_raw = hsub_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_raw = hsub_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            # Info after scaling
                            sub_bincont_scaled = hist3D_subisotope_rebinned[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_scaled = hist3D_subisotope_rebinned[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_scaled_corr = sub_binconterror_scaled * ScalefactorforbinUncertainty

                            hsub_con_n_Err_scaled.SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                            hsub_con_n_Err_scaled.SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)

                            hist3D_subisotope_rebinned[i].SetBinContent(numofbinsx, numofbinsy, numofbinsz, sub_bincont_scaled)
                            hist3D_subisotope_rebinned[i].SetBinError(numofbinsx, numofbinsy, numofbinsz, sub_binconterror_scaled_corr)

                for numofbinsx in range(hprimary_subtract_rebinned.GetNbinsX()):
                    for numofbinsy in range(hprimary_subtract_rebinned.GetNbinsY()):
                        for numofbinsz in range(hprimary_subtract_rebinned.GetNbinsZ()):
                            # To check if histogram info hasn't changed
                            prim_bincont = hprimary_subtract_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterr = hprimary_subtract_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont = hist3D_subisotope_rebinned[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterr = hist3D_subisotope_rebinned[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            prop_uncer = sqrt(pow(prim_binconterr, 2) + pow(sub_binconterr, 2))

                            # Info before scaling
                            prim_bincont_raw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            prim_binconterror_raw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            sub_bincont_raw = hsub_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_raw = hsub_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            # Info after scaling
                            sub_bincont_scaled = hsub_con_n_Err_scaled.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            sub_binconterror_scaled_corr = hsub_con_n_Err_scaled.GetBinError(numofbinsx, numofbinsy, numofbinsz)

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
                
            print()
            #write rebinned histograms
            primary_highbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_highbinE'])
            primary_lowbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_lowbinE'])
            hprimary_rebinned.Write()
            hprimary_rebinned_yx = hprimary_rebinned.Project3D("yx")
            hprimary_rebinned_yx_projx_qval_cut = hprimary_rebinned_yx.ProjectionX("hprimary_rebinned_yx_projx", primary_lowbin, primary_highbin)
            hprimary_rebinned_yx_projx_qval_cut.Write()

            hprimary_subtract_rebinned.Write()
            hprimary_subtract_rebinned_yx = hprimary_subtract_rebinned.Project3D("yx")
            hprimary_subtract_rebinned_yx_projx_qval_cut = hprimary_subtract_rebinned_yx.ProjectionX("hprimary_subtract_rebinned_yx_projx", primary_lowbin, primary_highbin)
            hprimary_subtract_rebinned_yx_projx_qval_cut.Write()
            
    #q-value cuts
    primary_highbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_highbinE'])
    primary_lowbin = EsumAxis.FindBin(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_lowbinE'])
    
    #write histograms
    hprimary_yx = hprimary.Project3D("yx")
    hprimary_yx_projx = hprimary_yx.ProjectionX("hprimary_yx_projx")
    hprimary_yx_projx_qval_cut = hprimary_yx.ProjectionX("hprimary_yx_projx_qval_cut", primary_lowbin, primary_highbin)
    hprimary_yx_projx.Write()
    hprimary_yx_projx_qval_cut.Write()
    
    hprimary_subtract.Write()
    hprimary_subtract_yx = hprimary_subtract.Project3D("yx")
    hprimary_subtract_yx_projx = hprimary_subtract_yx.ProjectionX("hprimary_subtract_yx_projx")
    hprimary_subtract_yx_projx_qval_cut = hprimary_subtract_yx.ProjectionX("hprimary_subtract_yx_projx_qval_cut", primary_lowbin, primary_highbin)
    hprimary_subtract_yx_projx.Write()
    hprimary_subtract_yx_projx_qval_cut.Write()

    
    with open('scalefactors.txt', 'w') as f:
        for line in scalefactors:
        # Unpack the elements in the list or tuple
            f.write(f"{line[0]} {line[1]}\n")
    fileout.Write()