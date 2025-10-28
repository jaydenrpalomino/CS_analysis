########################################################
#   backg_subtract.py scales (to barium capture lines)  
#   and subtracts the neutron scattering background 
#   from the primary isotope's spectrum
#   JRP
########################################################


import ROOT
from ROOT import TH3D, TFile, TH1D, TH2D, TGraph, TCanvas
import yaml
import math
from math import sqrt
from colorama import Fore, Style, init
import ctypes
from get_directory import get_directory
from get_directory import save_yaml





def backg_subtract(yaml_file, hprimary, hprimary_subtract,  primaryelement, primaryisotope, hist3D_backg):
    init(autoreset = True) # for coloring output
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    key_path = f'backg_subtr_{primaryelement}{primaryisotope}'
    filename = str(get_directory(yearofdata, info, key_path, yaml_file, 'backg_subtr'))
    fileout = ROOT.TFile(filename, "RECREATE")

    
    backg_sample = info[f'year{yearofdata}']['backg_sample']
    
    
    #define histograms
    hprimary = TH3D()
    hprimaryn = TH3D()
    hscalefactors = TH3D()
    hprimary_rebinned = TH3D()
    hprimary_subtract_rebinned = TH3D()
    hprimary_subtract_backg_yx = TH2D()
    hprimary_subtract_backg_yx_projy = TH1D()

    
    #define vectors
    vprimary_histsbbb = []
    vprimary_histsbbb_rebinned = [] #bbb = bin by bin
    vbackg_histsbbb = []
    vbackg_histsbbb_rebinned = []
    vscalefactors = []
    Enlowbin = []
    Enhighbin = []

    c10000 = TCanvas() #for changing canvas paths
    # need to edit this
    with open(f"yieldsubtract_output_{primaryelement}{primaryisotope}_{yearofdata}.txt", "a") as f:

        ba_low = info[f'year{yearofdata}']['ba_low']
        ba_high = info[f'year{yearofdata}']['ba_high']

        vmultlow = info[f'year{yearofdata}']['vmultlow']
        vmulthigh = info[f'year{yearofdata}']['vmulthigh']
        yieldqval = info[f'year{yearofdata}']['yieldqval']
        yieldbarange = info[f'year{yearofdata}']['yieldbarange']
        yieldmult = info[f'year{yearofdata}']['yieldmult']
        checkbins = info[f'year{yearofdata}']['checkbins']
        vEnlow = info[f'year{yearofdata}']['vEnlow']
        vEnhigh = info[f'year{yearofdata}']['vEnhigh']
        


        lowenfactor = 1
        hbackg3D_orig = hist3D_backg.Clone("hbackg3D_orig")
        EnAxis = hprimaryn.GetXaxis()

        for Engate in range(len(vEnlow)):
            Enlowbin.append(EnAxis.FindBin(vEnlow[Engate]))
            Enhighbin.append(EnAxis.FindBin(vEnhigh[Engate]))


        vgraph = [[TGraph() for _ in range(len(checkbins))] for _ in range(len(ba_low))]
        vscalefactorsgraphs = [[TCanvas() for _ in range(len(checkbins))] for _ in range(len(ba_low))]
        

        for barange in range(len(ba_low)):
            for binnum in range(len(checkbins)):
                vgraph[barange][binnum] = TGraph()
                vgraph[barange][binnum].SetNameTitle(f"tgraph_{ba_low[barange]}_{ba_high[barange]}_MeV_{checkbins[binnum]}_bin", f"Esum_{ba_low[barange]}_{ba_high[barange]}_MeV_{checkbins[binnum]}")
                vgraph[barange][binnum].GetXaxis().SetTitle("Multiplicity")
                vgraph[barange][binnum].GetYaxis().SetTitle("Scale Factor")
                vgraph[barange][binnum].GetXaxis().CenterTitle(True)
                vgraph[barange][binnum].GetYaxis().CenterTitle(True)

                vscalefactorsgraphs[barange][binnum] = TCanvas(f"ctgraph_{ba_low[barange]}_{ba_high[barange]}_MeV_{checkbins[binnum]}", f"Esum_{ba_low[barange]}_{ba_high[barange]}_MeV_{checkbins[binnum]}_bin")
        
    #3d vector of 1d hists and canvas for checking subtraction check
    # Initialize dimensions
        n_bins_z = hprimaryn.GetNbinsZ()
        n_low = len(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_low'])
        n_high = len(info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_high'])
        n_enlow = len(vEnlow)
        n_ba_low = len(ba_low)

        # Create the nested lists with the correct dimensions
        vprimbf = [[[None for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]
        vprimaf = [[[None for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]
        vpbscaled = [[[None for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]

        # Initialize subdiagnostics and yielddiagnostics canvases
        subdiagnostics = [[[None for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]
        yielddiagnostics = [[[None for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]

        # Assign TH1D objects and TCanvas objects
        for barange in range(len(ba_low)):
            for mult in range(hprimaryn.GetNbinsZ()):
                for Engate in range(len(vEnlow)):
                    # Initialize TH1D histograms
                    vprimbf[barange][mult][Engate] = TH1D()
                    vprimaf[barange][mult][Engate] = TH1D()
                    vpbscaled[barange][mult][Engate] = TH1D()

                    # Initialize subdiagnostics canvases
                    subdiagnostics[barange][mult][Engate] = TCanvas(
                        f"subdiag_{ba_low[barange]:.1f}_{ba_high[barange]:.1f}_MeV_{mult}_{mult + 1}_mult_{vEnlow[Engate]:.3f}_{vEnhigh[Engate]:.3f}_eV",
                        f"subdiag_{ba_low[barange]:.1f}_{ba_high[barange]:.1f}_MeV_{mult}_{mult + 1}_mult_{vEnlow[Engate]:.3f}_{vEnhigh[Engate]:.3f}_eV"
                    )

                    # Initialize yielddiagnostics canvases
                    yielddiagnostics[barange][mult][Engate] = TCanvas(
                        f"yield_{ba_low[barange]:.1f}_{ba_high[barange]:.1f}_MeV_{mult}_{mult + 1}_mult_{vEnlow[Engate]:.3f}_{vEnhigh[Engate]:.3f}_eV",
                        f"yield_{ba_low[barange]:.1f}_{ba_high[barange]:.1f}_MeV_{mult}_{mult + 1}_mult_{vEnlow[Engate]:.3f}_{vEnhigh[Engate]:.3f}_eV"
                    )
        # Vector for slideshow (vprimaf_slides)
        vprimaf_slides = [[] for _ in range(len(ba_low))]  # initialize as an empty list for each barange

        for barange in range(len(ba_low)):
            vprimaf_slides[barange] = [[] for _ in range(hprimaryn.GetNbinsZ())]  # create an empty list for each mult
            for mult in range(hprimaryn.GetNbinsZ()):
                vprimaf_slides[barange][mult] = [[] for _ in range(hprimaryn.GetNbinsX())]  # create empty list for each x bin
            
        print("\n", file=f)

        print("****Starting Background Subtraction****", file=f)   
        
        for barange in range(len(ba_low)):
            lowf = int(ba_low[barange])
            lowdiff = ba_low[barange] - lowf
            lows = 10 * lowdiff
            highf = int(ba_high[barange])
            highdiff = ba_high[barange] - highf
            highs = 10 * highdiff
            if hprimary_subtract.GetN() > 0:
                print(f"hprimary_subtract has {hprimary_subtract.GetN()} data points")
            else:    
                print(Fore.RED + "ERROR: hprimary_subtract has no data.")
                break
            # print("***Ba low first =", lowf, ", Ba low backgond =", lows, ", Ba high first =", highf, ", Ba high backgond =", highs)
            vprimary_histsbbb.append(hprimary_subtract.Clone(f"hprimary_subtr_bbb_{lowf}pt{lows}_{highf}pt{highs}"))
            vbackg_histsbbb.append(hbackg3D_orig.Clone(f"hbackg_{backg_sample}_subtr_bbb_{lowf}pt{lows}_{highf}pt{highs}"))
            # scalefactor 3d
            hscalefactors = hbackg3D_orig.Clone("hscalefactors_bbb_{}pt{}_{}pt{}".format(lowf, lows, highf, highs))
            hscalefactors.Reset()
            vscalefactors.append(hscalefactors)

            for mult in range(hprimary_subtract.GetNbinsZ()):
                scaling_array = []
                scaling_arrayE = []

                #**** SUBTRACTPB STARTS HERE subtractpb(vprimary_histsbbb_rebinned[barange], vbackg_histsbbb_rebinned[barange], mult, mult+1, ba_low[barange], ba_high[barange], scaling_array, scaling_arrayE)
                
                hprimary_subtract_backg = vprimary_histsbbb[barange]
                hbackg_subtract_backg = vbackg_histsbbb[barange]

                #subtract pb
                lower_bound = info[f'year{yearofdata}']['backg_subtraction']['lower_bound']
                upper_bound = info[f'year{yearofdata}']['backg_subtraction']['upper_bound']

                # Q-value windows
                primary_low = info[f'year{yearofdata}']['backg_subtraction'][f'{primaryelement}{primaryisotope}_low']
                primary_high = info[f'year{yearofdata}']['backg_subtraction'][f'{primaryelement}{primaryisotope}_high']

                # Write Pb scaling array to file
                scale_outfile = info[f'year{yearofdata}']['backg_subtraction']['scaling_outfile']
                with open(scale_outfile, "w") as output_file:
                    mult_lower = mult
                    mult_upper = mult + 1
                    #print(f"multiplicity range = {mult_lower-1} {mult_upper-1}, Ba peak integration range = {ba_low[barange]} MeV to {ba_high[barange]} MeV")

                    # Primary histogram projection and processing
                    hprimary_subtract_backg.GetZaxis().SetRangeUser(mult_lower, mult_upper)
                    hprimary_subtract_backg_yx = hprimary_subtract_backg.Project3D("yx")

                    # Q-value window
                    EsumAxis = hprimary_subtract_backg_yx.GetYaxis()
                    qvaluelow = EsumAxis.FindBin(primary_low)
                    qvaluehigh = EsumAxis.FindBin(primary_high)

                    # 1D projection to get the integration range
                    xaxis = hprimary_subtract_backg_yx.GetXaxis()
                    binx1 = xaxis.FindBin(lower_bound)
                    binx2 = xaxis.FindBin(upper_bound)
                    hprimary_subtract_backg_yx_projy = hprimary_subtract_backg_yx.ProjectionY("hprimary_subtract_backg_yx_projy", binx1, binx2)

                    xaxis1 = hprimary_subtract_backg_yx_projy.GetXaxis()
                    binx3 = xaxis1.FindBin(ba_low[barange])
                    binx4 = xaxis1.FindBin(ba_high[barange])
                    # ProjectionY of primary histogram bin by bin and integrate
                    primary_hist = []
                    primary_array = []
                    primary_error_array = []
                    primary_integral = 0.0
                    primary_error = ctypes.c_double(0)
                            
                    for i in range(hprimary_subtract_backg_yx.GetXaxis().GetNbins()):
                        proj = hprimary_subtract_backg_yx.ProjectionY(f"primary_{i}", i, i+1)
                        primary_integral = proj.IntegralAndError(binx3, binx4, primary_error)
                        primary_array.append(primary_integral)
                        primary_error_array.append(primary_error)
                        primary_hist.append(proj)
                        proj.Delete()  # Deleting temporary histogram

                    # backg_sample histogram projection and processing
                    hbackg_subtract_backg.GetZaxis().SetRangeUser(mult_lower, mult_upper)
                    hbackg_subtract_backg_yx = hbackg_subtract_backg.Project3D("yx")

                    backg_sample_hist = []
                    backg_sample_array = []
                    backg_sample_error_array = []
                    backg_sample_integral = 0
                    backg_sample_error = ctypes.c_double(0)

                    for i in range(hbackg_subtract_backg_yx.GetXaxis().GetNbins()):
                        proj = hbackg_subtract_backg_yx.ProjectionY(f"Pb_{i}", i, i+1)
                        Pb_integral = proj.IntegralAndError(binx3, binx4, backg_sample_error)
                        backg_sample_array.append(Pb_integral)
                        backg_sample_error_array.append(backg_sample_error)
                        backg_sample_hist.append(proj)
                        proj.Delete() 

                    # Calculate scaling factors
                    for i in range(len(primary_array)):
                        if float(backg_sample_array[i]) != 0:
                            scaling_factor = primary_array[i] / backg_sample_array[i]
                        else:
                            scaling_factor = 0
                        scaling_array.append(scaling_factor)
                        if float(primary_array[i]) != 0 and float(backg_sample_array[i]) !=0:
                            error = sqrt(pow(primary_error_array[i].value / primary_array[i], 2) +
                                    pow(backg_sample_error_array[i].value / backg_sample_array[i], 2))
                        else:
                            error = 0
                        scaling_arrayE.append(error)

                for k in range(len(scaling_array)):
                    if -10000000 < scaling_array[k] < 10000000: #why?
                        for j in range(hbackg_subtract_backg.GetNbinsY()):
                            binconttemp = hbackg_subtract_backg.GetBinContent(k, j, mult+1)
                            binconttemp *= scaling_array[k]
                            binconttempError = hbackg_subtract_backg.GetBinError(k, j, mult+1)
                            binconttempError *= scaling_array[k]
                            if binconttemp != 0:
                                error_scaling_backg = binconttemp * sqrt(pow((binconttempError/binconttemp), 2) + pow(scaling_arrayE[k], 2))
                            else:
                                error_scaling_backg = 0

                            if binconttemp > 0:
                                hbackg_subtract_backg.SetBinContent(k, j, mult+1, binconttemp)
                                hbackg_subtract_backg.SetBinError(k, j, mult+1, error_scaling_backg)
                                # set scale factors
                                vscalefactors[barange].SetBinContent(k, j, mult+1, scaling_array[k])

                            if barange == 0 and (mult+1) == 2 and k == 0 and j == 2:
                                bincontprim = hprimary_subtract_backg.GetBinContent(k, j, mult+1)
                                binconcheck = hbackg3D_orig.GetBinContent(k, j, mult+1)
                                binconcheckscaled = hbackg_subtract_backg.GetBinContent(k, j, mult+1)
                                print("******bin x,y,z = " + str(k) + "," + str(j) + "," + str(mult+1) + ", prim bincon = " + str(bincontprim) + ", error = " + str(vprimary_histsbbb[barange].GetBinError(k, j, mult+1)) + ", unscaled backg bincon = " + str(binconcheck) + ", error = " 
                                    + str(hbackg3D_orig.GetBinError(k, j, mult+1)) +  ", scaled backg bincon = " + str(binconcheckscaled) + ", error = " + str(scaling_array[k]*hbackg3D_orig.GetBinError(k, j, mult+1)) + ", scaling error = " + str(error_scaling_backg) 
                                    + ", scale factor = " + str(scaling_array[k]) + ", scale factor error = " + str(scaling_arrayE[k]), file=f)
                
                for binnum in range(len(checkbins)):
                    for k in range(len(scaling_array)):
                        if -10000000 < scaling_array[k] and scaling_array[k] < 10000000:
                            if k == checkbins[binnum]:
                                vscalefactorsgraphs[barange][binnum].cd()
                                bincnterrj = hprimary_subtract.GetXaxis().GetBinCenter(checkbins[binnum])
                                vgraph[barange][binnum].SetPoint(mult-1, mult, scaling_array[k])
                                vgraph[barange][binnum].Draw("AP*")

            vprimary_histsbbb[barange].GetXaxis().SetRangeUser(0.005, 5e6)
            vprimary_histsbbb[barange].GetYaxis().SetRangeUser(0., 20.)
            vprimary_histsbbb[barange].GetZaxis().SetRangeUser(0., 20.)
            vbackg_histsbbb[barange].GetXaxis().SetRangeUser(0.005, 5e6)
            vbackg_histsbbb[barange].GetYaxis().SetRangeUser(0., 20.)
            vbackg_histsbbb[barange].GetZaxis().SetRangeUser(0., 20.)


            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        # total error = sqrt((del 114Cd)^2 + (Pb208_scaling_error)^2)
                        primbincont = vprimary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterr = vprimary_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        backgbincont = vbackg_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        backgbinconterr = vbackg_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        prim_minus_backg = primbincont - backgbincont
                        prop_uncert_total = math.sqrt(primbinconterr**2 + backgbinconterr**2)

                        #if math.isnan(prim_minus_backg):
                            #prim_minus_backg = 0
                        #if math.isnan(prop_uncert_total):
                            #prop_uncert_total = 0

                        vprimary_histsbbb[barange].SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_backg)
                        vprimary_histsbbb[barange].SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                                
                        if primbincont > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            # if math.isnan(prop_uncert_total):
                            # if math.isnan(prim_minus_backg) or math.isnan(prop_uncert_total):
                            print("%%%%******bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf sub =", primbincont, ", error =", primbinconterr, ", scaled", "Pb bincont =", backgbincont, ", error =", backgbinconterr, ", af sub, prim bincont =", prim_minus_backg, ", error =", prop_uncert_total, file=f)
                        
            print()

            for numofbinsx in range(vprimary_histsbbb[barange].GetNbinsX()):
                for numofbinsy in range(vprimary_histsbbb[barange].GetNbinsY()):
                    for numofbinsz in range(vprimary_histsbbb[barange].GetNbinsZ()):

                        bincontentt = vprimary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        bincontenterr = vprimary_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        # vprimerrors_bf_contamsubtr[i][numofbins] = bincontenterr
                        if bincontentt >= 0:
                            bincontenterr_cal = sqrt(bincontentt)
                        else:
                            bincontenterr_cal = 0
                        # vprimerrors_bf_contamsubtr_cal[i][numofbins] = bincontenterr_cal

                        bincontentt_backg = vbackg_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        bincontenterr_backg = vbackg_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        # vbackgerrors[i][numofbins] = bincontent_backg
                        bincontenterr_backg_cal = sqrt(vbackg_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz))
                        # vbackgerrors_cal[i][numofbins] = bincontent_backg_cal


    #*********************************REBINNED SUBTRACTION******************************
        if info['do_rebinned_subtraction'] == True:
            hprimary_rebinned = hprimary.Clone("hprimary_rebinned")
            hprimary_rebinned.RebinX(20)
            hprimary_subtract_rebinned = hprimary_subtract.Clone("hprimary_subtract_rebinned")
            hprimary_subtract_rebinned.RebinX(20)
            hbackg3D_orig_rebinned = hist3D_backg.Clone("hbackg3D_orig_rebinned")
            hbackg3D_orig_rebinned.RebinX(lowenfactor)
            
            for barange in range(len(ba_low)):
                lowf = int(ba_low[barange])
                lowdiff = ba_low[barange] - lowf
                lows = 10 * lowdiff
                highf = int(ba_high[barange])
                highdiff = ba_high[barange] - highf
                highs = 10 * highdiff
                # print("***Ba low first =", lowf, ", Ba low backgond =", lows, ", Ba high first =", highf, ", Ba high backgond =", highs)
                vprimary_histsbbb_rebinned.append(hprimary_subtract_rebinned.Clone("hprimary_subtr_bbb_{}pt{}_{}pt{}".format(lowf, lows, highf, highs)))
                vbackg_histsbbb_rebinned.append(hbackg3D_orig_rebinned.Clone("hbackg_{}_subtr_bbb_{}pt{}_{}pt{}".format(backg_sample, lowf, lows, highf, highs)))
                # scalefactor 3d
                hscalefactors = hbackg3D_orig.Clone("hscalefactors_bbb_{}pt{}_{}pt{}".format(lowf, lows, highf, highs))
                hscalefactors.Reset()
                vscalefactors.append(hscalefactors)

                for mult in range(hprimary_subtract.GetNbinsZ()):
                    scaling_array = []
                    scaling_arrayE = []

                    #**** SUBTRACTPB STARTS HERE subtractpb(vprimary_histsbbb_rebinned[barange], vbackg_histsbbb_rebinned[barange], mult, mult+1, ba_low[barange], ba_high[barange], scaling_array, scaling_arrayE)
                    
                    hprimary_subtract_backg = vprimary_histsbbb_rebinned[barange]
                    hbackg_subtract_backg = vbackg_histsbbb_rebinned[barange]

                    #subtract pb
                    lower_bound = info[f'year{yearofdata}']['backg_subtraction']['lower_bound']
                    upper_bound = info[f'year{yearofdata}']['backg_subtraction']['upper_bound']

                    # Q-value windows
                    primary_low = info[f'year{yearofdata}']['backg_subtraction'][f'{primaryelement}{primaryisotope}_low']
                    primary_high = info[f'year{yearofdata}']['backg_subtraction'][f'{primaryelement}{primaryisotope}_high']

                    # Write Pb scaling array to file
                    scale_outfile = info[f'year{yearofdata}']['backg_subtraction']['scaling_outfile']
                    with open(scale_outfile, "w") as output_file:
                        mult_lower = mult
                        mult_upper = mult + 1
                        #print(f"multiplicity range = {mult_lower-1} {mult_upper-1}, Ba peak integration range = {ba_low[barange]} MeV to {ba_high[barange]} MeV")

                        # Primary histogram projection and processing
                        hprimary_subtract_backg.GetZaxis().SetRangeUser(mult_lower, mult_upper)
                        hprimary_subtract_backg_yx = hprimary_subtract_backg.Project3D("yx")

                        # Q-value window
                        EsumAxis = hprimary_subtract_backg_yx.GetYaxis()
                        qvaluelow = EsumAxis.FindBin(primary_low)
                        qvaluehigh = EsumAxis.FindBin(primary_high)

                        # 1D projection to get the integration range
                        xaxis = hprimary_subtract_backg_yx.GetXaxis()
                        binx1 = xaxis.FindBin(lower_bound)
                        binx2 = xaxis.FindBin(upper_bound)
                        hprimary_subtract_backg_yx_projy = hprimary_subtract_backg_yx.ProjectionY("hprimary_subtract_backg_yx_projy", binx1, binx2)

                        xaxis1 = hprimary_subtract_backg_yx_projy.GetXaxis()
                        binx3 = xaxis1.FindBin(ba_low[barange])
                        binx4 = xaxis1.FindBin(ba_high[barange])
                        # ProjectionY of primary histogram bin by bin and integrate
                        primary_hist = []
                        primary_array = []
                        primary_error_array = []
                        primary_integral = 0.0
                        primary_error = ctypes.c_double(0)
                                
                        for i in range(hprimary_subtract_backg_yx.GetXaxis().GetNbins()):
                            proj = hprimary_subtract_backg_yx.ProjectionY(f"primary_{i}", i, i+1)
                            primary_integral = proj.IntegralAndError(binx3, binx4, primary_error)
                            primary_array.append(primary_integral)
                            primary_error_array.append(primary_error)
                            primary_hist.append(proj)
                            proj.Delete()  # Deleting temporary histogram

                        # backg_sample histogram projection and processing
                        hbackg_subtract_backg.GetZaxis().SetRangeUser(mult_lower, mult_upper)
                        hbackg_subtract_backg_yx = hbackg_subtract_backg.Project3D("yx")

                        backg_sample_hist = []
                        backg_sample_array = []
                        backg_sample_error_array = []
                        backg_sample_integral = 0
                        backg_sample_error = ctypes.c_double(0)

                        for i in range(hbackg_subtract_backg_yx.GetXaxis().GetNbins()):
                            proj = hbackg_subtract_backg_yx.ProjectionY(f"Pb_{i}", i, i+1)
                            Pb_integral = proj.IntegralAndError(binx3, binx4, backg_sample_error)
                            backg_sample_array.append(Pb_integral)
                            backg_sample_error_array.append(backg_sample_error)
                            backg_sample_hist.append(proj)
                            proj.Delete() 

                        # Calculate scaling factors
                        for i in range(len(primary_array)):
                            if float(backg_sample_array[i]) != 0:
                                scaling_factor = primary_array[i] / backg_sample_array[i]
                            else:
                                scaling_factor = 0
                            scaling_array.append(scaling_factor)
                            if float(primary_array[i]) != 0 and float(backg_sample_array[i]) !=0:
                                error = sqrt(pow(primary_error_array[i].value / primary_array[i], 2) +
                                        pow(backg_sample_error_array[i].value / backg_sample_array[i], 2))
                            else:
                                error = 0
                            scaling_arrayE.append(error)

                    for k in range(len(scaling_array)):
                        if -10000000 < scaling_array[k] < 10000000:
                            for j in range(hbackg_subtract_backg.GetNbinsY()):
                                binconttemp = hbackg_subtract_backg.GetBinContent(k, j, mult+1)
                                binconttemp *= scaling_array[k]
                                binconttempError = hbackg_subtract_backg.GetBinError(k, j, mult+1)
                                binconttempError *= scaling_array[k]
                                if binconttemp != 0:
                                    error_scaling_backg = binconttemp * sqrt(pow((binconttempError/binconttemp), 2) + pow(scaling_arrayE[k], 2))
                                else:
                                    error_scaling_backg = 0
                                if binconttemp > 0:
                                    hbackg_subtract_backg.SetBinContent(k, j, mult+1, binconttemp)
                                    hbackg_subtract_backg.SetBinError(k, j, mult+1, error_scaling_backg)
                                    # set scale factors
                                    vscalefactors[barange].SetBinContent(k, j, mult+1, scaling_array[k])

                                if barange == 0 and (mult+1) == 2 and k == 0 and j == 2:
                                    bincontprim = hprimary_subtract_backg.GetBinContent(k, j, mult+1)
                                    binconcheck = hbackg3D_orig.GetBinContent(k, j, mult+1)
                                    binconcheckscaled = hbackg_subtract_backg.GetBinContent(k, j, mult+1)
                                    print("******bin x,y,z = " + str(k) + "," + str(j) + "," + str(mult+1) + ", prim bincon = " + str(bincontprim) + ", error = " + str(vprimary_histsbbb_rebinned[barange].GetBinError(k, j, mult+1)) + ", unscaled backg bincon = " + str(binconcheck) + ", error = " 
                                        + str(hbackg3D_orig_rebinned.GetBinError(k, j, mult+1)) +  ", scaled backg bincon = " + str(binconcheckscaled) + ", error = " + str(scaling_array[k]*hbackg3D_orig_rebinned.GetBinError(k, j, mult+1)) + ", scaling error = " + str(error_scaling_backg) 
                                        + ", scale factor = " + str(scaling_array[k]) + ", scale factor error = " + str(scaling_arrayE[k]), file=f)
                    
                    for binnum in range(len(checkbins)):
                        for k in range(len(scaling_array)):
                            if -10000000 < scaling_array[k] and scaling_array[k] < 10000000:
                                if k == checkbins[binnum]:
                                    vscalefactorsgraphs[barange][binnum].cd()
                                    bincnterrj = hprimary_subtract.GetXaxis().GetBinCenter(checkbins[binnum])
                                    vgraph[barange][binnum].SetPoint(mult-1, mult, scaling_array[k])
                                    vgraph[barange][binnum].Draw("AP*")

                hprimary_subtract_backg.GetXaxis().SetRangeUser(0.005, 5e6)
                hprimary_subtract_backg.GetYaxis().SetRangeUser(0., 20.)
                hprimary_subtract_backg.GetZaxis().SetRangeUser(0., 20.)
                vbackg_histsbbb_rebinned[barange].GetXaxis().SetRangeUser(0.005, 5e6)
                vbackg_histsbbb_rebinned[barange].GetYaxis().SetRangeUser(0., 20.)
                vbackg_histsbbb_rebinned[barange].GetZaxis().SetRangeUser(0., 20.)


                for numofbinsx in range(hprimary_subtract_rebinned.GetNbinsX()):
                    for numofbinsy in range(hprimary_subtract_rebinned.GetNbinsY()):
                        for numofbinsz in range(hprimary_subtract_rebinned.GetNbinsZ()):
                            # total error = sqrt((del 114Cd)^2 + (Pb208_scaling_error)^2)
                            primbincont = vprimary_histsbbb_rebinned[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            primbinconterr = vprimary_histsbbb_rebinned[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            backgbincont = vbackg_histsbbb_rebinned[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            backgbinconterr = vbackg_histsbbb_rebinned[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            prim_minus_backg = primbincont - backgbincont
                            prop_uncert_total = math.sqrt(primbinconterr**2 + backgbinconterr**2)

                            #if math.isnan(prim_minus_backg):
                                #prim_minus_backg = 0
                            #if math.isnan(prop_uncert_total):
                                #prop_uncert_total = 0

                            vprimary_histsbbb_rebinned[barange].SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_backg)
                            vprimary_histsbbb_rebinned[barange].SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                                    
                            if primbincont > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                                # if math.isnan(prop_uncert_total):
                                # if math.isnan(prim_minus_backg) or math.isnan(prop_uncert_total):
                                print("%%%%******bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf sub =", primbincont, ", error =", primbinconterr, ", scaled", "Pb bincont =", backgbincont, ", error =", backgbinconterr, ", af sub, prim bincont =", prim_minus_backg, ", error =", prop_uncert_total, file=f)
                            
                print()    
        

    #now do diagnostics (line 902) and figure out how to make histograms
        if info['subtraction_settings']['do_diagnostics'] == True:   
            hprimary_before_contamsubtr = ROOT.TH3D()
            hprimary_after_contamsubtr = ROOT.TH3D()
            vhprim_allsubtracted = []
            vhbackg_scaled = []
            hprimary_before_contamsubtr2D = ROOT.TH2D()
            hprimary_after_contamsubtr2D = ROOT.TH2D()
            hprimary2D_allsubtracted = ROOT.TH2D()
            hbackg2D_scaled = ROOT.TH2D()
            multprojlow = info[f'year{yearofdata}']['backg_subtraction']['multprojlow']
            multprojhigh = info[f'year{yearofdata}']['backg_subtraction']['multprojhigh']

            hprimary_before_contamsubtr = ROOT.TH3D(hprimary.GetName() + "_before_contamsubtr", hprimary.GetTitle() + "_before_contamsubtr", hprimary.GetNbinsX(), hprimary.GetXaxis().GetXmin(), hprimary.GetXaxis().GetXmax(), hprimary.GetNbinsY(), hprimary.GetYaxis().GetXmin(), hprimary.GetYaxis().GetXmax(), hprimary.GetNbinsZ(), hprimary.GetZaxis().GetXmin(), hprimary.GetZaxis().GetXmax())
            hprimary_before_contamsubtr.SetXTitle(hprimary.GetXaxis().GetTitle())
            hprimary_before_contamsubtr.SetYTitle(hprimary.GetYaxis().GetTitle())
            hprimary_before_contamsubtr.SetZTitle(hprimary.GetZaxis().GetTitle())
            hprimary_before_contamsubtr.GetXaxis().SetRangeUser(0.005, 5e6)
            hprimary_before_contamsubtr.GetYaxis().SetRangeUser(0., 20.)
            hprimary_before_contamsubtr.GetZaxis().SetRangeUser(0., 20.)
            hprimary_before_contamsubtr.GetZaxis().SetRangeUser(multprojlow, multprojlow)
            hprimary_before_contamsubtr2D = hprimary_before_contamsubtr.Project3D("yx_prim_unsubtracted")
            hprimary_before_contamsubtr2D.SetNameTitle("hprimary_unsubtracted", "hprimary_unsubtracted")

            hprimary_after_contamsubtr = TH3D(hprimary_subtract.GetName() + "_after_contamsubtr", hprimary_subtract.GetTitle() + "_aftercontamsubtr", hprimary_subtract.GetNbinsX(), hprimary_subtract.GetXaxis().GetXmin(), hprimary_subtract.GetXaxis().GetXmax(), hprimary_subtract.GetNbinsY(), hprimary_subtract.GetYaxis().GetXmin(), hprimary_subtract.GetYaxis().GetXmax(), hprimary_subtract.GetNbinsZ(), hprimary_subtract.GetZaxis().GetXmin(), hprimary_subtract.GetZaxis().GetXmax())
            hprimary_after_contamsubtr.SetXTitle(hprimary_subtract.GetXaxis().GetTitle())
            hprimary_after_contamsubtr.SetYTitle(hprimary_subtract.GetYaxis().GetTitle())
            hprimary_after_contamsubtr.SetZTitle(hprimary_subtract.GetZaxis().GetTitle())
            hprimary_after_contamsubtr.GetXaxis().SetRangeUser(0.005, 5e6)
            hprimary_after_contamsubtr.GetYaxis().SetRangeUser(0., 20.)
            hprimary_after_contamsubtr.GetZaxis().SetRangeUser(0., 20.)
            hprimary_after_contamsubtr.GetZaxis().SetRangeUser(multprojlow, multprojlow)
            hprimary_after_contamsubtr2D = hprimary_after_contamsubtr.Project3D("yx_prim_contamsubtr")
            hprimary_after_contamsubtr2D.SetNameTitle("hprimary_allcontamsub", "hprimary_allcontamsubtr")

            c10000 = TCanvas("c10000", "Diagnostics", 800, 600)
            c10000.cd()

            hprim3D_unclean = TH3D()
            hprim3D_contamsubtr = TH3D()
            hprim3D_clean = TH3D()
            hprim2D_unclean = TH2D()
            hprim2D_contamsubtr = TH2D()
            hprim2D_clean = TH2D()
            hprim1D_unclean = TH1D()
            hprim1D_contamsubtr = TH1D()
            hprim1D_clean = TH1D()
            hprim1D_uncleanclone = TH1D()
            hprim1D_contamsubtrclone = TH1D()
            hprim1D_cleanclone = TH1D()
            hsubisotope3D = TH3D()
            hsubisotope2D = TH2D()
            hsubisotope1D = TH1D()

            vsubisotopehists = []
            vhprim_unclean = []
            vhprim_uncleanclone = []
            vhprim_contamsubtr = []
            vhprim_contamsubtrclone = []
            vhprim_clean = []
            vhprim_cleanclone = []
            vhprim_unclean_rebinned = []
            vhprim_unclean_rebinnedclone = []
            vhprim_contamsubtr_rebinned = []
            vhprim_contamsubtr_rebinnedclone = []
            vhprim_clean_rebinned = []
            vhprim_clean_rebinnedclone = []
            
            primary_low = info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_low']
            primary_high = info[f'year{yearofdata}']['qvalue_windows'][f'{primaryelement}{primaryisotope}_high']
            canvas = TCanvas("subtraction_checks", "Subtraction Checks", 800, 600)
            #canvas.Divide(2, 2) #adjust according to what I need

            vhprim_unclean = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_contamsubtr = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_clean = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_uncleanclone = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_contamsubtrclone = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_cleanclone = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_yield = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]

            
            vhprim_unclean_rebinned = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_contamsubtr_rebinned = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_clean_rebinned = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_unclean_rebinnedclone = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_contamsubtr_rebinnedclone = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_clean_rebinnedclone = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]
            vhprim_yield_rebinned = [[[None for _ in range(len(vmultlow))] for _ in range(len(ba_low))] for _ in range(len(primary_low))]

            for qvwin in range(len(primary_low)):
                for barange in range(len(ba_low)):
                    for vmult in range(len(vmultlow)):
                        vhprim_unclean[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_contamsubtr[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_clean[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_uncleanclone[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_contamsubtrclone[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_cleanclone[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_yield[qvwin][barange][vmult] = ROOT.TH1D()

                        vhprim_unclean_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_contamsubtr_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_clean_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_unclean_rebinnedclone[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_contamsubtr_rebinnedclone[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_clean_rebinnedclone[qvwin][barange][vmult] = ROOT.TH1D()
                        vhprim_yield_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
            c10000.cd()
            c10000.cd()                    

            vecprim_comp = []
            vecprim_comp = [[None] * len(ba_low) for _ in range(len(primary_low))]
                        
            for qvwin in range(len(primary_low)):
                for barange in range(len(ba_low)):
                    vecprim_comp[qvwin][barange] = ROOT.TCanvas(
                        "cprim_comp_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV".format(
                            primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange]
                        ),
                        "cprim_comp_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV".format(
                            primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange]
                        )
                    )

            c10000.cd()
            c10000.cd()

            hcprim_raw = TCanvas("hcprim_raw", "Campare_raw_spectra_for_diff_qvalue_win_Ba_range_Mult_range")
            hcprim_contamsubtr = TCanvas("hcprim_contamsubtr", "Campare_contamsubtr_spectra_for_diff_qvalue_win_Ba_range_Mult_range")
            hcprim_clean = TCanvas("hcprim_clean", "Campare_clean_spectra_for_diff_qvalue_win_Ba_range_Mult_range")
            htemp_yield = TCanvas("htemp_yield", "htemp_yield")

            hprimraw_sum = hprimary_before_contamsubtr2D.ProjectionX("hprimraw_sum")
            hprimcontamsubtr_sum = hprimary_before_contamsubtr2D.ProjectionX("hprimcontamsubtr_sum")
            hprimclean_bbb = hprimary_before_contamsubtr2D.ProjectionX("hprimclean_bbb")

            for qvwin in range(len(primary_low)):
                for barange in range(len(ba_low)):
                    for vmult in range(len(vmultlow)):
                        # unclean
                        hprim3D_unclean = hprimary.Clone(
                            "hprim_raw_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV_{:d}_{:d}_mult".format(
                                primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange],
                                vmultlow[vmult] - 1, vmulthigh[vmult] - 1
                            )
                        )
                        hprim3D_unclean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                        hprim2D_unclean = hprim3D_unclean.Project3D(
                            "yx_{:d}_{:d}_{:d}_raw".format(qvwin, barange, vmult)
                        )

                        # contamsubtract
                        hprim3D_contamsubtr = hprimary_subtract.Clone(
                            "hprim_contamsubtr_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV_{:d}_{:d}_mult".format(
                                primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange],
                                vmultlow[vmult] - 1, vmulthigh[vmult] - 1
                            )
                        )
                        hprim3D_contamsubtr.GetZaxis().SetRangeUser(0.0, 20.0)
                        hprim3D_contamsubtr.GetXaxis().SetRangeUser(0.005, 5e6)
                        hprim3D_contamsubtr.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                        hprim2D_contamsubtr = hprim3D_contamsubtr.Project3D(
                            "yx_{:d}_{:d}_{:d}_contamsubtr".format(qvwin, barange, vmult)
                        )
            
                        # clean
                        hprim3D_clean = vprimary_histsbbb[barange].Clone(
                            "hprim_clean_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV_{:d}_{:d}_mult".format(
                                primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange],
                                vmultlow[vmult] - 1, vmulthigh[vmult] - 1
                            )
                        )
                        #if secondary.count(208):
                            #hprim3D_clean = vprimary_histsbbb[barange].Clone("hprim_clean_{}_{}_MeV_{}_{}_MeV_{}_{}_mult".format(primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        #else:
                            #hprim3D_clean = hprimary_sub.Clone("hprim_clean_contamsubtr_{}_{}_MeV_{}_{}_MeV_{}_{}_mult".format(primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))

                        hprim3D_clean.GetZaxis().SetRangeUser(0.0, 20.0)
                        hprim3D_clean.GetXaxis().SetRangeUser(0.005, 5e6)
                        hprim3D_clean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                        hprim2D_clean = hprim3D_clean.Project3D(
                            "yx_{:d}_{:d}_{:d}_clean".format(qvwin, barange, vmult)
                        )
                        hprimraw_sum.Reset()
                        hprimcontamsubtr_sum.Reset()
                        hprimclean_bbb.Reset()

                        for i in range(hprimraw_sum.GetNbinsX()):
                            EsumAxisnew = hprim2D_unclean.GetYaxis()
                            EnAxisnew = hprim2D_unclean.GetXaxis()
                            bincentvalraw = hprim2D_unclean.GetXaxis().GetBinCenter(i)
                            bincentvalraw = bincentvalraw / 1e6
                            totalbincontraw = 0.
                            totalbinconterrorraw = 0.
                            totalbincontcontamsubtr = 0.
                            totalbinconterrorcontamsubtr = 0.
                            totalbincontclean = 0.
                            totalbinconterrorclean = 0.
                            esumwinlow = EsumAxisnew.FindBin(primary_low[qvwin] + bincentvalraw)
                            esumwinhigh = EsumAxisnew.FindBin(primary_high[qvwin] + bincentvalraw)

                            #if i % 100 == 0:
                                #print("******bincentvalraw =", i, ",", bincentvalraw * 1e6, ",", bincentvalraw, ", binlowedge =", EnAxisnew.GetBinLowEdge(i), ", binupedge =", EnAxisnew.GetBinUpEdge(i), ", qv low =", EsumAxisnew.FindBin(primary_low[qvwin]), ", qv high =", EsumAxisnew.FindBin(primary_high[qvwin]), ", qv + en low =", esumwinlow, ", qv + en high =", esumwinhigh)


                            for j in range(esumwinlow, esumwinhigh + 1):
                                totalbincontraw += hprim2D_unclean.GetBinContent(i, j)
                                totalbinconterrorraw += hprim2D_unclean.GetBinError(i, j)
                                
                                totalbincontcontamsubtr += hprim2D_contamsubtr.GetBinContent(i, j)
                                totalbinconterrorcontamsubtr += hprim2D_contamsubtr.GetBinError(i, j)

                                totalbincontclean += hprim2D_clean.GetBinContent(i, j)
                                totalbinconterrorclean += hprim2D_clean.GetBinError(i, j)

                            hprimraw_sum.SetBinContent(i, totalbincontraw)
                            hprimraw_sum.SetBinError(i, totalbinconterrorraw)

                            hprimcontamsubtr_sum.SetBinContent(i, totalbincontcontamsubtr)
                            hprimcontamsubtr_sum.SetBinError(i, totalbinconterrorcontamsubtr)

                            hprimclean_bbb.SetBinContent(i, totalbincontclean)
                            hprimclean_bbb.SetBinError(i, totalbinconterrorclean)
                        #unclean
                        hprim1D_unclean = hprimraw_sum.Clone("hprimraww_%d_%d_%d" % (qvwin, barange, vmult))
                        hprim1D_unclean.SetNameTitle("hprim_raw1D_%g_%g_MeV_%g_%g_MeV_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_raw1D_%g_%g_MeV_%g_%g_MeV_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        hprim1D_uncleanclone = hprimraw_sum.Clone("hprimrawwclone_%d_%d_%d" % (qvwin, barange, vmult))
                        hprim1D_uncleanclone.SetNameTitle("hprim_raw1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_raw1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        vhprim_unclean[qvwin][barange][vmult] = hprim1D_unclean
                        vhprim_uncleanclone[qvwin][barange][vmult] = hprim1D_uncleanclone

                        #contamsubtr       
                        hprim1D_contamsubtr = hprimcontamsubtr_sum.Clone("hprimcontamsubtrb_%d_%d_%d" % (qvwin, barange, vmult))
                        hprim1D_contamsubtr.SetNameTitle("hprim_contamsubtr1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_contamsubtr1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        hprim1D_contamsubtrclone = hprimcontamsubtr_sum.Clone("hprimcontamsubtrbclone_%d_%d_%d" % (qvwin, barange, vmult))
                        hprim1D_contamsubtrclone.SetNameTitle("hprim_contamsubtr1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_contamsubtr1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        vhprim_contamsubtr[qvwin][barange][vmult] = hprim1D_contamsubtr
                        vhprim_contamsubtrclone[qvwin][barange][vmult] = hprim1D_contamsubtrclone

                        #clean
                        hprim1D_clean = hprimclean_bbb.Clone("hprim1D_cleann_%d_%d_%d" % (qvwin, barange, vmult))
                        hprim1D_clean.SetNameTitle("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        hprim1D_cleanclone = hprimclean_bbb.Clone("hprim1D_cleannclone_%d_%d_%d" % (qvwin, barange, vmult))
                        hprim1D_cleanclone.SetNameTitle("hprim_clean1Dclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (primary_low[qvwin], primary_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                        vhprim_clean[qvwin][barange][vmult] = hprim1D_clean
                        vhprim_cleanclone[qvwin][barange][vmult] = hprim1D_cleanclone
                        vhprim_yield[qvwin][barange][vmult] = hprim1D_clean



            # Initialize histograms (assuming hprimary_rebinned and other histograms are already defined)
            hprimraw_sum_rebinned = hprimary_rebinned.Project3D("x").Clone("hprimraw_sum_rebinned")
            hprimcontamsubtr_sum_rebinned = hprimary_rebinned.Project3D("x").Clone("hprimcontamsubtr_sum_rebinned")
            hprimclean_bbb_rebinned = hprimary_rebinned.Project3D("x").Clone("hprimclean_bbb_rebinned")

            # Loop over windows
            for qvwin in range(len(primary_low)):
                for barange in range(len(ba_low)):
                    for vmult in range(len(vmultlow)):
                        # Create clones and project histograms for each combination of parameters
                        hprim3D_unclean = hprimary_rebinned.Clone(f"hprim_raw_rebinned_{primary_low[qvwin]}_{primary_high[qvwin]}_MeV_{ba_low[barange]}_{ba_high[barange]}_MeV_{vmultlow[vmult]-1}_{vmulthigh[vmult]-1}")
                        hprim3D_unclean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                        hprim2D_unclean = hprim3D_unclean.Project3D(f"yx_{qvwin}_{barange}_{vmult}_raw_rebinned")
                        
                        hprim3D_contamsubtr = hprimary_subtract_rebinned.Clone(f"hprim_contamsubtr_rebinned_{primary_low[qvwin]}_{primary_high[qvwin]}_MeV_{ba_low[barange]}_{ba_high[barange]}_MeV_{vmultlow[vmult]-1}_{vmulthigh[vmult]-1}")
                        hprim3D_contamsubtr.GetZaxis().SetRangeUser(0.0, 20.0)
                        hprim3D_contamsubtr.GetXaxis().SetRangeUser(0.005, 5e6)
                        hprim3D_contamsubtr.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                        hprim2D_contamsubtr = hprim3D_contamsubtr.Project3D(f"yx_{qvwin}_{barange}_{vmult}_contamsubtr_rebinned")

                        hprim3D_clean = hprimary_subtract_backg.Clone(f"hprim_clean_rebinned_{primary_low[qvwin]}_{primary_high[qvwin]}_MeV_{ba_low[barange]}_{ba_high[barange]}_MeV_{vmultlow[vmult]-1}_{vmulthigh[vmult]-1}")
                        hprim3D_clean.GetZaxis().SetRangeUser(0.0, 20.0)
                        hprim3D_clean.GetXaxis().SetRangeUser(0.005, 5e6)
                        hprim3D_clean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                        hprim2D_clean = hprim3D_clean.Project3D(f"yx_{qvwin}_{barange}_{vmult}_clean")
                        
                        # Reset histograms
                        hprimraw_sum_rebinned.Reset()
                        hprimcontamsubtr_sum_rebinned.Reset()
                        hprimclean_bbb_rebinned.Reset()

                        for i in range(1, hprimraw_sum_rebinned.GetNbinsX() + 1):
                            EsumAxisnew = hprim2D_unclean.GetYaxis()
                            EnAxisnew = hprim2D_unclean.GetXaxis()
                            bincentvalraw = hprim2D_unclean.GetXaxis().GetBinCenter(i) / 1e6

                            totalbincontraw = 0
                            totalbinconterrorraw = 0
                            totalbincontcontamsubtr = 0
                            totalbinconterrorcontamsubtr = 0
                            totalbincontclean = 0
                            totalbinconterrorclean = 0

                            esumwinlow = EsumAxisnew.FindBin(primary_low[qvwin] + bincentvalraw)
                            esumwinhigh = EsumAxisnew.FindBin(primary_high[qvwin] + bincentvalraw)

                            for j in range(esumwinlow, esumwinhigh + 1):
                                totalbincontraw += hprim2D_unclean.GetBinContent(i, j)
                                totalbinconterrorraw += hprim2D_unclean.GetBinError(i, j)
                                
                                totalbincontcontamsubtr += hprim2D_contamsubtr.GetBinContent(i, j)
                                totalbinconterrorcontamsubtr += hprim2D_contamsubtr.GetBinError(i, j)
                                
                                totalbincontclean += hprim2D_clean.GetBinContent(i, j)
                                totalbinconterrorclean += hprim2D_clean.GetBinError(i, j)

                            # Set bin content and error in the rebinned histograms
                            hprimraw_sum_rebinned.SetBinContent(i, totalbincontraw)
                            hprimraw_sum_rebinned.SetBinError(i, totalbinconterrorraw)

                            hprimcontamsubtr_sum_rebinned.SetBinContent(i, totalbincontcontamsubtr)
                            hprimcontamsubtr_sum_rebinned.SetBinError(i, totalbinconterrorcontamsubtr)

                            hprimclean_bbb_rebinned.SetBinContent(i, totalbincontclean)
                            hprimclean_bbb_rebinned.SetBinError(i, totalbinconterrorclean)

                        # Clone and store histograms for different conditions
                        hprim1D_unclean = hprimraw_sum_rebinned.Clone(f"hprimraww_rebinned_{qvwin}_{barange}_{vmult}")
                        vhprim_unclean_rebinned[qvwin][barange][vmult] = hprim1D_unclean

                        hprim1D_contamsubtr = hprimcontamsubtr_sum_rebinned.Clone(f"hprimcontamsubtrb_rebinned_{qvwin}_{barange}_{vmult}")
                        vhprim_contamsubtr_rebinned[qvwin][barange][vmult] = hprim1D_contamsubtr

                        hprim1D_clean = hprimclean_bbb_rebinned.Clone(f"hprim1D_cleann_rebinned_{qvwin}_{barange}_{vmult}")
                        vhprim_clean_rebinned[qvwin][barange][vmult] = hprim1D_clean
                        vhprim_yield_rebinned[qvwin][barange][vmult] = hprim1D_clean  # to be passed to main for cross-section calculations

            # Yield plot
            print("names of rebinned histograms for identification ...", file=f)
            for qvwin in range(len(primary_low)):
                for barange in range(len(ba_low)):
                    for vmult in range(len(vmultlow)):
                        print(f"{qvwin},{barange},{vmult}, name of prim hist = {vhprim_clean_rebinned[qvwin][barange][vmult].GetName()}", file=f)

            # Plot yield histogram
            yieldhist = vhprim_clean_rebinned[yieldqval][yieldbarange][yieldmult]
            yieldhist.Write()

            print("yield:", yieldqval, "element of qval window vector,", yieldbarange, "element of Ba range vector, and", yieldmult, "element of mult vector", file=f)
        
        yax = hprimary_subtract_backg.GetYaxis()
        xax = hprimary_subtract_backg.GetXaxis()
        primary_highbin = yax.FindBin(6.8)
        primary_lowbin = yax.FindBin(5.4)
        
        hprimary_subtract_backg.Write()
        yax.SetRange(yax.FindBin(0.5), yax.FindBin(12)) 
        xax.SetRange(xax.FindBin(1), xax.FindBin(1000000))
        hprimary_subtract_backg_yx = hprimary_subtract_backg.Project3D("yx")
        hprimary_subtract_backg_yx.Write()
        hprimary_subtract_backg_yx_projx = hprimary_subtract_backg_yx.ProjectionX("hprimary_subtract_backg_yx_projx", primary_lowbin, primary_highbin)
        hprimary_subtract_backg_yx_projx.Write()    
    
    fileout.Write()