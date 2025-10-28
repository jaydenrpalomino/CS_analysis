########################################################
#   norm_Au.py 
#   normalizes the neutron flux at the beam monitors to the flux at 
#   the position of the sample using well-known 197Au(n,g) resonance
#   cross section at  4.89 eV
#   JRP
########################################################


'''
export PATH=$(echo $PATH | tr ':' '\n' | grep -v 'gcc-10.4.0' | paste -sd ':' -)
export LD_LIBRARY_PATH=$(echo $LD_LIBRARY_PATH | tr ':' '\n' | grep -v 'gcc-10.4.0' | paste -sd ':' -)
export LIBRARY_PATH=$(echo $LIBRARY_PATH | tr ':' '\n' | grep -v 'gcc-10.4.0' | paste -sd ':' -)
export CPLUS_INCLUDE_PATH=$(echo $CPLUS_INCLUDE_PATH | tr ':' '\n' | grep -v 'gcc-10.4.0' | paste -sd ':' -)

'''

import ROOT
import math
import numpy as np
import os 
import sys
from array import array
import yaml
from colorama import Fore, Style, init



massOfNeutron = 939.565413e6  # eV/c^2
danceFlightPath = 20.234  # meters
speedOfLight = 2.99792458e8  # m/s

# convert TOF (ns) to En (eV)
def tof2En(tof):
    if tof <= 0:
        print(f"Warning: TOF value is zero or negative ({tof}). Returning 0 for En.")
        return 0
    return (0.5 * massOfNeutron * danceFlightPath**2) / ((tof / 1e9)**2 * speedOfLight**2)

# convert En (eV) to TOF (ns)
def En2tof(En):
    return math.sqrt((0.5 * massOfNeutron * danceFlightPath**2) / (En * speedOfLight**2)) * 1e9


#calculate kappa
def calculate_normalization(yaml_file, scale_factor):

    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    density_Au = info['target_details']['density_Au197']     # g/cm^3
    thickness_Au = info['target_details']['thickness_Au197'] # in cm
    molar_mass_Au = info['molarmass']['Au197'] #g/mol
    avogadro = 6.02214076e23

    N_Au = (density_Au * thickness_Au / molar_mass_Au) * avogadro
    kappa = scale_factor / N_Au

    # Note: It could also be defined as scale_factor = 1 / (kappa * N_Au)
    print(f"Normalization Factor (kappa): {kappa}")
    return kappa


#Custom fit function for ENDF scaling
def endf_scaling(x, par):
    # x[0] is the energy
    energy = x[0]
    bin_idx = experimental_hist.FindBin(energy)
    return par[0] * experimental_hist.GetBinContent(bin_idx)


def fit_endf_to_experimental(endf_graph, hist, fit_min, fit_max):
    global experimental_hist
    experimental_hist = hist  # Used inside endf_scaling

    # Define TF1 from a Python callback
    fit_func = ROOT.TF1("fit_func", endf_scaling, fit_min, fit_max, 1)
    fit_func.SetParameter(0, 0.5)  # Initial scaling guess
    fit_func.SetLineColor(0)
    fit_func.SetLineWidth(0)

    # Fit the ENDF graph using the histogram shape
    endf_graph.Fit("fit_func", "R")
    scale_factor = fit_func.GetParameter(0)
    print(f"Scaling Factor: {scale_factor}")

    # Clone and scale the histogram
    scaled_hist = hist.Clone("scaledHist")
    scaled_hist.Scale(scale_factor)

    # Create canvas and draw results
    canvas = ROOT.TCanvas("FitResult", "Fit Result", 800, 600)
    canvas.Clear()

    scaled_hist.SetMarkerStyle(20)
    scaled_hist.SetMarkerSize(1.0)
    scaled_hist.SetMarkerColor(ROOT.kRed)
    scaled_hist.Draw("P")  # Only points

    endf_graph.SetMarkerSize(4.0)
    endf_graph.SetLineColor(ROOT.kBlack)
    endf_graph.Draw("L SAME")

    canvas.SetLogy()
    canvas.Update()

    calculate_normalization(scale_factor)


# Global rejection flag (when reject == True ⇒  ignores any fit contributions within the peak region)
reject = False

# TOF background fit function
def fit_func_TOF(x, par, backg_1_high, backg_2_low):
    if reject and backg_1_high < x[0] < backg_2_low:
        ROOT.TF1.RejectPoint()
        return 0.0
    return par[0] + par[1] * x[0]

# En background fit function
'''def fit_func_En(x, par):
    if reject and En_backg_1_high < x[0] < En_backg_2_low:
        ROOT.TF1.RejectPoint()
        return 0.0
    return 1.0 / math.sqrt(math.exp(par[0] + par[1] * x[0]))'''

# ***********************************Functions for fitting ENDF to 4.9 eV Au peak*************************************

# These histogram variables must be defined in your script before using the fit functions
'''hAu_yield = None
hAu_fullyield = None
hEn_yield = None
hEn_fullyield = None'''

#bin-by-bin fit function for 'hist'
def make_ftotalbbb(hist):
    def ftotalbbb(x, par,hist):
        xx = x[0]
        bin_idx = hist.GetXaxis().FindBin(xx)
        bin_content = hist.GetBinContent(bin_idx)
        return par[0] * bin_content
    return ftotalbbb

'''# TOF full-projection fit function
def ftotalfull_tof(x, par):
    bin_idx = hAu_fullyield.GetXaxis().FindBin(x[0])
    bin_content = hAu_fullyield.GetBinContent(bin_idx)
    return par[0] * bin_content

# En bin-by-bin fit function
def ftotalbbb_En(x, par):
    bin_idx = hEn_yield.GetXaxis().FindBin(x[0])
    bin_content = hEn_yield.GetBinContent(bin_idx)
    return par[0] * bin_content

# En full-projection fit function
def ftotalfull_En(x, par):
    bin_idx = hEn_fullyield.GetXaxis().FindBin(x[0])
    bin_content = hEn_fullyield.GetBinContent(bin_idx)
    return par[0] * bin_content'''


def norm_Au(yaml_file, Au_sumfile, outfile):
    print("\n\n******************** STARTING AU ANALYSIS *************************\n\n")
    
    #open yaml (yaml_file is variable of this function)
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    
    #year of data being analyzed
    yearofdata = info['yearofdata']
    
    #fileout
    fileout = ROOT.TFile(outfile,"RECREATE")
    
    #Au summed hists file (Au_sumfile is variable of this function)
    Au_sumfile = ROOT.TFile(Au_sumfile, "READ")
    endf_file = info[f'year{yearofdata}']['filepaths']['Au197_ENDF']

    # get 3d hists and make 2d projection
    hAu_En3D = Au_sumfile.Get("En_Etot_Mcl")
    hAu_En_Esum = hAu_En3D.Project3D("yx")
    hAu_TOF3D = Au_sumfile.Get("TOF_Etot_Mcl")
    hAu_TOF_Esum = hAu_TOF3D.Project3D("yx")
    hAu_TOF_Esum.SetTitle("TOF_Etot_Mcl yx projection; Time-of-Flight (ns); Esum (MeV)")
    hAu_TOF_Esum.GetXaxis().CenterTitle(True)
    hAu_TOF_Esum.GetYaxis().CenterTitle(True)

    #axes
    Esum_axis = hAu_En_Esum.GetYaxis()
    En_axis = hAu_En_Esum.GetXaxis()
    tof_axis = hAu_TOF_Esum.GetXaxis()

    #Background region boundaries in TOF (in ns)  
    #1 refers to the lower (left) background region and region 2 refers to the higher (right)  background region
    backg_1_low = info['Au_normalization_settings']['backg_1_low']
    backg_1_high = info['Au_normalization_settings']['backg_1_high']
    backg_2_low = info['Au_normalization_settings']['backg_2_low']
    backg_2_high = info['Au_normalization_settings']['backg_2_high']
    #associated bins
    backg_1_lowbin = tof_axis.FindBin(backg_1_low)
    backg_1_highbin = tof_axis.FindBin(backg_1_high)
    backg_2_lowbin = tof_axis.FindBin(backg_2_low)
    backg_2_highbin = tof_axis.FindBin(backg_2_high)
    
    #Background region boundaries in En (eV)
    En_backg_1_low = tof2En(backg_1_low)
    En_backg_1_high = tof2En(backg_1_high)
    En_backg_2_low = tof2En(backg_2_low)
    En_backg_2_high = tof2En(backg_2_high)
    
    #neutron energy range to show Au resonance peak
    En_low = info['Au_normalization_settings']['En_low']
    En_high = info['Au_normalization_settings']['En_high']
    count_min = info['Au_normalization_settings']['count_min']
    count_max = info['Au_normalization_settings']['count_max']
    
    #neutron energy fit range
    En_fitrange_low = info['Au_normalization_settings']['En_fitrange_low']
    En_fitrange_high = info['Au_normalization_settings']['En_fitrange_low']
    #associated bins
    En_fitrange_lowbin = En_axis.FindBin(En_fitrange_low)
    En_fitrange_highbin = En_axis.FindBin(En_fitrange_high)

    #E_sum projection window
    Esum_min = info['Au_normalization_settings']['Esum_min']
    Esum_max = info['Au_normalization_settings']['Esum_max']
    #associated bins
    Esum_minbin = Esum_axis.FindBin(Esum_min)
    Esum_maxbin = Esum_axis.FindBin(Esum_max)

    hCumulative_BackgSubtracted = hAu_TOF3D.ProjectionX("hCumulative_BackgSubtracted")
    
    # ----------------------------- DIAGNOSTICS ----------------------------- #
    # Diagnostic projections: background1, background2, total, and capture regions (TOF axis)
    # Project background regions (Esum bins back1lowbin to back1highbin, etc.)
    hbackground1 = hAu_TOF_Esum.ProjectionY("TOF_backg_region1", backg_1_lowbin, backg_1_highbin)
    hbackground2 = hAu_TOF_Esum.ProjectionY("TOF_backg_region2", backg_2_lowbin, backg_2_highbin)
    hbackground1.SetTitle("TOF background region 1;Esum (MeV);Counts")
    hbackground2.SetTitle("TOF background region 2;Esum (MeV);Counts")

    # Combine background regions and scale
    hbackground = hbackground1.Clone("TOF_backg_regions_combined")
    hbackground.Add(hbackground2)
    hbackground.Scale(2)  
    hbackground.SetTitle("TOF_counts_backg_regions_combined;Esum (MeV);Counts")

    # Project total TOF region between background windows (i.e. signal + background)
    htotal = hAu_TOF_Esum.ProjectionY("TOF_capture_withBackg", backg_1_highbin, backg_2_lowbin)
    htotal.SetTitle("TOF_capture_withBackg;Esum (MeV);Counts")
    # Subtract background from total to get capture signal 
    hcapture = htotal.Clone("TOF_capture_backgSubtracted")
    hcapture.Add(hbackground, -1)
    hcapture.SetTitle("TOF_capture_backgSubtracted;Esum (MeV);Counts")

    #to check
    print(
    f"No. of bins in background region 1 = {hbackground1.GetNbinsX()}, "
    f"background region 2 = {hbackground2.GetNbinsX()}, "
    f"scaled background = {hbackground.GetNbinsX()}, "
    f"total region = {htotal.GetNbinsX()}, "
    f"capture = {hcapture.GetNbinsX()}"
    )

    # Optional: write to output file for diagnostic plotting
    fileout.cd()
    hAu_TOF_Esum.Write("TOF_Etot_Mcl proj yx")
    hbackground1.Write("diagnostic_TOF_backg_region1")
    hbackground2.Write("diagnostic_TOF_backg_region2")
    hbackground.Write("diagnostic_TOF_backg_regions_combined")
    htotal.Write("diagnostic_TOF_capture_withBackg")
    hcapture.Write("diagnostic_TOF_capture_backgSubtracted")


    # ----------------------------- BIN BY BIN BACKGROUND SUBTRACTION (TOF) ----------------------------- #
    
    #canvas
    canvas_bbb = ROOT.TCanvas("canvas_bbb", "TOF bin-by-bin Background Fits", 1200, 800)
    canvas_bbb.Divide(9, 8)
    
    #fit function
    tofbackg = ROOT.TF1("tofbackg", "[0] + [1]*x", backg_1_low, backg_2_high)
    tofbackg.SetParameters(50,-0.00001)  # set initial values for [0] and [1]
    
    #initializing lists to save fit results and hists
    backg_p0 = []
    backg_p1 = []
    unclean_tofs = []
    clean_tofs = []
    intermediate_tofs = []
    calculated_backg = []
    unclean_Ens = []
    intermediate_Ens = []
    backg_p0_En = []
    backg_p1_En = []
    clean_Ens = []
    
    #loop over Esum bins
    for i in range(Esum_minbin, Esum_maxbin):
        lowedge = hAu_TOF_Esum.GetYaxis().GetBinLowEdge(i)
        upedge = hAu_TOF_Esum.GetYaxis().GetBinUpEdge(i) 
        
        #define each hist per bin
        histname_base = f"bin_{i}_{lowedge:.2f}_{upedge:.2f}"
        htof_unclean = hAu_TOF_Esum.ProjectionX(f"htof_counts_unclean_{histname_base}", i, i)
        htof_intermediate   = hAu_TOF_Esum.ProjectionX(f"htof_counts_intermediate_{histname_base}", i, i)
        htof_backg  = hAu_TOF_Esum.ProjectionX(f"htof_counts_backg_{histname_base}", i, i)
        #fit background (using global reject flag)
        global reject
        reject = True
        htof_unclean.Fit(tofbackg, "EFR0Q")
        reject = False

        #save fit params
        p0 = tofbackg.GetParameter(0)
        p1 = tofbackg.GetParameter(1)
        backg_p0.append(p0)
        backg_p1.append(p1)

        #Create fit functions for region1 (left) and region2 (right) background regions 
        f_region1 = ROOT.TF1(f"f_region1_{histname_base}", fit_func_TOF, backg_1_low, backg_1_high, 2)
        f_region1.SetParameters(p0,p1)
        f_region2= ROOT.TF1(f"f_region2_{histname_base}", fit_func_TOF, backg_2_low, backg_2_high, 2)
        f_region2.SetParameters(p0, p1)

        # Add and remove to prevent ROOT function list bloat (recommended by chatgpt)
        htof_unclean.GetListOfFunctions().Add(f_region1)
        htof_unclean.GetListOfFunctions().Add(f_region2)
        ROOT.gROOT.GetListOfFunctions().Remove(f_region1)
        ROOT.gROOT.GetListOfFunctions().Remove(f_region2)

        # Draw
        canvas_bbb.cd(i - Esum_minbin + 1)  # ROOT pads start at 1
        ROOT.gPad.SetLogy()
        htof_unclean.GetXaxis().SetRangeUser(500000, 800000)
        htof_unclean.Draw("hist")
        f_region1.Draw("same")
        f_region2.Draw("same")

        # fill lists with histograms
        unclean_tofs.append(htof_unclean)
        intermediate_tofs.append(htof_intermediate)
        calculated_backg.append(htof_backg)

    # Return to main canvas
    ROOT.gROOT.cd()

    #calcualte and subtract background from bin by bin TOF hists using fit parameters obtained from above 
    for j in range(len(unclean_tofs)):
        intermediate_tofs[j].Reset()
        calculated_backg[j].Reset()

        for i in range(unclean_tofs[j].GetNbinsX()):
            bincont = unclean_tofs[j].GetBinContent(i)
            bincenter = unclean_tofs[j].GetBinCenter(i)
            # linear backg: y = mx + b
            calc_backg = backg_p1[j] * bincenter + backg_p0[j]
            correction = bincont - calc_backg

            intermediate_tofs[j].SetBinContent(i, correction)
            calculated_backg[j].SetBinContent(i, calc_backg)

        clean_tofs.append(intermediate_tofs[j])

    # see line 301 of Tutu's norm_Au.cpp to draw hists 
    # to see if fitted and calcuated backgrounds agree
    
    print("Bin-by-bin fitting and subtraction is complete.")
    print("Now checking fit and subtraction...\n")

    backg_fit_check = []

    # Create a canvas per projection
    for i in range(len(clean_tofs)):
        canvas_check_bbb = ROOT.TCanvas(f"clean_unclean_fitted_calculated_{i}", f"Clean vs Unclean TOF {i}")
        backg_fit_check.append(canvas_check_bbb)

    # Draw everything to the corresponding canvas
    for i in range(len(clean_tofs)):
        backg_fit_check[i].cd()
        ROOT.gPad.SetLogy()

        # Clean TOF
        clean_tofs[i].SetLineColor(ROOT.kBlack)
        clean_tofs[i].GetXaxis().SetRangeUser(500000, 800000)
        clean_tofs[i].Draw("hist")

        # Unclean TOF
        unclean_tofs[i].SetLineColor(ROOT.kRed)
        unclean_tofs[i].GetXaxis().SetRangeUser(500000, 800000)
        unclean_tofs[i].Draw("histsame")

        # Fitted backgrounds
        f_region2[i].SetLineColor(ROOT.kBlue)
        f_region2[i].Draw("same")
        
        f_region1[i].SetLineColor(ROOT.kBlue)
        f_region1[i].Draw("same")

        # Calculated background
        calculated_backg[i].SetLineColor(ROOT.kGreen)
        calculated_backg[i].Draw("same")

    # Sum of clean TOF histograms
    htof_sum = hAu_TOF_Esum.ProjectionX("htof_sum", Esum_minbin, Esum_maxbin)
    htof_sum.Reset()

    for h in clean_tofs:
        htof_sum.Add(h)

    # Conversion from TOF to neutron energy (En)
    hAu_yield = hAu_En_Esum.ProjectionX("hEn_yield", Esum_minbin, Esum_maxbin)
    hAu_yield.Reset()

    for i in range(1, htof_sum.GetNbinsX() + 1):  # ROOT bins start at 1
        bincont= htof_sum.GetBinContent(i)
        bincenter = htof_sum.GetXaxis().GetBinCenter(i)
        En = tof2En(bincenter) 
        hAu_yield.Fill(En, bincont)

    # Clone yield histogram for later display with specific axis ranges
    hAu_yield2 = hAu_yield.Clone("En_counts_bbb_yield")
    hAu_yield2.GetXaxis().SetRangeUser(En_low, En_high)
    hAu_yield2.GetYaxis().SetRangeUser(count_min, count_max)
    
    
    # ----------------------------- FULL BACKGROUND SUBTRACTION (TOF) ----------------------------- #


    # Full  Esum projection
    print(f"Histogram for {Esum_min}-{Esum_max} MeV projection is ({hAu_TOF_Esum.GetName()})")
    print(f"Working with Esum bins {Esum_minbin} to {Esum_maxbin}")

    # Project TOF over Esum range
    htof_fullunclean = hAu_TOF_Esum.ProjectionX("htof_fullunclean", Esum_minbin, Esum_maxbin)
    htof_fullclean = hAu_TOF_Esum.ProjectionX("htof_fullclean", Esum_minbin, Esum_maxbin)
    htof_fullclean.Reset()

    print(f"{Esum_min}–{Esum_max} MeV projection from bin number {Esum_minbin} to {Esum_maxbin}, to make 1 TOF histogram")

    # Perform fit to unclean full TOF projection
    tofbackg.SetParameters(50, -0.00001)

    # Equivalent to `reject = kTRUE` in C++ if used in your fit function
    # You may need to implement your own reject mechanism if used inside fit_func_TOF
    # For now, assume it's a global variable or handled in the function

    htof_fullunclean.Fit(tofbackg, "EFR0Q")

    # After fit, extract parameters
    backgp0full = tofbackg.GetParameter(0)
    backgp1full = tofbackg.GetParameter(1)
    print(f"par[0] for {Esum_min}–{Esum_max} in TOF = {backgp0full}")
    print(f"par[1] for {Esum_min}–{Esum_max} in TOF = {backgp1full}")
            

    #    calculate and subtract the background for each bin using 
    #    fit parameters obtained from the full TOF hist fit above

    for i in range(0,htof_fullunclean.GetNbinsX):
        bincont = htof_fullunclean.GetBinContent(i)
        bincenter = htof_fullunclean.GetBinCenter(i)
        calc_backg = backgp1full * bincenter + backgp0full
        bincont_subtr = bincont - calc_backg
        htof_fullclean.SetBinContent(i, bincont_subtr)
    
    print("Full fitting and subtraction is complete.")
    print("Now checking fit and subtraction...\n")

    htof_full_fitcheck = hAu_TOF_Esum.ProjectionX("htof_full_fitcheck", Esum_minbin, Esum_maxbin)
    htof_full_fitcheck.SetTitle("Full background fit in TOF; Time-of-Flight (ns); Counts")
    htof_full_fitcheck.GetXaxis().CenterTitle(True)
    htof_full_fitcheck.GetYaxis().CenterTitle(True)

    canvas_check_full = ROOT.TCanvas("tof_backg_fit_full")
    fullfitcheck = ROOT.TF1("fullfitcheck", f"{backgp1full} * x + {backgp0full}",backg_1_low, backg_2_high)
    canvas_check_full.cd()
    ROOT.gPad.SetLogy()
    htof_full_fitcheck.Draw()
    fullfitcheck.Draw("same")

    
    #conversion from tof to En
    hAu_fullyield = hAu_En_Esum.ProjectionX()
    hAu_fullyield.Reset()
    for i in range(0,htof_fullclean.GetNbinsX()):
        bincont = htof_fullclean.GetBinContent(i)
        bincenter = htof_fullclean.GetXaxis().GetBinCenter(i)
        En = tof2En(bincenter)
        hAu_fullyield.Fill(En,bincont)

    hAu_fullyield2 = hAu_fullyield.Clone("En_counts_full_yield")
    hAu_fullyield2.GetXaxis().SetRangeUser(En_low, En_high)
    hAu_fullyield2.GetYaxis().SetRangeUser(count_min, count_max)


    # ----------------------------- ANALYZING ENDF DATA ----------------------------- #

    print("Reading in SAMMY-broadened ENDF data...")
    Au_endf_En = []
    Au_endf_cs = []
    with open(endf_file, 'r') as file:
        for linecount, line in enumerate(file):
            line = line.strip()
            if line == "#END":
                break
            try: 
                temp_en, temp_cs = map(float, line.split())
                Au_endf_En.append(temp_en)
                Au_endf_cs.append(temp_cs)
            except ValueError:
                print(f"Skipping malformed line: {line}")
                continue

    hAu_endf = ROOT.TGraph()
    canvas_endf = ROOT.TCanvas("hAu_En_cs_endfsammy")
    for i in range(0, Au_endf_En.size()):
        hAu_endf.SetPoint(hAu_endf.GetN(), Au_endf_En.at(i), Au_endf_cs.at(i))
    canvas_endf.cd()
    hAu_endf.SetLineColor(ROOT.kBlue)
    hAu_endf.SetLineWidth(2)
    hAu_endf.Draw("AC")
    hAu_endf.SetTitle("Au197(n,g)_endf_sammybroadened; Neutron Energy (eV); Cross Section (b)")
    hAu_endf.GetXaxis().CenterTitle(True)
    hAu_endf.GetYaxis().CenterTitle(True)
    canvas_endf.Update()

    #fitting endf to Au peak obtained form bbb projection
    #comparing bbb Au yield to sammy broadened endf
    hAu_yield3 = hAu_yield2.Clone("hAu_yield_endf_comparison_bbb")
    hAu_endf_clone = hAu_endf.Clone()
    canvas_comparing = ROOT.TCanvas("comparing_endf_to_expt_bbb")
    canvas_comparing.cd()
    ROOT.gPad.SetLogy()
    endf_xaxis = ROOT.TAxis(hAu_endf_clone.GetXaxis())
    endf_xaxis.SetLimits(3.0,7.5)
    hAu_yield3.SetLineColor(ROOT.kRed)
    hAu_yield3.Draw()
    hAu_endf_clone.Draw("same") # line 499 norm_Au.cpp

    #fitting experimental data to SAMMY-broadened endf data
    # Clone yield histogram and ENDF curve
    hAu_yield4 = hAu_yield2.Clone("hAu_endf_fit_bbb")
    hAu_endf_clone2 = hAu_endf.Clone() # line 505

    canvas_fit = ROOT.TCanvas("fit_endf_to_expt_bbb")
    canvas_fit.cd()
    ROOT.gPad.SetLogy()
    hAu_yield4.SetLineColor(ROOT.kRed)
    hAu_yield4.Draw()
    hAu_endf_clone2.Draw("same") # line 510

    # Define the fit function: scaling ENDF to experimental yield
    endf_fit_func_bbb = ROOT.TF1("endf_fit_func_bbb", make_ftotalbbb(hAu_yield4), En_fitrange_low, En_fitrange_high, 1)  # En fit range in eV
    endf_fit_func_bbb.SetParameter(0, 0.28)  # Initial guess

    # Fit and extract parameters
    hAu_endf_clone2.Fit("endf_fit_func_bbb", "MRQ")
    endf_fit_func_bbb.Draw("same")

    endf_fit_func_bbb_param = endf_fit_func_bbb.GetParameter(0)
    endf_fit_func_bbb_param_error = endf_fit_func_bbb.GetParError(0)

    print(f"Fit parameter from fit of ENDF to Au yield (bin-by-bin projection): {endf_fit_func_bbb_param:.6f} ± {endf_fit_func_bbb_param_error:.6f}")

    # ----------------------------- SCALE YIELD DATA TO ENDF ----------------------------- #
    # line 520
    hAu_yield5 = hAu_yield2.Clone("hAu_endf_fit_result_bbb")
    hAu_yield5.SetTitle("Au data scaled to ENDF cross section; Neutron Energy [eV]; Cross Section [b]")
    hAu_yield5.GetXaxis().CenterTitle(True)
    hAu_yield5.GetYaxis().CenterTitle(True)
    hAu_yield5.Scale(endf_fit_func_bbb_param)
    hAu_yield5.GetYaxis().SetRangeUser(30.0, 50000.0)
    hAu_yield5.SetLineColor(ROOT.kBlack)
    hAu_yield5.SetMarkerStyle(ROOT.kFullSquare)

    hAu_endf_clone3 = hAu_endf.Clone()

    canvas_scaled = ROOT.TCanvas("scaled_yield_vs_endf_bbb")
    canvas_scaled.cd()
    ROOT.gPad.SetLogy()
    hAu_yield5.Draw()
    hAu_endf_clone3.SetLineColor(ROOT.kRed)
    hAu_endf_clone3.Draw("same")
    # norm_Au.cpp line 535
    
    # Return to default canvas ?
    # ROOT.gROOT.cd()

    #comparing full projection Au yield to sammy broadened endf data
    hAu_fullyield3 = hAu_fullyield2.Clone("hAu_endf_comparison_full")
    hAu_endf_clone4 = hAu_endf_clone.Clone()
    canvas_comparing2 = ROOT.TCanvas("comparing_endf_and_Au_data_full")
    canvas_comparing2.cd()
    hAu_fullyield3.SetLineColor(ROOT.kRed)
    hAu_fullyield3.Draw()
    hAu_endf_clone4.Draw("same")

    # fitting experimental data to sammy-broadened endf data
    hAu_fullyield4 = hAu_fullyield2.Clone("Au_endf_fit_full")
    hAu_endf_clone5 = hAu_endf_clone.Clone()
    #line 553
    canvas_fit_endf = ROOT.TCanvas("Fitting_Au_data_to_endf_full")
    canvas_fit_endf.cd()
    ROOT.gPad.SetLogy()
    hAu_fullyield4.SetLineColor(ROOT.kRed)
    hAu_fullyield4.Draw()
    hAu_endf_clone5.Draw("same")







# if user just wants to sum hists without doing any analysis
def main():
    init(autoreset = True) # for coloring output
    if len(sys.argv) != 3:
        print("Usage: python3 norm_Au.py 2018 analysis_config.yml")
        sys.exit(1)


    try:
        yearofdata = int(sys.argv[1])
    except ValueError:
        print(Fore.YELLOW+"Error: Year must be an integer in the form YYYY.")
        sys.exit(1)

    yaml_file = sys.argv[2]

    if not yaml_file.endswith(".yml") and not yaml_file.endswith(".yaml"):
        print(Fore.YELLOW+"Error: The second argument must be a YAML file (with .yml or .yaml extension).")
        sys.exit(1)

    if not os.path.isfile(yaml_file):
        print(Fore.YELLOW+f"Error: YAML file '{yaml_file}' not found.")
        sys.exit(1)

    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    
    Au_sumfile = info[f'year{yearofdata}']['filepaths']['sumfilepath_Au197']
    outfile = info[f'year{yearofdata}']['filepaths']['norm_Au_output']
    # At this point, everything is safe to continue
    print(Fore.GREEN+f"Using year {yearofdata} with config file '{yaml_file}'")
    #call norm_Au
    norm_Au(yaml_file, Au_sumfile, outfile)





if __name__ == "__main__":
    main()



