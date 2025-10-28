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


def fit_endf_to_experimental(yaml_file, endf_graph, hist, fit_min, fit_max):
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
    canvas = ROOT.TCanvas("ENDF_FitResult", "ENDF Fit Result", 800, 600)
    canvas.cd()

    scaled_hist.SetMarkerStyle(20)
    scaled_hist.SetMarkerSize(1.0)
    scaled_hist.SetMarkerColor(ROOT.kRed)
    scaled_hist.Draw("P")  # Only points

    endf_graph.SetMarkerSize(4.0)
    endf_graph.SetLineColor(ROOT.kBlack)
    endf_graph.Draw("L SAME")

    canvas.SetLogy()
    canvas.Write()

    calculate_normalization(yaml_file, scale_factor)



# Global rejection flag (when reject == True ⇒  ignores any fit contributions within the peak region)
reject = False
backg_1_high = 0
backg_2_low = 0
# TOF background fit function
def fit_func_TOF(x, par):
    if reject and backg_1_high < x[0] < backg_2_low:
        ROOT.TF1.RejectPoint()
        return 0.0
    return par[0] + par[1] * x[0]


def norm_Au(yaml_file, Au_sumfile, outfile):
    print("\n\n******************** STARTING AU ANALYSIS *************************\n\n")
    
    #open yaml (yaml_file is variable of this function)
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    
    #year of data being analyzed
    yearofdata = info['yearofdata']
    
    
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
    

    #associated bins
    #En_fitrange_lowbin = En_axis.FindBin(En_fitrange_low)
    #En_fitrange_highbin = En_axis.FindBin(En_fitrange_high)

    #E_sum projection window
    Esum_min = info['Au_normalization_settings']['Esum_min']
    Esum_max = info['Au_normalization_settings']['Esum_max']
    #associated bins
    Esum_minbin = Esum_axis.FindBin(Esum_min)
    Esum_maxbin = Esum_axis.FindBin(Esum_max)

    tof_peak_max = info['Au_normalization_settings']['tof_peak_max']
    tof_peak_min = info['Au_normalization_settings']['tof_peak_min']

    En_peak_max = tof2En(tof_peak_max)
    En_peak_min = tof2En(tof_peak_min)

    hCumulative_original = hAu_TOF3D.ProjectionX()
    hCumulative_backgSubtracted = hAu_TOF3D.ProjectionX("hCumulative_backgSubtracted")

    hAu_En_counts = hAu_En_Esum.ProjectionX("hAu_En_counts", Esum_minbin, Esum_maxbin)
    for esumBin in range(Esum_minbin, Esum_maxbin):
        #define lower and upper edges of the bins for histname_base
        lowedge = hAu_TOF_Esum.GetYaxis().GetBinLowEdge(esumBin)
        upedge = hAu_TOF_Esum.GetYaxis().GetBinUpEdge(esumBin) 
        histname_base = f"bin_{esumBin}_{lowedge:.2f}_{upedge:.2f}"
        
        #original meaning unclean/unedited
        hAu_original = hAu_TOF3D.ProjectionX(f"hAu_original_{histname_base}", esumBin, esumBin)
        hAu_backgSubtracted = hAu_original.Clone(f"hAu_backgSubtracted_{histname_base}")

        #define linear fit function for the background
        tofbackg_fit = ROOT.TF1(f"tofbackg_fit_{histname_base}", fit_func_TOF, backg_1_low, backg_2_high,2)
        tofbackg_fit.SetParameters(50,-0.00001) # initial params

        global reject
        reject = True
        hAu_original.Fit(tofbackg_fit, "EFR0Q")
        reject = False

        slope = tofbackg_fit.GetParameter(1)
        intercept = tofbackg_fit.GetParameter(0)

        for i in range(1,hAu_original.GetNbinsX()):
            binCenter = hAu_original.GetBinCenter(i)
            binContent = hAu_original.GetBinContent(i)
            backgValue = slope * binCenter + intercept
            # subtraction of backgrond
            backgValue_subtracted = binContent - backgValue
            hAu_backgSubtracted.SetBinContent(i,backgValue_subtracted)
            # accumulate background subtracted histograms here
            hCumulative_backgSubtracted.AddBinContent(i, backgValue_subtracted)

        backgLine = ROOT.TF1(f"backgLine_{histname_base}", "[0] + [1]*x", backg_1_low, backg_2_high)
        backgLine.SetParameters(intercept,slope)
        backgLine.SetLineColor(ROOT.kGreen)
        backgLine.SetLineStyle(2)
        backgLine.SetLineWidth(4)


    c_backgSubtraction = ROOT.TCanvas("Cumulative TOF Background Subtraction", "Cumulative TOF Background Subtraction",1000, 700)
    c_backgSubtraction.cd()
    hCumulative_original.SetLineColor(ROOT.kRed)
    hCumulative_backgSubtracted.SetLineColor(ROOT.kBlue)
    hCumulative_original.Draw("hist")
    hCumulative_backgSubtracted.Draw("hist same")
    legend = ROOT.TLegend(0.7, 0.7, 0.9, 0.9)
    legend.AddEntry(hCumulative_original, "Cumulative Original Histogram", "l")
    legend.AddEntry(hCumulative_backgSubtracted, "Cumulative Background-Subtracted Histogram", "l")
    legend.Draw()

    print(f"TOF Range: {tof_peak_min} - {tof_peak_max}") 
    print(f"En Range: {En_peak_min} - {En_peak_max}")

    tof_minbin = hCumulative_backgSubtracted.FindBin(tof_peak_min)
    tof_maxbin = hCumulative_backgSubtracted.FindBin(tof_peak_max)
    nEnbins = tof_maxbin - tof_minbin + 1

    graph_En = ROOT.TGraphErrors()

    index = 0
    for i in range(tof_minbin, tof_maxbin):
        #tof bin properties
        tofLowEdge = hCumulative_backgSubtracted.GetXaxis().GetBinLowEdge(i)
        tofUpEdge = hCumulative_backgSubtracted.GetXaxis().GetBinUpEdge(i)
        tofCenter = hCumulative_backgSubtracted.GetXaxis().GetBinCenter(i)
        # convert tof edges to En values
        enLowEdge = tof2En(tofUpEdge)
        enUpEdge = tof2En(tofLowEdge)
        enCenter = tof2En(tofCenter)
        #get yield values for TOF bin
        tofYield = hCumulative_backgSubtracted.GetBinContent(i) # line 338 in Au_TOF_analysis.C
        # yield range 
        minYield =  tofYield
        maxYield = minYield
        tof = tofLowEdge
        while tof <= tofUpEdge:
            bin_idx = hCumulative_backgSubtracted.FindBin(tof)
            value = hCumulative_backgSubtracted.GetBinContent(bin_idx)
            if value < minYield:
                minYield = value
            if value > maxYield:
                maxYield = value
            tof += 1
        
        yieldError = (maxYield - minYield) / 1.0
        #add points to graph_En
        graph_En.SetPoint(index, enCenter, tofYield)
        graph_En.SetPointError(index, 0, yieldError)
        index += 1



    count = 0
    EnBinIndex = 0
    currentEnBinIndex = 0
    sumContent = 0
    maxvalue = 0
    minvalue = 1000000000

    for i in range(1,hAu_En_counts.GetNbinsX()):
        binContent = hCumulative_backgSubtracted.GetBinContent(i)
        binCenter = hCumulative_backgSubtracted.GetXaxis().GetBinCenter(i)

        if binContent < 0:
            continue

        #convert bin center tof value to energy
        En = tof2En(binCenter)
        EnBinIndex = currentEnBinIndex
        currentEnBinIndex = hAu_En_counts.FindBin(En)

        #if the current bin index matches the previous one, accumulate data
        if currentEnBinIndex == EnBinIndex:
            count += 1
            sumContent += binContent

            if binContent >= maxvalue:
                maxvalue = binContent
            if binContent < minvalue:
                minvalue = binContent

            continue

        if count > 0:
            if count > 1:
                sumContent /= count
                error = maxvalue - minvalue

                hAu_En_counts.Fill(En, sumContent)
                hAu_En_counts.SetBinError(currentEnBinIndex, error)
            else:
                hAu_En_counts.Fill(En, binContent)
                hAu_En_counts.SetBinError(currentEnBinIndex, 0)

        count = 1
        sumContent = 0
        maxvalue = 0
        minvalue = 1000000000

    
    c_En_hist = ROOT.TCanvas("c_En_hist", "hAu_En_counts")
    hAu_En_counts.SetLineColor(ROOT.kBlue)
    hAu_En_counts.GetXaxis().SetTitle("Neutron Energy (eV)")
    hAu_En_counts.GetYaxis().SetTitle("Counts")
    hAu_En_counts.GetXaxis().SetRangeUser(4,6)     # why
    c_En_hist.cd()
    hAu_En_counts.Draw("hist")
    c_En_graph = ROOT.TCanvas("c_En_graph", "En_counts", 800, 600)
    graph_En.SetMarkerStyle(20)
    graph_En.SetMarkerColor(ROOT.kRed)
    graph_En.SetLineColor(ROOT.kRed)
    graph_En.SetTitle("En_Counts; Neutron Energy (eV);Counts")
    c_En_graph.cd()
    graph_En.Draw("AP")

    endfEnergy = []
    endfCrossSection = []

    with open(endf_file, 'r') as file:
        for linecount, line in enumerate(file):
            line = line.strip()
            if line == "#END":
                break
            if linecount < 6:
                continue
            try: 
                temp_En, temp_CS = map(float, line.split())
                endfEnergy.append(temp_En)
                endfCrossSection.append(temp_CS)
            except ValueError:
                #print(f"Skipping malformed line: {line}")
                continue
        

    # convert list into array
    endfEnergy_array = array('d', endfEnergy)
    endfCrossSection_array = array('d', endfCrossSection)
    print("endfEnergy:", endfEnergy)
    print("endfEnergy_array:", endfEnergy_array)

    c_endf = ROOT.TCanvas("c_endf", "ENDF Data", 800, 600)
    endfGraph = ROOT.TGraph(len(endfEnergy_array), endfEnergy_array, endfCrossSection_array)
    endfGraph.SetTitle("ENDF Data;Neutron Energy (eV);Cross Section")
    endfGraph.SetLineColor(ROOT.kBlue)
    endfGraph.SetLineWidth(4)
    #endf_xaxis = ROOT.TAxis(endfGraph.GetXaxis())
    #endf_xaxis.SetLimits(3.0,7.5)

    # plot ENDF graph
    c_endf.cd()
    endfGraph.Draw("AL")
    c_endf.Update()

    fit_endf_to_experimental(yaml_file, endfGraph, hAu_En_counts, 4.7,5.1)

    #fileout
    fileout = ROOT.TFile(outfile,"RECREATE")
    fileout.cd()
    hCumulative_backgSubtracted.Write()
    c_backgSubtraction.Write()
    c_En_graph.Write()
    c_En_graph.Write()
    c_endf.Write()
    
    print(f"Gold normalization is complete for each esum bin. Data saved to {fileout}")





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
