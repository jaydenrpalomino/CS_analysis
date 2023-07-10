import ROOT
import math
from math import sqrt
from ROOT import TH1D, TH2D, TH3D, TCanvas, TFile, TGraph, TLegend, gPad, Form, kBlack, kBlue, kRed, kCyan, kViolet, kGreen

# convert En (eV) to TOF (ns)
# TOF = sqrt((0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/(En1 * speedoflight * speedoflight))*1e9;
def En22tof(En1):
    return 20.234 * math.sqrt(939.565379e6 / (2 * En1 * math.pow(2.997924589e8, 2))) * 1e9


# convert TOF (ns) to En (eV)
# En = (0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/((tof1)/1e9)/((tof1)/1e9)/(speedoflight * speedoflight)
def tof22En(tof1):
    return (0.5 * 939.565379e6 * 20.234 * 20.234)/((tof1)/1e9)/((tof1)/1e9)/(2.99792458e8 * 2.99792458e8)

def subtract3D(hist3D_primary, hist3D_secondary, primary, secondary, ratios, normfactors, histofyield, vhprim_yield, histofrawprim1D, histofyield_rebinned, vhprim_yield_rebinned, histofrawprim1D_rebinned, kappa, kappa_uncertainty, numofatoms_Cd114, numofatoms_Cd114uncertainty, Cd114qvaluewinlow, Cd114qvaluewinhigh, Bariumrangelow, Bariumrangehigh, Multcutlow, Multcuthigh):
    
    #output file path
    fileout = TFile("/data/lansce/analysis/yields/hCd114_all_jr2514.root", "RECREATE")
    
    #define histograms
    hprimary = TH3D()
    hprimary_sub = TH3D()
    hsecondary_Pb208_Au = TH3D()
    hsecondary_Pb208_Au_rebinned = TH3D()
    hprimaryn = TH3D()
    hscalefactors = TH3D()
    hprimary_rebinned = TH3D()
    hprimary_sub_rebinned = TH3D()
    hprimary_yx = TH2D()
    hprimary_sub_yx = TH2D()
    hsecondary_yx = TH2D()
    hprimary_yx_projx = TH1D()
    hprimary_yx_projy = TH1D()
    hprimary_sub_yx_projx = TH1D()
    hprimary_sub_yx_projy = TH1D()
    hsecondary_yx_projx = TH1D()
    hsecondary_yx_projy = TH1D()
    hsecondary_112_yx_projx = TH1D()
    hsecondary_113_yx_projx = TH1D()
    
    #define vectors
    vprimary_hists = []
    vsecondary_hists = []
    vprimary_histsbbb = []
    hist3D_secondary_orig = []
    vsecondary_histsbbb = []
    vscalefactors = []

    secondary2D = []
    secondary1D_projx = []
    secondary1D_projy = []
    vprimary_bfPb = []
    vprimary_afPb = []
    vpb_scaled = []

    c10000 = TCanvas() #for changing canvas paths
    
    #target props (in mg)
    mass_Cd114_target = 98.0
    err_mass_Cd114_target = 0.1
    err_mass_sec = 0.1
    mass_sec_targets = [95.7, 10.7, 16.3]
    
    #q value windows
    Cd114_low = [4.4, 4.4, 5.1, 5.1, 5.2]
    Cd114_high = [6.9, 7.2, 6.9, 7.2, 7.2]
    Cd114lowbin = []
    Cd114highbin = []
    
    #Ba integration ranges
    ba_low = [7.50, 7.50, 7.50]
    ba_high = [8.50, 9.00, 9.50]
    
    #vector of multiplicities; mult range for diagnostic and yield determination (list is bin numbers: bin3 corresponds to multiplicity 2)
    vmultlow = [3, 3]
    vmulthigh = [6, 7]
    
    #yield params
    yieldqval = 3
    yieldbarange = 2
    yieldmult = 1
    
    checkbins = [661, 756, 842, 910, 1160, 1515] #bin numbers at which scaling factors are checked
    vEnlow = [35.0, 56.098, 121.323, 461.0, 232.0, 537.0, 666.739] #1st & 4th non-res regions,2nd and 3rd on resonance 5th edge of big res, 6th small res
    vEnhigh = [45.0, 56.7471, 122.713, 490.0, 242.0, 574.0, 674.437]
    Enlowbin = []
    Enhighbin = []

    #get histogram to be subtracted; hprimary is to be used as a check of subtractions and secondary hists
    lowenfactor = 1
    hprimary = hist3D_primary.Clone("hprimary")
    hprimary.RebinX(lowenfactor)
    hprimary_sub = hist3D_primary.Clone("hprimary_sub")
    hprimary_sub.RebinX(lowenfactor)
    
    for i in range(len(secondary)):
        hsec3D_orig = hist3D_secondary[i].Clone(f"hsec3D_orig_{i}")
        hsec3D_orig.RebinX(lowenfactor)
        hist3D_secondary_orig.append(hsec3D_orig)
        
    #hist for axes setting
    #hprimaryn = (TH3D*)hist3D_primary->Clone("hprimarynn");   #set axis and vector sizes
    hprimaryn = hprimary.Clone("hprimarynn")
    EnAxis = hprimaryn.GetXaxis()
    EsumAxis = hprimaryn.GetYaxis()
    MultAxis = hprimaryn.GetZaxis()
    
    #Cd114 window bins
    for qvwindow in range(len(Cd114_low)):
        Cd114lowbin.append(EsumAxis.FindBin(Cd114_low[qvwindow]))
        Cd114highbin.append(EsumAxis.FindBin(Cd114_high[qvwindow]))

    #En gates over which scatter subtraction is checked
    for Engate in range(len(vEnlow)):
        Enlowbin.append(EnAxis.FindBin(vEnlow[Engate]))
        Enhighbin.append(EnAxis.FindBin(vEnhigh[Engate]))
    
    #2d vector for checking scale factor as a function of mult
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
    vprimbf = [[[TH1D() for _ in range(len(Cd114_low))] for _ in range(len(Cd114_high))] for _ in range(len(ba_low))]
    vprimaf = [[[TH1D() for _ in range(len(Cd114_low))] for _ in range(len(Cd114_high))] for _ in range(len(ba_low))]
    vpbscaled = [[[TH1D() for _ in range(len(Cd114_low))] for _ in range(len(Cd114_high))] for _ in range(len(ba_low))]
    subdiagnostics = [[[TCanvas() for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]
    yielddiagnostics = [[[TCanvas() for _ in range(len(vEnlow))] for _ in range(hprimaryn.GetNbinsZ())] for _ in range(len(ba_low))]

    for barange in range(len(ba_low)):
        vprimbf[barange].resize(hprimaryn.GetNbinsZ())
        vprimaf[barange].resize(hprimaryn.GetNbinsZ())
        vpbscaled[barange].resize(hprimaryn.GetNbinsZ())
        for mult in range(hprimaryn.GetNbinsZ()):
            vprimbf[barange][mult].resize(len(vEnlow))
            vprimaf[barange][mult].resize(len(vEnlow))
            vpbscaled[barange][mult].resize(len(vEnlow))
    
    #constructing individual 1d hist
    for barange in range(len(ba_low)):
        for mult in range(hprimaryn.GetNbinsZ()):
            for Engate in range(len(vEnlow)):
                vprimbf[barange][mult][Engate] = TH1D()
                vprimaf[barange][mult][Engate] = TH1D()
                vpbscaled[barange][mult][Engate] = TH1D()
                subdiagnostics[barange][mult][Engate] = TCanvas(
                    "subdiag_{:.1f}_{:.1f}_MeV_{}_{}_mult_{:.3f}_{:.3f}_eV".format(
                        ba_low[barange], ba_high[barange], mult, mult + 1,
                        vEnlow[Engate], vEnhigh[Engate]
                    ),
                    "subdiag_{:.1f}_{:.1f}_MeV_{}_{}_mult_{:.3f}_{:.3f}_eV".format(
                        ba_low[barange], ba_high[barange], mult, mult + 1,
                        vEnlow[Engate], vEnhigh[Engate]
                    )
                )
                yielddiagnostics[barange][mult][Engate] = TCanvas(
                    "yield_{:.1f}_{:.1f}_MeV_{}_{}_mult_{:.3f}_{:.3f}_eV".format(
                        ba_low[barange], ba_high[barange], mult, mult + 1,
                        vEnlow[Engate], vEnhigh[Engate]
                    ),
                    "yield_{:.1f}_{:.1f}_MeV_{}_{}_mult_{:.3f}_{:.3f}_eV".format(
                        ba_low[barange], ba_high[barange], mult, mult + 1,
                        vEnlow[Engate], vEnhigh[Engate]
                    )
                )
                
    #vector for slide show
    vprimaf_slides = [] #for slides
    vprimaf_slides.resize(len(ba_low))
    for barange in range(len(ba_low)):
        vprimaf_slides[barange].resize(hprimaryn.GetNbinsZ())
        for mult in range(hprimaryn.GetNbinsZ()):
            vprimaf_slides[barange][mult].resize(hprimaryn.GetNbinsX())
            
    #constructing individual 1d hist
    for barange in range(len(ba_low)):
        for mult in range(hprimaryn.GetNbinsZ()):
            for Engate in range(hprimaryn.GetNbinsX()):
                vprimaf_slides[barange][mult][Engate] = TH1D()
    
    print("\n")
    #Output file path
    #fileout = ROOT.TFile("/data/lansce/analysis/yields/hCd114_all.root", "RECREATE")
    print("\n******************** SUBTRACTING CONTAMINANTS TO GET YIELD *************************\n")
    
    #read assay info for Cd isotopes via assay.txt
    row = 8
    column = 8
    assay = [[0.0] * column for _ in range(row)]
    # in assay_all.txt
    # lines: line 1 = Cd114 line 2 = Cd113 line 3 = Cd112 line 4 = Cd111 line 5 = Cd110 line 6 = Cd108 line 7 = Cd106 line 8 = Pb208
    # columns: %114Cd %113Cd %112Cd %111Cd %110Cd %108Cd %106Cd %208Pb
    with open("/home/kta38/lansce/Analysis/lansce_analysis/assay.txt", "r") as assay_file:
        for i in range(row):
            for j in range(column):
                assay[i][j] = float(assay_file.readline().strip())
                # print(assay[i][j])

    assay_error = [[0.0] * column for _ in range(row)]
    with open("/home/kta38/lansce/Analysis/lansce_analysis/assay_errors.txt", "r") as assay_error_file:
        for i in range(row):
            for j in range(column):
                assay_error[i][j] = float(assay_error_file.readline().strip())
                # print(assay_error[i][j])
                
    #assignment of assay lines to the input primary and secondary isotopes
    #we will be accessing the relevant info with the assay[][] array via:
    #assay[primary_assay][secondary_assay[i]]
    primary_assay = -1
    secondary_assay = []
    if primary == 114:
        primary_assay = 0
    elif primary == 113:
        primary_assay = 1
    elif primary == 112:
        primary_assay = 2
    elif primary == 111:
        primary_assay = 3
    elif primary == 110:
        primary_assay = 4
    else:
        primary_assay = 5
        
    for i in range(len(secondary)):
        if secondary[i] == 114:
            secondary_assay.append(0)
        elif secondary[i] == 113:
            secondary_assay.append(1)
        elif secondary[i] == 112:
            secondary_assay.append(2)
        elif secondary[i] == 111:
            secondary_assay.append(3)
        elif secondary[i] == 110:
            secondary_assay.append(4)
        elif secondary[i] == 108:
            secondary_assay.append(5)
        elif secondary[i] == 106:
            secondary_assay.append(6)
        elif secondary[i] == 208:
            secondary_assay.append(7)

    #mass of targets
    primary_mass = 0.0
    secondary_mass = []
    if primary == 114:
        primary_mass = 98.0
    elif primary == 113:
        primary_mass = 10.7
    elif primary == 112:
        primary_mass = 95.7
    elif primary == 111:
        primary_mass = 95.8
    elif primary == 110:
        primary_mass = 96.4
    else:
        print("Invalid primary nucleus!!! Currently we support 114, 113, or 112")
        exit(1)

    for i in range(len(secondary)):
        if secondary[i] == 114:
            secondary_mass.append(98.0)
        elif secondary[i] == 113:
            secondary_mass.append(10.7)
        elif secondary[i] == 112:
            secondary_mass.append(95.7)
        elif secondary[i] == 111:
            secondary_mass.append(95.8)
        elif secondary[i] == 110:
            secondary_mass.append(96.4)
        elif secondary[i] == 108:
            secondary_mass.append(0.0)
        elif secondary[i] == 106:
            secondary_mass.append(0.0)
        elif secondary[i] == 208:
            secondary_mass.append(158.2)
            
    #Relative atomic masses of Cd isotopes: published by M. Wang, G. Audi, A.H. Wapstra, F.G. Kondev, M. MacCormick, X. Xu, and B. Pfeiffer in The AME2012 Atomic Mass Evaluation
    primary_molar_mass = 0.0
    secondary_molar_mass = []

    if primary == 114:
        primary_molar_mass = 113.90336509
    elif primary == 113:
        primary_molar_mass = 112.90440813
    elif primary == 112:
        primary_molar_mass = 111.90276287
    elif primary == 111:
        primary_molar_mass = 110.90418287
    elif primary == 110:
        primary_molar_mass = 109.90300661

    for i in range(len(secondary)):
        if secondary[i] == 114:
            secondary_molar_mass.append(113.90336509)
        elif secondary[i] == 113:
            secondary_molar_mass.append(112.90440813)
        elif secondary[i] == 112:
            secondary_molar_mass.append(111.90276287)
        elif secondary[i] == 111:
            secondary_molar_mass.append(110.90418287)
        elif secondary[i] == 110:
            secondary_molar_mass.append(109.90300661)
        elif secondary[i] == 108:
            secondary_molar_mass.append(107.9041834)
        elif secondary[i] == 106:
            secondary_molar_mass.append(105.9064599)
        elif secondary[i] == 208:
            secondary_molar_mass.append(207.9766525)
  
    # Get ratios
    # Ratios will be calculated based on proton scalers such that
    # the first element of ratios will be primary/secondary[0],
    # the second element of ratios will be primary/secondary[1], ...
    # Ratios of proton scalers
    for i in range(len(ratios)):
        print(f"ratio of proton scalers {primary}/{secondary[i]} = {ratios[i]}")

    # Normalize secondary isotopes to primary and subtract using calculated scale factor
    for i in range(len(ratios)):
        Scalefactor = 0.0
        print("check on scale factors:")
        print(f"primary = {primary}, primary_assay = {primary_assay}")
        print(f"secondary[{i}] = {secondary[i]}, secondary_assay[{i}] = {secondary_assay[i]}")
    
        #*** calculate scale factor from proton scalers and target compositions and masses
        print("calculating Scalefactor:")
        Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]]) / assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i]) / (secondary_mass[i] * primary_molar_mass)
        print(f"Scalefactor = (({ratios[i]} * {assay[primary_assay][secondary_assay[i]]}) / {assay[secondary_assay[i]][secondary_assay[i]]}) * ({primary_mass} * {secondary_molar_mass[i]}) / ({secondary_mass[i]} * {primary_molar_mass})")
        print(f"Scalefactor for {secondary[i]} = {Scalefactor}\n")

        #*** scale factor uncertainty
        Scalefactor_error = 0
        ScalefactorforbinUncertainty = 0
        print("calculating Scalefactor uncertainty:")
    
        #Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((0.01*assay[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((0.01*assay[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2)));
        #cout << "Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((0.01*assay[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((0.01*assay[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2)));" << endl;
        #cout << "Scalefactor_uncertainty = sqrt(pow(" << Scalefactor << ",2) * " << "(pow((0.01*" << assay[primary_assay][secondary_assay[i]] << "/" << assay[primary_assay][secondary_assay[i]] << "),2)" << " + pow((0.01*" <<assay[secondary_assay[i]][secondary_assay[i]]<< "/" << assay[secondary_assay[i]][secondary_assay[i]] << "),2))" << endl;
        #cout << "Scalefactor uncertainty for " << secondary[i] << " = " <<  Scalefactor_error << endl;
        #ScalefactorforbinUncertainty = 1 + Scalefactor_error/Scalefactor;
        #cout << "Scalefactor for bin uncertainty = " << ScalefactorforbinUncertainty << "%" << endl << endl;*/

        Scalefactor_error = math.sqrt(math.pow(Scalefactor, 2) * (math.pow((assay_error[primary_assay][secondary_assay[i]] / assay[primary_assay][secondary_assay[i]]), 2) + math.pow((assay_error[secondary_assay[i]][secondary_assay[i]] / assay[secondary_assay[i]][secondary_assay[i]]), 2) + math.pow((err_mass_Cd114_target / mass_Cd114_target), 2) + math.pow((err_mass_sec / mass_sec_targets[i]), 2)))
        print(f"Scalefactor_error = math.sqrt(math.pow(Scalefactor, 2) * (math.pow(({assay_error[primary_assay][secondary_assay[i]]} / {assay[primary_assay][secondary_assay[i]]}), 2) + math.pow(({assay_error[secondary_assay[i]][secondary_assay[i]]} / {assay[secondary_assay[i]][secondary_assay[i]]}), 2) + math.pow(({err_mass_Cd114_target} / {mass_Cd114_target}), 2) + math.pow(({err_mass_sec} / {mass_sec_targets[i]}), 2))))")
        print(f"Scalefactor_error = math.sqrt(math.pow({Scalefactor}, 2) * (math.pow(({assay_error[primary_assay][secondary_assay[i]]} / {assay[primary_assay][secondary_assay[i]]}), 2) + math.pow(({assay_error[secondary_assay[i]][secondary_assay[i]]} / {assay[secondary_assay[i]][secondary_assay[i]]}), 2) + math.pow(({err_mass_Cd114_target} / {mass_Cd114_target}), 2) + math.pow(({err_mass_sec} / {mass_sec_targets[i]}), 2))))")
        print(f"Scalefactor uncertainty for {secondary[i]} = {Scalefactor_error}")
        ScalefactorforbinUncertainty = 1 + Scalefactor_error / Scalefactor
        print(f"Scalefactor for bin uncertainty = {ScalefactorforbinUncertainty}%\n")
    
        #*** call sumw2()
        hprimary_sub.Sumw2()
        hist3D_secondary_orig[i].Sumw2()

        #*** check the errors before Cd scaling and subtractions
        output_file = open("output_file.txt", "w")
        output_file2 = open("output_file2.txt", "w")

        hprim_con_n_Err = ROOT.TH3D(f"hprim_con_n_Err_sub_{secondary[i]}", f"hprim_con_n_Err_sub_{secondary[i]}", hprimary_sub.GetNbinsX(), 0.005, 5e6, hprimary_sub.GetNbinsY(), 0, 20, hprimary_sub.GetNbinsZ(), 0, 20)
        hprim_con_n_Err.Reset()
        hsec_con_n_Err_unsc = ROOT.TH3D(f"hsec_con_n_Err_unsc_{secondary[i]}", f"hsec_con_n_Err_unsc_{secondary[i]}", hprimary_sub.GetNbinsX(), 0.005, 5e6, hprimary_sub.GetNbinsY(), 0, 20, hprimary_sub.GetNbinsZ(), 0, 20)
        hsec_con_n_Err_unsc.Reset()
        hsec_con_n_Err_scaled = ROOT.TH3D(f"hsec_con_n_Err_scaled_{secondary[i]}", f"hsec_con_n_Err_scaled_{secondary[i]}", hprimary_sub.GetNbinsX(), 0.005, 5e6, hprimary_sub.GetNbinsY(), 0, 20, hprimary_sub.GetNbinsZ(), 0, 20)
        hsec_con_n_Err_scaled.Reset()

        primbincontraw = 0
        primbinconterrorraw = 0
        secbincontraw = 0
        secbinconterrorraw = 0
        secbincontscaled = 0
        secbinconterrorscaled = 0
        secbinconterrorscaled_corr = 0
        prop_uncertainty = 0

        #dont need this if statement if Pb is being subtracted in a different code
        if secondary[i] != 208:
            # print("*secondary is =", secondary[i])
            output_file = open(f"/data/lansce/analysis/yields/errortracking_before_{secondary[i]}Cd_sub.txt", "w")
            output_file2 = open(f"/data/lansce/analysis/yields/errortracking_after_{secondary[i]}Cd_sub.txt", "w")
            for numofbinsx in range(hprimary_sub.GetNbinsX()):
                for numofbinsy in range(hprimary_sub.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub.GetNbinsZ()):
                        primbincontraw = hprimary_sub.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprimary_sub.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincontraw = hist3D_secondary_orig[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorraw = hist3D_secondary_orig[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        hprim_con_n_Err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, primbincontraw)
                        hprim_con_n_Err.SetBinError(numofbinsx, numofbinsy, numofbinsz, primbinconterrorraw)
                        hsec_con_n_Err_unsc.SetBinContent(numofbinsx, numofbinsy, numofbinsz, secbincontraw)
                        hsec_con_n_Err_unsc.SetBinError(numofbinsx, numofbinsy, numofbinsz, secbinconterrorraw)
                        #if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            #print("*bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincontraw,
                                  #", error raw =", primbinconterrorraw, ", %error =", (primbinconterrorraw / primbincontraw) * 100,
                                  #", error cal =", math.sqrt(primbincontraw), ", sec", secondary[i], "bincont =", secbincontraw,
                                  #", error raw =", secbinconterrorraw, ", error cal =", math.sqrt(secbincontraw))
                        
                        
                        # scale contaminant 3d by scalefactor
                        hist3D_secondary_orig[i].Scale(Scalefactor)
                        
                        #scale the uncertainties by the scalefactor uncertainty
                        #print("**secondary is =", secondary[i])
                        
            for numofbinsx in range(hprimary_sub.GetNbinsX()):
                for numofbinsy in range(hprimary_sub.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub.GetNbinsZ()):
                        # info before scaling
                        primbincontraw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincontraw = hsec_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorraw = hsec_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        
                        #info after scaling
                        secbincontscaled = hist3D_secondary_orig[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorscaled = hist3D_secondary_orig[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorscaled_corr = secbinconterrorscaled * ScalefactorforbinUncertainty

                        hsec_con_n_Err_scaled.SetBinContent(numofbinsx, numofbinsy, numofbinsz, secbincontscaled)
                        hsec_con_n_Err_scaled.SetBinError(numofbinsx, numofbinsy, numofbinsz, secbinconterrorscaled_corr)

                        #if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            #print("**check scaling...")
                            #print("**bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincontraw, ", error raw =", primbinconterrorraw, ", %error =", (primbinconterrorraw / primbincontraw) * 100, ", error cal =", sqrt(primbincontraw), ", sec", secondary[i], ", bincont =", secbincontraw, ", error =", secbinconterrorraw, ", cal error =", sqrt(secbincontraw), ", scaled sec bincont =", secbincontscaled, ", scaled sec error =", secbinconterrorscaled, ", scaled sec error corrected =", secbinconterrorscaled_corr)

                        #if primbincontraw > 0:
                            #output_file.write("bin x,y,z = " + str(numofbinsx) + "," + str(numofbinsy) + "," + str(numofbinsz) + ", prim bincont = " + str(primbincontraw) + ", error raw = " + str(primbinconterrorraw) + ", error cal = " + str(sqrt(primbincontraw)) + ", sec " + str(secondary[i]) + ", bincont = " + str(secbincontraw) + ", error = " + str(secbinconterrorraw) + ", cal error = " + str(sqrt(secbincontraw)) + ", scaled sec bincont = " + str(secbincontscaled) + ", scaled sec error = " + str(secbinconterrorscaled) + ", scaled sec error corrected = " + str(secbinconterrorscaled_corr) + "\n")

                        hist3D_secondary_orig[i].SetBinContent(numofbinsx, numofbinsy, numofbinsz, secbincontscaled)
                        hist3D_secondary_orig[i].SetBinError(numofbinsx, numofbinsy, numofbinsz, secbinconterrorscaled_corr)
            
            #now propagate the uncertainty: new prim = old prim - scaled secondary ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
            print("***secondary is =", secondary[i])
            for numofbinsx in range(hprimary_sub.GetNbinsX()):
                for numofbinsy in range(hprimary_sub.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub.GetNbinsZ()):
                        # to check to be sure hist info hasn't changed
                        primbincont = hprimary_sub.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterr = hprimary_sub.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincont = hist3D_secondary_orig[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterr = hist3D_secondary_orig[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        prop_uncer = sqrt(pow(primbinconterr, 2) + pow(secbinconterr, 2))
                        print(
                            "prim bincont =", primbincont,
                            "error =", primbinconterr,
                            "sec bincont =", secbincont,
                            "error =", secbinconterr,
                            "prop unc =", prop_uncer
                        )
                        
                        #info before scaling
                        primbincontraw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincontraw = hsec_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorraw = hsec_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        
                        #info after scaling
                        secbincontscaled = hsec_con_n_Err_scaled.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorscaled_corr = hsec_con_n_Err_scaled.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        #*** propagating uncertainty
                        #approach 1: total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
                        prim_minus_sec = primbincontraw - secbincontscaled
                        prop_uncertainty = math.sqrt(pow(primbinconterrorraw, 2) + pow(secbinconterrorscaled_corr, 2))

                        # Approach 2: Scaling error = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor)^2)
                        #               Total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
                        error_scaling_sec = secbincontscaled * math.sqrt(pow((secbinconterrorscaled_corr / ScalefactorforbinUncertainty / secbincontscaled), 2) + pow((Scalefactor_error / Scalefactor), 2))
                        prop_uncert_total = math.sqrt(pow(primbinconterrorraw, 2) + pow(error_scaling_sec, 2))

                        # Subtract and set error
                        if primbincontraw > 0 and secbincontraw > 0:
                            hprimary_sub.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sec)
                            # hprimary_sub.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncertainty)
                            hprimary_sub.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                            hprimary_sub.SetDrawOption("box")
                            
                        """
                        if numofbinsx >= 400 and numofbinsx <= 440:
                            # if primbincontraw != 0 and secbincontraw != 0:
                            print("$$$$***bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincontraw, ", error raw =", primbinconterrorraw, ", error cal =", math.sqrt(primbincontraw), ", sec", secondary[i], ", bincont =", secbincontraw, ", error =", secbinconterrorraw, ", cal error =", math.sqrt(secbincontraw), ", scaled sec bincont =", secbincontscaled, ", scaled sec error =", (secbinconterrorscaled_corr / ScalefactorforbinUncertainty), ", total scaling error (scalef err + bincont err) =", error_scaling_sec, ", bincont of 114 af", secondary[i], "sub =", prim_minus_sec, ", prop uncert approach 1 =", prop_uncertainty, ", scaling error =", error_scaling_sec, ", prop_uncert approach 2 =", prop_uncert_total)
                        """

                        if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            # Few lines to check scaling ...
                            # print("***check subtraction...")
                            # print("***bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincontraw, ", error raw =", primbinconterrorraw, ", error cal =", math.sqrt(primbincontraw), ", sec", secondary[i], ", bincont =", secbincontraw, ", error =", secbinconterrorraw, ", cal error =", math.sqrt(secbincontraw), ", scaled sec bincont =", secbincontscaled, ", scaled sec error =", (secbinconterrorscaled_corr / ScalefactorforbinUncertainty), ", scaled sec error corrected =", secbinconterrorscaled_corr, ", bincont of 114 af", secondary[i], "sub =", prim_minus_sec, ", prop uncert approach 1 =", prop_uncertainty, ", scaling error =", error_scaling_sec, ", prop_uncert approach 2 =", prop_uncert_total)
                            print("***bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincontraw, ", error raw =", primbinconterrorraw, ", %error =", (primbinconterrorraw/primbincontraw)*100, ", error cal =", math.sqrt(primbincontraw), ", sec", secondary[i], ", bincont =", secbincontraw, ", error =", secbinconterrorraw, ", cal error =", math.sqrt(secbincontraw), ", scaled sec bincont =", secbincontscaled, ", scaled sec error =", (secbinconterrorscaled_corr/ScalefactorforbinUncertainty), ", total scaling error (scalef err + bincont err) =", error_scaling_sec, ", bincont of 114 af", secondary[i], "sub =", prim_minus_sec, ", error (prop_uncert) =", prop_uncert_total, ", %error =", (prop_uncert_total/prim_minus_sec)*100)
                            # To check and be sure hist info hasn't changed
                            # print("^^^bin xyz", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincont, ", error =", primbinconterr, ", sec =", secbincont, ", error =", secbinconterr, ", prop error =", prop_uncer)

                        if primbincontraw > 0:
                            output_file.write(">bin x,y,z = " + str(numofbinsx) + "," + str(numofbinsy) + "," + str(numofbinsz) + ", prim bincont = " + str(primbincontraw) + ", error raw = " + str(primbinconterrorraw) + ", error cal = " + str(math.sqrt(primbincontraw)) + ", sec " + str(secondary[i]) + ", bincont = " + str(secbincontraw) + ", error = " + str(secbinconterrorraw) + ", cal error = " + str(math.sqrt(secbincontraw)) + ", scaled sec bincont = " + str(secbincontscaled) + ", scaled sec error = " + str(secbinconterrorscaled_corr/ScalefactorforbinUncertainty) + ", scaled sec error corrected = " + str(secbinconterrorscaled_corr) + ", bincont of 114 af " + str(secondary[i]) + " sub = " + str(prim_minus_sec) + ", prop uncert approach 1 = " + str(prop_uncertainty) + ", scaling error = " + str(error_scaling_sec) + ", prop_uncert approach 2 = " + str(prop_uncert_total) + "\n")

            #check the errors after Cd subtractions
            print()
            print("****secondary is =", secondary[i])
            for numofbinsx in range(hprimary_sub.GetNbinsX()):
                for numofbinsy in range(hprimary_sub.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub.GetNbinsZ()):
                        # before scaling and subtraction
                        primbincontraw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        # after scaling and subtraction
                        primbincont = hprimary_sub.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterr = hprimary_sub.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            print("****bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", secondary[i], "sub =", primbincontraw, ", error =", primbinconterrorraw, ", error cal =", sqrt(primbincontraw), ", %error =", (primbinconterrorraw / primbincontraw) * 100, ", prim bincont af", secondary[i], "sub =", primbincont, ", error =", primbinconterr, ", error cal =", sqrt(primbincont), ", %error =", (primbinconterr / primbincont) * 100)
                        if primbincontraw > 0:
                            output_file2.write("bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", secondary[i], "sub =", primbincontraw, ", error =", primbinconterrorraw, ", error cal =", sqrt(primbincontraw), ", %error =", (primbinconterrorraw / primbincontraw) * 100, ", prim bincont af", secondary[i], "sub =", primbincont, ", error =", primbinconterr, ", error cal =", sqrt(primbincont), ", %error =", (primbinconterr / primbincont) * 100)
                
        print()
        
        #if secondary is Pb, this means Cd contaminants subtraction is done, send input to subtractpb.cpp to calculate scale factor for scaling
        if secondary[i] == 208:
            print("*****secondary is =", secondary[i])
            hsecondary_Pb208_Au = hist3D_secondary_orig[i].Clone("hsecondary_Pb208_Au")
            
            #for each Esum range, get scale factor for each multiplicity, scale and subtract
            for barange in range(len(ba_low)):
                lowf = int(ba_low[barange])
                lowdiff = ba_low[barange] - lowf
                lows = 10 * lowdiff
                highf = int(ba_high[barange])
                highdiff = ba_high[barange] - highf
                highs = 10 * highdiff
                # print("***Ba low first =", lowf, ", Ba low second =", lows, ", Ba high first =", highf, ", Ba high second =", highs)
                vprimary_histsbbb.append(hprimary_sub.Clone("hprimary_subpb_bbb_{}pt{}_{}pt{}".format(lowf, lows, highf, highs)))
                vsecondary_histsbbb.append(hist3D_secondary_orig[i].Clone("hsecondary_Pb208_subpb_bbb_{}pt{}_{}pt{}".format(lowf, lows, highf, highs)))
                # scalefactor 3d
                hscalefactors = hist3D_secondary_orig[i].Clone("hscalefactors_bbb_{}pt{}_{}pt{}".format(lowf, lows, highf, highs))
                hscalefactors.Reset()
                vscalefactors.append(hscalefactors)
            
                for mult in range(hprimary_sub.GetNbinsZ()):
                    scaling_array = []
                    scaling_arrayE = []
                    subtractpb(vprimary_histsbbb[barange], vsecondary_histsbbb[barange], mult, mult + 1, ba_low[barange], ba_high[barange], scaling_array, scaling_arrayE)

                    # check if scale factor and error vectors are filled
                    # for sf in range(len(scaling_arrayE)):
                    #     if mult > 0 and mult < 2 and scaling_arrayE[sf] > 0:
                    #         print("******", sf, ", scaling factor =", scaling_array[sf], ", error =", scaling_arrayE[sf])
                    for k in range(len(scaling_array)):
                        if -10000000 < scaling_array[k] < 10000000:
                            for j in range(vsecondary_histsbbb[barange].GetNbinsY()):
                                # scaling and correcting error
                                binconttemp = vsecondary_histsbbb[barange].GetBinContent(k, j, mult + 1)
                                binconttemp *= scaling_array[k]
                                binconttempError = vsecondary_histsbbb[barange].GetBinError(k, j, mult + 1)
                                binconttempError *= scaling_array[k]
                                error_scaling_sec = binconttemp * sqrt(pow((binconttempError / binconttemp), 2) + pow(scaling_arrayE[k], 2))
                                if binconttemp > 0:
                                    vsecondary_histsbbb[barange].SetBinContent(k, j, mult + 1, binconttemp)
                                    vsecondary_histsbbb[barange].SetBinError(k, j, mult + 1, error_scaling_sec)
                                    # set scale factors
                                    vscalefactors[barange].SetBinContent(k, j, mult + 1, scaling_array[k])
                                    
                                #checking a specific bin to see if the scaling is right; is the right bin been scaled with the correct scaling factor?
                                #if barange == 0 and (mult+1) ==2 and k == 900 and j == 62:
                                if barange == 0 and (mult+1) == 2 and k == 0 and j == 2:
                                    bincontprim = vprimary_histsbbb[barange].GetBinContent(k, j, mult+1)
                                    binconcheck = hsecondary_Pb208_Au.GetBinContent(k, j, mult+1)
                                    binconcheckscaled = vsecondary_histsbbb[barange].GetBinContent(k, j, mult+1)
                                    print("******bin x,y,z = " + str(k) + "," + str(j) + "," + str(mult+1) + ", prim bincon = " + str(bincontprim) + ", error = " + str(vprimary_histsbbb[barange].GetBinError(k, j, mult+1)) + ", unscaled sec bincon = " + str(binconcheck) + ", error = " + str(hsecondary_Pb208_Au.GetBinError(k, j, mult+1)) +  ", scaled sec bincon = " + str(binconcheckscaled) + ", error = " + str(scaling_array[k]*hsecondary_Pb208_Au.GetBinError(k, j, mult+1)) + ", scaling error = " + str(error_scaling_sec) + ", scale factor = " + str(scaling_array[k]) + ", scale factor error = " + str(scaling_arrayE[k]))

                    #make TGraph of scale factor vs mult for each esum range
                    for binnum in range(len(checkbins)):
                        for k in range(len(scaling_array)):
                            if -10000000 < scaling_array[k] and scaling_array[k] < 10000000:
                                if k == checkbins[binnum]:
                                    vscalefactorsgraphs[barange][binnum].cd()
                                    bincnterrj = hprimary_sub.GetXaxis().GetBinCenter(checkbins[binnum])
                                    vgraph[barange][binnum].SetPoint(mult-1, mult, scaling_array[k])
                                    vgraph[barange][binnum].Draw("AP*")
                                    # print("Esum range = " + str(ba_low[barange]) + "-" + str(ba_high[barange]) + " MeV, x (mult) = " + str(mult) + ", y (scale factor) = " + str(scaling_array[k]) + ", k = " + str(k) + ", En = " + str(bincnterrj))

                    
                vprimary_histsbbb[barange].GetXaxis().SetRangeUser(0.005, 5e6)
                vprimary_histsbbb[barange].GetYaxis().SetRangeUser(0., 20.)
                vprimary_histsbbb[barange].GetZaxis().SetRangeUser(0., 20.)
                vsecondary_histsbbb[barange].GetXaxis().SetRangeUser(0.005, 5e6)
                vsecondary_histsbbb[barange].GetYaxis().SetRangeUser(0., 20.)
                vsecondary_histsbbb[barange].GetZaxis().SetRangeUser(0., 20.)

                #subtract Pb from 114Cd bib by bin and propagrate error:clean prim = cd_sub prim - scaled Pb  ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
                for numofbinsx in range(hprimary_sub.GetNbinsX()):
                    for numofbinsy in range(hprimary_sub.GetNbinsY()):
                        for numofbinsz in range(hprimary_sub.GetNbinsZ()):
                            # total error = sqrt((del 114Cd)^2 + (Pb208_scaling_error)^2)
                            primbincont = vprimary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            primbinconterr = vprimary_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            secbincont = vsecondary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            secbinconterr = vsecondary_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            prim_minus_sec = primbincont - secbincont
                            prop_uncert_total = math.sqrt(primbinconterr**2 + secbinconterr**2)

                            #if math.isnan(prim_minus_sec):
                                #prim_minus_sec = 0
                            #if math.isnan(prop_uncert_total):
                                #prop_uncert_total = 0

                            vprimary_histsbbb[barange].SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sec)
                            vprimary_histsbbb[barange].SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                            
                            if primbincont > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                                # if math.isnan(prop_uncert_total):
                                # if math.isnan(prim_minus_sec) or math.isnan(prop_uncert_total):
                                print("%%%%******bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf sub =", primbincont, ", error =", primbinconterr, ", scaled", secondary[i], "Pb bincont =", secbincont, ", error =", secbinconterr, ", af sub, prim bincont =", prim_minus_sec, ", error =", prop_uncert_total)
                    
                    
                #vprimary_histsbbb[barange]->Add(vsecondary_histsbbb[barange],-1);
                print() #line 631
                
                #errors after scatter (Pb) subraction ba_low
                
                for numofbinsx in range(vprimary_histsbbb[barange].GetNbinsX()):
                    for numofbinsy in range(vprimary_histsbbb[barange].GetNbinsY()):
                        for numofbinsz in range(vprimary_histsbbb[barange].GetNbinsZ()):

                            bincontentt = vprimary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            bincontenterr = vprimary_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            # vprimerrors_bf_Cdsub[i][numofbins] = bincontenterr
                            bincontenterr_cal = sqrt(vprimary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz))
                            # vprimerrors_bf_Cdsub_cal[i][numofbins] = bincontenterr_cal

                            bincontentt_sec = vsecondary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            bincontenterr_sec = vsecondary_histsbbb[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            # vsecerrors[i][numofbins] = bincontent_sec
                            bincontenterr_sec_cal = sqrt(vsecondary_histsbbb[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz))
                            # vsecerrors_cal[i][numofbins] = bincontent_sec_cal

                            """
                            if bincontentt < 0 or bincontentt > 0:  # if bincontentt > 0:
                                if numofbinsy <= 100:
                                    if numofbinsz <= 6:
                                        output_file3.write("after all background subtractions, bin x,y,z = " +
                                                           str(numofbinsx) + "," +
                                                           str(numofbinsy) + "," +
                                                           str(numofbinsz) + ", prim bincont = " +
                                                           str(bincontentt) + ", error raw = " +
                                                           str(bincontenterr) + ", %raw = " +
                                                           str((bincontenterr / bincontentt) * 100) + "%, error cal = " +
                                                           str(bincontenterr_cal) + ", %cal = " +
                                                           str((bincontenterr_cal / bincontentt) * 100) + "%, sec " +
                                                           str(secondary[i]) + " bincont = " +
                                                           str(bincontentt_sec) + ", error raw = " +
                                                           str(bincontenterr_sec) + ", error cal = " +
                                                           str(bincontenterr_sec_cal) + "\n")
                            """

    
    print()

    c10000.cd()
    c10000.cd()

    print("Now subtracting rebinned primary ...\n")

    # ************* Preparing Rebinned subtraction
    # Get histogram to be subtracted; hprimary is be used as a check of subtractions
    hprimary_rebinned = hist3D_primary.Clone("hprimary_rebinned")
    hprimary_rebinned.RebinX(20)
    hprimary_sub_rebinned = hist3D_primary.Clone("hprimary_sub_rebinned")
    hprimary_sub_rebinned.RebinX(20)

    hist3D_secondary_rebinned = []
    vprimary_histsbbb_rebinned = []
    vsecondary_histsbbb_rebinned = []

    for i in range(len(secondary)):
        hsec3D = hist3D_secondary[i].Clone("hsec3D_" + str(i))
        hsec3D.RebinX(20)
        hist3D_secondary_rebinned.append(hsec3D)
    
    #get ratios
    for i in range(len(ratios)):
        print("ratio of proton scalers " + str(primary) + "/" + str(secondary[i]) + " = " + str(ratios[i]))
        
    for i in range(len(ratios)):
        Scalefactor = 0
        print("check on scale factors:")
        print("primary =", primary, ", primary_assay =", primary_assay)
        print("secondary[" + str(i) + "] =", secondary[i], ", secondary_assay[" + str(i) + "] =", secondary_assay[i])

        # *** calculate scale factor from proton scalers and target compositions and masses
        print("calculating Scalefactor:")
        print("Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]])/assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i])/(secondary_mass[i] * primary_molar_mass);")
        Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]]) / assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i]) / (secondary_mass[i] * primary_molar_mass)
        print("Scalefactor = ((" + str(ratios[i]) + " * " + str(assay[primary_assay][secondary_assay[i]]) + ")/" + str(assay[secondary_assay[i]][secondary_assay[i]]) + ")" + " * (" + str(primary_mass) + " * " + str(secondary_molar_mass[i]) + ")/(" + str(secondary_mass[i]) + " * " + str(primary_molar_mass) + ")")
        print("Scalefactor for " + str(secondary[i]) + " =", Scalefactor)
        print()
        
        # *** scale factor uncertainty
        Scalefactor_error = 0
        ScalefactorforbinUncertainty = 0
        print("calculating Scalefactor uncertainty:")

        Scalefactor_error = sqrt(pow(Scalefactor, 2) * (pow((assay_error[primary_assay][secondary_assay[i]] / assay[primary_assay][secondary_assay[i]]), 2) + pow((assay_error[secondary_assay[i]][secondary_assay[i]] / assay[secondary_assay[i]][secondary_assay[i]]), 2) + pow((err_mass_Cd114_target / mass_Cd114_target), 2) + pow((err_mass_sec / mass_sec_targets[i]), 2)))
        print("Scalefactor_error = sqrt(pow(Scalefactor, 2) * (pow((assay_error[primary_assay][secondary_assay[i]] / assay[primary_assay][secondary_assay[i]]), 2) + pow((assay_error[secondary_assay[i]][secondary_assay[i]] / assay[secondary_assay[i]][secondary_assay[i]]), 2) + pow((err_mass_Cd114_target / mass_Cd114_target), 2) + pow((err_mass_sec / mass_sec_targets[i]), 2)));")
        print("Scalefactor_error = sqrt(pow(" + str(Scalefactor) + ", 2) * (pow((" + str(assay_error[primary_assay][secondary_assay[i]]) + "/" + str(assay[primary_assay][secondary_assay[i]]) + "), 2) + pow((" + str(assay_error[secondary_assay[i]][secondary_assay[i]]) + "/" + str(assay[secondary_assay[i]][secondary_assay[i]]) + "), 2) + pow((" + str(err_mass_Cd114_target) + "/" + str(mass_Cd114_target) + "), 2) + pow((" + str(err_mass_sec) + "/" + str(mass_sec_targets[i]) + "), 2)))")
        print("Scalefactor uncertainty for " + str(secondary[i]) + " =", Scalefactor_error)
        ScalefactorforbinUncertainty = 1 + Scalefactor_error / Scalefactor
        print("Scalefactor for bin uncertainty =", ScalefactorforbinUncertainty, "%")
        print()

        # *** call sumw2()
        hprimary_sub_rebinned.Sumw2()
        hist3D_secondary_rebinned[i].Sumw2()

        hprim_con_n_Err = TH3D("hprim_con_n_Err_sub_reb_" + str(secondary[i]), "hprim_con_n_Err_sub_reb_" + str(secondary[i]), hprimary_sub_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_sub_rebinned.GetNbinsY(), 0, 20, hprimary_sub_rebinned.GetNbinsZ(), 0, 20)
        hprim_con_n_Err.Reset()
        hsec_con_n_Err_unsc = TH3D("hsec_con_n_Err_unsc_reb_" + str(secondary[i]), "hsec_con_n_Err_unsc_reb_" + str(secondary[i]), hprimary_sub_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_sub_rebinned.GetNbinsY(), 0, 20, hprimary_sub_rebinned.GetNbinsZ(), 0, 20)
        hsec_con_n_Err_unsc.Reset()
        hsec_con_n_Err_scaled = TH3D("hsec_con_n_Err_scaled_reb_" + str(secondary[i]), "hsec_con_n_Err_scaled_reb_" + str(secondary[i]), hprimary_sub_rebinned.GetNbinsX(), 0.005, 5e6, hprimary_sub_rebinned.GetNbinsY(), 0, 20, hprimary_sub_rebinned.GetNbinsZ(), 0, 20)
        hsec_con_n_Err_scaled.Reset()

        primbincontraw = 0
        primbinconterrorraw = 0
        secbincontraw = 0
        secbinconterrorraw = 0
        secbincontscaled = 0
        secbinconterrorscaled = 0
        secbinconterrorscaled_corr = 0
        prop_uncertainty = 0

        if secondary[i] != 208:
            for numofbinsx in range(hprimary_sub_rebinned.GetNbinsX()):
                for numofbinsy in range(hprimary_sub_rebinned.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub_rebinned.GetNbinsZ()):

                        primbincontraw = hprimary_sub_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprimary_sub_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincontraw = hist3D_secondary_rebinned[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorraw = hist3D_secondary_rebinned[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        hprim_con_n_Err.SetBinContent(numofbinsx, numofbinsy, numofbinsz, primbincontraw)
                        hprim_con_n_Err.SetBinError(numofbinsx, numofbinsy, numofbinsz, primbinconterrorraw)
                        hsec_con_n_Err_unsc.SetBinContent(numofbinsx, numofbinsy, numofbinsz, secbincontraw)
                        hsec_con_n_Err_unsc.SetBinError(numofbinsx, numofbinsy, numofbinsz, secbinconterrorraw)
                        #if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                        #    print("*bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincontraw, ", error raw =", primbinconterrorraw, ", %error =", (primbinconterrorraw / primbincontraw) * 100, ", error cal =", sqrt(primbincontraw), ", sec", secondary[i], "bincont =", secbincontraw, ", error raw =", secbinconterrorraw, ", error cal =", sqrt(secbincontraw))

            # Scale contaminant 3D by scalefactor
            hist3D_secondary_rebinned[i].Scale(Scalefactor)

            # Scale the uncertainties by the scalefactor uncertainty
            # print("**secondary is =", secondary[i])

            
            for numofbinsx in range(hprimary_sub_rebinned.GetNbinsX()):
                for numofbinsy in range(hprimary_sub_rebinned.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub_rebinned.GetNbinsZ()):
                        # Info before scaling
                        primbincontraw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincontraw = hsec_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorraw = hsec_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        # Info after scaling
                        secbincontscaled = hist3D_secondary_rebinned[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorscaled = hist3D_secondary_rebinned[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorscaled_corr = secbinconterrorscaled * ScalefactorforbinUncertainty

                        hsec_con_n_Err_scaled.SetBinContent(numofbinsx, numofbinsy, numofbinsz, secbincontscaled)
                        hsec_con_n_Err_scaled.SetBinError(numofbinsx, numofbinsy, numofbinsz, secbinconterrorscaled_corr)

                        hist3D_secondary_rebinned[i].SetBinContent(numofbinsx, numofbinsy, numofbinsz, secbincontscaled)
                        hist3D_secondary_rebinned[i].SetBinError(numofbinsx, numofbinsy, numofbinsz, secbinconterrorscaled_corr)

            for numofbinsx in range(hprimary_sub_rebinned.GetNbinsX()):
                for numofbinsy in range(hprimary_sub_rebinned.GetNbinsY()):
                    for numofbinsz in range(hprimary_sub_rebinned.GetNbinsZ()):
                        # To check if histogram info hasn't changed
                        primbincont = hprimary_sub_rebinned.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterr = hprimary_sub_rebinned.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincont = hist3D_secondary_rebinned[i].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterr = hist3D_secondary_rebinned[i].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        prop_uncer = sqrt(pow(primbinconterr, 2) + pow(secbinconterr, 2))

                        # Info before scaling
                        primbincontraw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        secbincontraw = hsec_con_n_Err_unsc.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorraw = hsec_con_n_Err_unsc.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        # Info after scaling
                        secbincontscaled = hsec_con_n_Err_scaled.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        secbinconterrorscaled_corr = hsec_con_n_Err_scaled.GetBinError(numofbinsx, numofbinsy, numofbinsz)

                        # Propagating uncertainty
                        prim_minus_sec = primbincontraw - secbincontscaled
                        prop_uncertainty = sqrt(pow(primbinconterrorraw, 2) + pow(secbinconterrorscaled_corr, 2))

                        error_scaling_sec = secbincontscaled * sqrt(
                            pow((secbinconterrorscaled_corr / ScalefactorforbinUncertainty / secbincontscaled), 2) +
                            pow((Scalefactor_error / Scalefactor), 2)
                        )
                        prop_uncert_total = sqrt(pow(primbinconterrorraw, 2) + pow(error_scaling_sec, 2))

                        if primbincontraw > 0 and secbincontraw > 0:
                            hprimary_sub_rebinned.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sec)
                            # hprimary_sub_rebinned.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncertainty)
                            hprimary_sub_rebinned.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                            hprimary_sub_rebinned.SetDrawOption("box")
        
                        if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            # Few lines to check scaling
                            # print("***check subtraction...")
                            print(f"***bin x,y,z = {numofbinsx},{numofbinsy},{numofbinsz}, prim bincont = {primbincontraw}, error raw = {primbinconterrorraw}, %error = {(primbinconterrorraw / primbincontraw) * 100}, error cal = {sqrt(primbincontraw)}, sec {secondary[i]}, bincont = {secbincontraw}, error = {secbinconterrorraw}, cal error = {sqrt(secbincontraw)}, scaled sec bincont = {secbincontscaled}, scaled sec error = {(secbinconterrorscaled_corr / ScalefactorforbinUncertainty)}, total scaling error (scalef err + bincont err) = {error_scaling_sec}, bincont of 114 af {secondary[i]} sub = {prim_minus_sec}, error (prop_uncert) = {prop_uncert_total}, %error = {(prop_uncert_total / prim_minus_sec) * 100}")
                            # To check to be sure hist info hasn't changed
                            # print("^^^bin xyz ", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont =", primbincont, ", error =", primbinconterr, ", sec =", secbincont, ", error =", secbinconterr, ", prop error =", prop_uncer)
        
        print()

        # If secondary is Pb, means Cd contaminants subtraction is done, send input to subtractpb.cpp to calculate scale factor for scaling
        if secondary[i] == 208:  # hist3D_secondary_rebinned hprimary_sub_rebinned
            print("*****secondary is =", secondary[i])
            hsecondary_Pb208_Au_rebinned = hist3D_secondary_rebinned[i].Clone("hsecondary_Pb208_Au_rebinned")

            # For each Esum range, get scale factor for each multiplicity, scale and subtract
            for barange in range(len(ba_low)):
                lowf = int(ba_low[barange])
                lowdiff = ba_low[barange] - lowf
                lows = 10 * lowdiff
                highf = int(ba_high[barange])
                highdiff = ba_high[barange] - highf
                highs = 10 * highdiff
                # print("***Ba low first =", lowf, ", Ba low second =", lows, ", Ba high first =", highf, ", Ba high second =", highs)
                vprimary_histsbbb_rebinned.append(hprimary_sub_rebinned.Clone(f"hprimary_subpb_bbb_rebinned_{lowf}pt{lows}_{highf}pt{highs}"))
                vsecondary_histsbbb_rebinned.append(hist3D_secondary_rebinned[i].Clone(f"hsecondary_Pb208_subpb_bbb_rebinned_{lowf}pt{lows}_{highf}pt{highs}"))

                hscalefactors = hist3D_secondary[i].Clone(f"hscalefactors_bbb_{lowf}pt{lows}_{highf}pt{highs}")
                hscalefactors.Reset()
                vscalefactors.append(hscalefactors)

                for mult in range(hprimary_sub_rebinned.GetNbinsZ()):
                    scaling_array = []
                    scaling_arrayE = []
                    subtractpb(vprimary_histsbbb_rebinned[barange], vsecondary_histsbbb_rebinned[barange], mult, mult+1, ba_low[barange], ba_high[barange], scaling_array, scaling_arrayE)
                    for k in range(len(scaling_array)):
                        if -10000000 < scaling_array[k] < 10000000:
                            for j in range(vsecondary_histsbbb_rebinned[barange].GetNbinsY()):
                                binconttemp = vsecondary_histsbbb_rebinned[barange].GetBinContent(k, j, mult+1)
                                binconttemp *= scaling_array[k]
                                binconttempError = vsecondary_histsbbb_rebinned[barange].GetBinError(k, j, mult+1)
                                binconttempError *= scaling_array[k]
                                error_scaling_sec = binconttemp * sqrt(pow((binconttempError/binconttemp), 2) + pow(scaling_arrayE[k], 2))

                                if binconttemp > 0:
                                    vsecondary_histsbbb_rebinned[barange].SetBinContent(k, j, mult+1, binconttemp)
                                    vsecondary_histsbbb_rebinned[barange].SetBinError(k, j, mult+1, error_scaling_sec)
                                    # set scale factors
                                    # vscalefactors[barange].SetBinContent(k, j, mult+1, scaling_array[k])

                                # checking a specific bin to see if the scaling is right; is the right bin being scaled with the correct scaling factor?
                                if barange == 0 and (mult+1) == 2 and k == 0 and j == 2:
                                    bincontprim = vprimary_histsbbb_rebinned[barange].GetBinContent(k, j, mult+1)
                                    binconcheck = hsecondary_Pb208_Au_rebinned.GetBinContent(k, j, mult+1)
                                    binconcheckscaled = vsecondary_histsbbb_rebinned[barange].GetBinContent(k, j, mult+1)
                                    print(f"******bin x,y,z = {k}, {j}, {mult+1}, prim bincon = {bincontprim}, error = {vprimary_histsbbb_rebinned[barange].GetBinError(k, j, mult+1)}, unscaled sec bincon = {binconcheck}, error = {hsecondary_Pb208_Au_rebinned.GetBinError(k, j, mult+1)}, scaled sec bincon = {binconcheckscaled}, error = {scaling_array[k]*hsecondary_Pb208_Au_rebinned.GetBinError(k, j, mult+1)}, scaling error = {error_scaling_sec}, scale factor = {scaling_array[k]}, scale factor error = {scaling_arrayE[k]}")
                
                vprimary_histsbbb_rebinned[barange].GetXaxis().SetRangeUser(0.005, 5e6)
                vprimary_histsbbb_rebinned[barange].GetYaxis().SetRangeUser(0., 20.)
                vprimary_histsbbb_rebinned[barange].GetZaxis().SetRangeUser(0., 20.)
                vsecondary_histsbbb_rebinned[barange].GetXaxis().SetRangeUser(0.005, 5e6)
                vsecondary_histsbbb_rebinned[barange].GetYaxis().SetRangeUser(0., 20.)
                vsecondary_histsbbb_rebinned[barange].GetZaxis().SetRangeUser(0., 20.)
                
                for numofbinsx in range(vprimary_histsbbb_rebinned[barange].GetNbinsX()):
                    for numofbinsy in range(vprimary_histsbbb_rebinned[barange].GetNbinsY()):
                        for numofbinsz in range(vprimary_histsbbb_rebinned[barange].GetNbinsZ()):
                            primbincont = vprimary_histsbbb_rebinned[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            primbinconterr = vprimary_histsbbb_rebinned[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)
                            secbincont = vsecondary_histsbbb_rebinned[barange].GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                            secbinconterr = vsecondary_histsbbb_rebinned[barange].GetBinError(numofbinsx, numofbinsy, numofbinsz)

                            prim_minus_sec = primbincont - secbincont
                            prop_uncert_total = math.sqrt(primbinconterr**2 + secbinconterr**2)

                            vprimary_histsbbb_rebinned[barange].SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sec)
                            vprimary_histsbbb_rebinned[barange].SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)

                            if primbincont > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                                print("%%%%******bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf sub (rebinned) =", primbincont, ", error =", primbinconterr, ", scaled", secondary[i], "Pb bincont =", secbincont, ", error =", secbinconterr, ", af sub, prim bincont (rebinned) =", prim_minus_sec, ", error =", prop_uncert_total)
                print()
                
    print()
    
    # ******************************Diagnostics for background subtractions*****************************
    #primary before and after Cd subtraction
    hprimary_beforesub = ROOT.TH3D()
    hprimary_afterCdsub = ROOT.TH3D()
    vhprim_allsubtracted = []
    vhsec_Pb208scaled = []
    hprimary_beforesub2D = ROOT.TH2D()
    hprimary_afterCdsub2D = ROOT.TH2D()
    hprimary2D_allsubtracted = ROOT.TH2D()
    hsecondary2D_Pb208scaled = ROOT.TH2D()
    multprojlow = 3.0
    multprojhigh = 7.0  # multprojlow = 2.0, multprojhigh = 5.0

    hprimary_beforesub = ROOT.TH3D(hprimary.GetName() + "_beforesub", hprimary.GetTitle() + "_beforesub", hprimary.GetNbinsX(), hprimary.GetXaxis().GetXmin(), hprimary.GetXaxis().GetXmax(), hprimary.GetNbinsY(), hprimary.GetYaxis().GetXmin(), hprimary.GetYaxis().GetXmax(), hprimary.GetNbinsZ(), hprimary.GetZaxis().GetXmin(), hprimary.GetZaxis().GetXmax())
    hprimary_beforesub.SetXTitle(hprimary.GetXaxis().GetTitle())
    hprimary_beforesub.SetYTitle(hprimary.GetYaxis().GetTitle())
    hprimary_beforesub.SetZTitle(hprimary.GetZaxis().GetTitle())
    hprimary_beforesub.GetXaxis().SetRangeUser(0.005, 5e6)
    hprimary_beforesub.GetYaxis().SetRangeUser(0., 20.)
    hprimary_beforesub.GetZaxis().SetRangeUser(0., 20.)
    hprimary_beforesub.GetZaxis().SetRangeUser(multprojlow, multprojlow)
    hprimary_beforesub2D = hprimary_beforesub.Project3D("yx_primunsub")
    hprimary_beforesub2D.SetNameTitle("hprimary_unsubtracted", "hprimary_unsubtracted")
    
    hprimary_afterCdsub = TH3D(hprimary_sub.GetName() + "_afterCdsub", hprimary_sub.GetTitle() + "_afterCdsub", hprimary_sub.GetNbinsX(), hprimary_sub.GetXaxis().GetXmin(), hprimary_sub.GetXaxis().GetXmax(), hprimary_sub.GetNbinsY(), hprimary_sub.GetYaxis().GetXmin(), hprimary_sub.GetYaxis().GetXmax(), hprimary_sub.GetNbinsZ(), hprimary_sub.GetZaxis().GetXmin(), hprimary_sub.GetZaxis().GetXmax())
    hprimary_afterCdsub.SetXTitle(hprimary_sub.GetXaxis().GetTitle())
    hprimary_afterCdsub.SetYTitle(hprimary_sub.GetYaxis().GetTitle())
    hprimary_afterCdsub.SetZTitle(hprimary_sub.GetZaxis().GetTitle())
    hprimary_afterCdsub.GetXaxis().SetRangeUser(0.005, 5e6)
    hprimary_afterCdsub.GetYaxis().SetRangeUser(0., 20.)
    hprimary_afterCdsub.GetZaxis().SetRangeUser(0., 20.)
    hprimary_afterCdsub.GetZaxis().SetRangeUser(multprojlow, multprojlow)
    hprimary_afterCdsub2D = hprimary_afterCdsub.Project3D("yx_primCdsub")
    hprimary_afterCdsub2D.SetNameTitle("hprimary_allCdsub", "hprimary_allCdsub")

    c10000 = TCanvas("c10000", "Diagnostics", 800, 600)
    c10000.cd()

    hprim3D_unclean = TH3D()
    hprim3D_Cdsub = TH3D()
    hprim3D_clean = TH3D()
    hprim2D_unclean = TH2D()
    hprim2D_Cdsub = TH2D()
    hprim2D_clean = TH2D()
    hprim1D_unclean = TH1D()
    hprim1D_Cdsub = TH1D()
    hprim1D_clean = TH1D()
    hprim1D_uncleanclone = TH1D()
    hprim1D_Cdsubclone = TH1D()
    hprim1D_cleanclone = TH1D()
    hsecondary3D = TH3D()
    hsecondary2D = TH2D()
    hsecondary1D = TH1D()

    vsecondaryhists = []
    vhprim_unclean = []
    vhprim_uncleanclone = []
    vhprim_Cdsub = []
    vhprim_Cdsubclone = []
    vhprim_clean = []
    vhprim_cleanclone = []
    vhprim_unclean_rebinned = []
    vhprim_unclean_rebinnedclone = []
    vhprim_Cdsub_rebinned = []
    vhprim_Cdsub_rebinnedclone = []
    vhprim_clean_rebinned = []
    vhprim_clean_rebinnedclone = []

    # Create the canvas
    canvas = TCanvas("subtraction_checks", "Subtraction Checks", 800, 600)
    canvas.Divide(2, 2)

    #chat gpt said "adjust canvas division according to your needs"
    
    vhprim_unclean.resize(Cd114_low.size());
    vhprim_Cdsub.resize(Cd114_low.size());
    vhprim_clean.resize(Cd114_low.size());
    vhprim_uncleanclone.resize(Cd114_low.size());
    vhprim_Cdsubclone.resize(Cd114_low.size());
    vhprim_cleanclone.resize(Cd114_low.size());
    vhprim_yield.resize(Cd114_low.size());

    vhprim_unclean_rebinned.resize(Cd114_low.size());
    vhprim_Cdsub_rebinned.resize(Cd114_low.size());
    vhprim_clean_rebinned.resize(Cd114_low.size());
    vhprim_unclean_rebinnedclone.resize(Cd114_low.size());
    vhprim_Cdsub_rebinnedclone.resize(Cd114_low.size());
    vhprim_clean_rebinnedclone.resize(Cd114_low.size());
    vhprim_yield_rebinned.resize(Cd114_low.size());

    for qvwin in range(len(Cd114_low)):
        vhprim_unclean[qvwin].resize(len(ba_low))
        vhprim_Cdsub[qvwin].resize(len(ba_low))
        vhprim_clean[qvwin].resize(len(ba_low))
        vhprim_uncleanclone[qvwin].resize(len(ba_low))
        vhprim_Cdsubclone[qvwin].resize(len(ba_low))
        vhprim_cleanclone[qvwin].resize(len(ba_low))
        vhprim_yield[qvwin].resize(len(ba_low))

        vhprim_unclean_rebinned[qvwin].resize(len(ba_low))
        vhprim_Cdsub_rebinned[qvwin].resize(len(ba_low))
        vhprim_clean_rebinned[qvwin].resize(len(ba_low))
        vhprim_unclean_rebinnedclone[qvwin].resize(len(ba_low))
        vhprim_Cdsub_rebinnedclone[qvwin].resize(len(ba_low))
        vhprim_clean_rebinnedclone[qvwin].resize(len(ba_low))
        vhprim_yield_rebinned[qvwin].resize(len(ba_low))

        for barange in range(len(ba_low)):
            vhprim_unclean[qvwin][barange].resize(len(vmultlow))
            vhprim_Cdsub[qvwin][barange].resize(len(vmultlow))
            vhprim_clean[qvwin][barange].resize(len(vmultlow))
            vhprim_uncleanclone[qvwin][barange].resize(len(vmultlow))
            vhprim_Cdsubclone[qvwin][barange].resize(len(vmultlow))
            vhprim_cleanclone[qvwin][barange].resize(len(vmultlow))
            vhprim_yield[qvwin][barange].resize(len(vmultlow))

            vhprim_unclean_rebinned[qvwin][barange].resize(len(vmultlow))
            vhprim_Cdsub_rebinned[qvwin][barange].resize(len(vmultlow))
            vhprim_clean_rebinned[qvwin][barange].resize(len(vmultlow))
            vhprim_unclean_rebinnedclone[qvwin][barange].resize(len(vmultlow))
            vhprim_Cdsub_rebinnedclone[qvwin][barange].resize(len(vmultlow))
            vhprim_clean_rebinnedclone[qvwin][barange].resize(len(vmultlow))
            vhprim_yield_rebinned[qvwin][barange].resize(len(vmultlow))
    c10000.cd()
    c10000.cd()

    # Make vector of canvas
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                vhprim_unclean[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_Cdsub[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_clean[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_uncleanclone[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_Cdsubclone[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_cleanclone[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_yield[qvwin][barange][vmult] = ROOT.TH1D()

                vhprim_unclean_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_Cdsub_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_clean_rebinned[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_unclean_rebinnedclone[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_Cdsub_rebinnedclone[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_clean_rebinnedclone[qvwin][barange][vmult] = ROOT.TH1D()
                vhprim_yield_rebinned[qvwin][barange][vmult] = ROOT.TH1D()

    c10000.cd()
    c10000.cd()

    # 2D vector of canvas
    vecprim_comp = []
    vecprim_comp.resize(len(Cd114_low), [None] * len(ba_low))

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            vecprim_comp[qvwin][barange] = ROOT.TCanvas(
                "cprim_comp_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV".format(
                    Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange]
                ),
                "cprim_comp_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV".format(
                    Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange]
                )
            )

    c10000.cd()
    c10000.cd()

    #single canvasses
    hcprim_raw = TCanvas("hcprim_raw", "Campare_raw_spectra_for_diff_qvalue_win_Ba_range_Mult_range")
    hcprim_Cdsub = TCanvas("hcprim_Cdsub", "Campare_Cdsub_spectra_for_diff_qvalue_win_Ba_range_Mult_range")
    hcprim_clean = TCanvas("hcprim_clean", "Campare_clean_spectra_for_diff_qvalue_win_Ba_range_Mult_range")
    hcprim_comp_clean_to_112 = TCanvas("hcprim_comp_clean_to_112", "Campare_clean_spectra_to_Cd112")
    hcprim_comp_clean_to_113 = TCanvas("hcprim_comp_clean_to_113", "Campare_clean_spectra_to_Cd113")
    hcprim_comp_clean_to_112_and_113 = TCanvas("hcprim_comp_clean_to_112_and_113", "Campare_clean_spectra_to_Cd112_and_Cd113")
    htemp_yield = TCanvas("htemp_yield", "htemp_yield")

    #compare unsubtracted, cd-subtracted and clean 1Ds and check yield shape to see where to end the cross section on the neutron axis  
    hprimraw_sum = hprimary_beforesub2D.ProjectionX("hprimraw_sum")
    hprimcdsub_sum = hprimary_beforesub2D.ProjectionX("hprimcdsub_sum")
    hprimclean_bbb = hprimary_beforesub2D.ProjectionX("hprimclean_bbb")

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                # unclean
                hprim3D_unclean = hist3D_primary.Clone(
                    "hprim_raw_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV_{:d}_{:d}_mult".format(
                        Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange],
                        vmultlow[vmult] - 1, vmulthigh[vmult] - 1
                    )
                )
                hprim3D_unclean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                hprim2D_unclean = hprim3D_unclean.Project3D(
                    "yx_{:d}_{:d}_{:d}_raw".format(qvwin, barange, vmult)
                )

                # Cdsub
                hprim3D_Cdsub = hprimary_sub.Clone(
                    "hprim_Cdsub_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV_{:d}_{:d}_mult".format(
                        Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange],
                        vmultlow[vmult] - 1, vmulthigh[vmult] - 1
                    )
                )
                hprim3D_Cdsub.GetZaxis().SetRangeUser(0.0, 20.0)
                hprim3D_Cdsub.GetXaxis().SetRangeUser(0.005, 5e6)
                hprim3D_Cdsub.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                hprim2D_Cdsub = hprim3D_Cdsub.Project3D(
                    "yx_{:d}_{:d}_{:d}_Cdsub".format(qvwin, barange, vmult)
                )
    
                # clean
                hprim3D_clean = vprimary_histsbbb[barange].Clone(
                    "hprim_clean_{:.0f}_{:.0f}_MeV_{:.0f}_{:.0f}_MeV_{:d}_{:d}_mult".format(
                        Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange],
                        vmultlow[vmult] - 1, vmulthigh[vmult] - 1
                    )
                )
                #if secondary.count(208):
                    #hprim3D_clean = vprimary_histsbbb[barange].Clone("hprim_clean_{}_{}_MeV_{}_{}_MeV_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                #else:
                    #hprim3D_clean = hprimary_sub.Clone("hprim_clean_Cdsub_{}_{}_MeV_{}_{}_MeV_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))

                hprim3D_clean.GetZaxis().SetRangeUser(0.0, 20.0)
                hprim3D_clean.GetXaxis().SetRangeUser(0.005, 5e6)
                hprim3D_clean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                hprim2D_clean = hprim3D_clean.Project3D(
                    "yx_{:d}_{:d}_{:d}_clean".format(qvwin, barange, vmult)
                )
                hprimraw_sum.Reset()
                hprimcdsub_sum.Reset()
                hprimclean_bbb.Reset()

                for i in range(hprimraw_sum.GetNbinsX()):
                    EsumAxisnew = hprim2D_unclean.GetYaxis()
                    EnAxisnew = hprim2D_unclean.GetXaxis()
                    bincentvalraw = hprim2D_unclean.GetXaxis().GetBinCenter(i)
                    bincentvalraw = bincentvalraw / 1e6
                    totalbincontraw = 0.
                    totalbinconterrorraw = 0.
                    totalbincontCdsub = 0.
                    totalbinconterrorCdsub = 0.
                    totalbincontclean = 0.
                    totalbinconterrorclean = 0.
                    esumwinlow = EsumAxisnew.FindBin(Cd114_low[qvwin] + bincentvalraw)
                    esumwinhigh = EsumAxisnew.FindBin(Cd114_high[qvwin] + bincentvalraw)

                    #if i % 100 == 0:
                        #print("******bincentvalraw =", i, ",", bincentvalraw * 1e6, ",", bincentvalraw, ", binlowedge =", EnAxisnew.GetBinLowEdge(i), ", binupedge =", EnAxisnew.GetBinUpEdge(i), ", qv low =", EsumAxisnew.FindBin(Cd114_low[qvwin]), ", qv high =", EsumAxisnew.FindBin(Cd114_high[qvwin]), ", qv + en low =", esumwinlow, ", qv + en high =", esumwinhigh)


                    for j in range(esumwinlow, esumwinhigh + 1):
                        totalbincontraw += hprim2D_unclean.GetBinContent(i, j)
                        totalbinconterrorraw += hprim2D_unclean.GetBinError(i, j)
                        
                        totalbincontCdsub += hprim2D_Cdsub.GetBinContent(i, j)
                        totalbinconterrorCdsub += hprim2D_Cdsub.GetBinError(i, j)

                        totalbincontclean += hprim2D_clean.GetBinContent(i, j)
                        totalbinconterrorclean += hprim2D_clean.GetBinError(i, j)

                    hprimraw_sum.SetBinContent(i, totalbincontraw)
                    hprimraw_sum.SetBinError(i, totalbinconterrorraw)

                    hprimcdsub_sum.SetBinContent(i, totalbincontCdsub)
                    hprimcdsub_sum.SetBinError(i, totalbinconterrorCdsub)

                    hprimclean_bbb.SetBinContent(i, totalbincontclean)
                    hprimclean_bbb.SetBinError(i, totalbinconterrorclean)
                #unclean
                hprim1D_unclean = hprimraw_sum.Clone(Form("hprimraww_%d_%d_%d" % (qvwin, barange, vmult)))
                hprim1D_unclean.SetNameTitle(Form("hprim_raw1D_%g_%g_MeV_%g_%g_MeV_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)), Form("hprim_raw1D_%g_%g_MeV_%g_%g_MeV_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)))
                hprim1D_uncleanclone = hprimraw_sum.Clone(Form("hprimrawwclone_%d_%d_%d" % (qvwin, barange, vmult)))
                hprim1D_uncleanclone.SetNameTitle(Form("hprim_raw1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)), Form("hprim_raw1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)))
                vhprim_unclean[qvwin][barange][vmult] = hprim1D_unclean
                vhprim_uncleanclone[qvwin][barange][vmult] = hprim1D_uncleanclone

                #Cdsub       
                hprim1D_Cdsub = hprimcdsub_sum.Clone(Form("hprimCdsubb_%d_%d_%d" % (qvwin, barange, vmult)))
                hprim1D_Cdsub.SetNameTitle(Form("hprim_Cdsub1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)), Form("hprim_Cdsub1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)))
                hprim1D_Cdsubclone = hprimcdsub_sum.Clone(Form("hprimCdsubbclone_%d_%d_%d" % (qvwin, barange, vmult)))
                hprim1D_Cdsubclone.SetNameTitle(Form("hprim_Cdsub1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)), Form("hprim_Cdsub1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)))
                vhprim_Cdsub[qvwin][barange][vmult] = hprim1D_Cdsub
                vhprim_Cdsubclone[qvwin][barange][vmult] = hprim1D_Cdsubclone

                #clean
                hprim1D_clean = hprimclean_bbb.Clone(Form("hprim1D_cleann_%d_%d_%d" % (qvwin, barange, vmult)))
                hprim1D_clean.SetNameTitle(Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)), Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)))
                hprim1D_cleanclone = hprimclean_bbb.Clone(Form("hprim1D_cleannclone_%d_%d_%d" % (qvwin, barange, vmult)))
                hprim1D_cleanclone.SetNameTitle(Form("hprim_clean1Dclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)), Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult" % (Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1)))
                vhprim_clean[qvwin][barange][vmult] = hprim1D_clean
                vhprim_cleanclone[qvwin][barange][vmult] = hprim1D_cleanclone
                vhprim_yield[qvwin][barange][vmult] = hprim1D_clean
    c10000.cd()

    #secondaries
    for i in range(len(hist3D_secondary)):
        for qvwin in range(len(Cd114_low)):
            for barange in range(len(ba_low)):
                for vmult in range(len(vmultlow)):
                    hsecondary3D = hist3D_secondary_orig[i].Clone(
                        "hsecondary3D%d_%g_%g_MeV_%g_%g_MeV_%d_%d_mult" % (
                            secondary[i], Cd114_low[qvwin], Cd114_high[qvwin],
                            ba_low[barange], ba_high[barange], vmultlow[vmult]-1,
                            vmulthigh[vmult]-1
                        )
                    )
                    hsecondary3D.GetZaxis().SetRangeUser(0.0, 20.0)
                    hsecondary3D.GetXaxis().SetRangeUser(0.005, 5e6)
                    hsecondary3D.GetZaxis().SetRangeUser(
                        vmultlow[vmult], vmulthigh[vmult]
                    )
                    hsecondary2D = hsecondary3D.Project3D("yx_%d" % secondary[i])
                    hsecondary1D = hsecondary2D.ProjectionX(
                        "hsecondary1D%d_%g_%g_MeV_%g_%g_MeV_%d_%d_mult" % (
                            secondary[i], Cd114_low[qvwin], Cd114_high[qvwin],
                            ba_low[barange], ba_high[barange], vmultlow[vmult]-1,
                            vmulthigh[vmult]-1
                        )
                    )
                    vsecondaryhists.append(hsecondary1D)
    c10000.cd()

    #compare unsubtracted for various qvalue windows, Ba ranges and multiplicities
    #unclean primary: compare for various qvalue windows, Ba ranges and multiplicities 
    colorval = 1
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if colorval == 5:
                    colorval += 1  # skip yellow
                vhprim_unclean[qvwin][barange][vmult].SetLineColor(colorval)
                vhprim_unclean[qvwin][barange][vmult].SetLineWidth(2)
                colorval += 1
    colorval = 1
    hcprim_raw.cd()
    gPad.SetLogx()
    gPad.SetLogy()

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if colorval == 1:
                    vhprim_unclean[qvwin][barange][vmult].Draw("hist")
                else:
                    vhprim_unclean[qvwin][barange][vmult].Draw("hist same")
                colorval += 1
    colorval = 1
    legend1 = TLegend(0.1, 0.7, 0.28, 0.9)

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if colorval == 5:
                    colorval += 1  # skip yellow
                legend1.AddEntry(vhprim_unclean[qvwin][barange][vmult], "vhprim_unclean_{}_{}_MeV_{}_{}_MeV_{}_{}_mult_{}".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1, colorval), "l")
                colorval += 1
    legend1.Draw()

    c10000.cd()
    c10000.cd()

    # Cd-subtracted primary: compare for various qvalue windows, Ba ranges, and multiplicities
    colorval = 1
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if colorval == 5:
                    colorval += 1  # skip yellow
                vhprim_Cdsub[qvwin][barange][vmult].SetLineColor(colorval)
                vhprim_Cdsub[qvwin][barange][vmult].SetLineWidth(2)
                colorval += 1
    colorval = 1
    hcprim_Cdsub.cd()
    gPad.SetLogx()
    gPad.SetLogy()

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if colorval == 1:
                    vhprim_Cdsub[qvwin][barange][vmult].Draw("hist")
                else:
                    vhprim_Cdsub[qvwin][barange][vmult].Draw("hist same")
                colorval += 1
    colorval = 1
    legend2 = TLegend(0.1, 0.7, 0.28, 0.9)

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if colorval == 5:
                    colorval += 1  # skip yellow
                legend2.AddEntry(vhprim_Cdsub[qvwin][barange][vmult], "vhprim_Cdsub_{}_{}_MeV_{}_{}_MeV_{}_{}_mult_{}".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult] - 1, vmulthigh[vmult] - 1, colorval), "l")
                colorval += 1
    legend2.Draw()

    c10000.cd()
    c10000.cd()

    # Clean primary: compare for various qvalue windows, Ba ranges and multiplicities *************
    colorval = 1
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if vmulthigh[vmult] == 7:
                    if colorval == 5:
                        colorval += 1  # skip yellow
                    vhprim_clean[qvwin][barange][vmult].SetLineColor(colorval)
                    vhprim_clean[qvwin][barange][vmult].SetLineWidth(2)
                    colorval += 1

    colorval = 1
    hcprim_clean.cd()
    gPad.SetLogx()
    gPad.SetLogy()

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if vmulthigh[vmult] == 7:
                    if colorval == 1:
                        vhprim_clean[qvwin][barange][vmult].Draw("hist")
                    else:
                        vhprim_clean[qvwin][barange][vmult].Draw("hist same")
                    colorval += 1

    colorval = 1
    legend3 = TLegend(0.1, 0.7, 0.28, 0.9)
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                if vmulthigh[vmult] == 7:
                    if colorval == 5:
                        colorval += 1  # skip yellow
                    legend3.AddEntry(vhprim_clean[qvwin][barange][vmult], Form("vhprim_clean_%g_%g_MeV_%g_%g_MeV_%d_%d_mult_%d", Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult] - 1, vmulthigh[vmult] - 1, colorval), "l")
                    colorval += 1

    legend3.Draw()

    c10000.cd()
    c10000.cd()

    # comparing raw, Cd-sub and clean primary for various qvalue windows, Ba ranges and multiplicities
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            vecprim_comp[qvwin][barange].cd()
            gPad.SetLogx()
            gPad.SetLogy()
            for vmult in range(len(vmultlow)):
                if vmulthigh[vmult] == 6:
                    vhprim_uncleanclone[qvwin][barange][vmult].SetLineColor(kCyan)
                    vhprim_Cdsubclone[qvwin][barange][vmult].SetLineColor(kViolet)
                    vhprim_cleanclone[qvwin][barange][vmult].SetLineColor(kGreen)
                if vmulthigh[vmult] == 7:
                    vhprim_uncleanclone[qvwin][barange][vmult].SetLineColor(kBlue)
                    vhprim_Cdsubclone[qvwin][barange][vmult].SetLineColor(kRed)
                    vhprim_cleanclone[qvwin][barange][vmult].SetLineColor(kBlack)
                vhprim_uncleanclone[qvwin][barange][vmult].SetLineWidth(2)
                vhprim_Cdsubclone[qvwin][barange][vmult].SetLineWidth(2)
                vhprim_cleanclone[qvwin][barange][vmult].SetLineWidth(2)
                vhprim_uncleanclone[qvwin][barange][vmult].Draw("hist")
                vhprim_Cdsubclone[qvwin][barange][vmult].Draw("hist same")
                vhprim_cleanclone[qvwin][barange][vmult].Draw("hist same")

    c10000.cd()
    c10000.cd()
    
    #choose temporal yield and compare to secondary to see how subtraction did
    print("names of histograms for identification ...")

    # get name of clean primaries
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                print(qvwin, ",", barange, ",", vmult, ", name of prim hist =", vhprim_clean[qvwin][barange][vmult].GetName())

    c10000.cd()
    c10000.cd()

    # all to 112
    legend5 = TLegend(0.1, 0.7, 0.28, 0.9)

    hcprim_comp_clean_to_112.cd()
    gPad.SetLogx()
    gPad.SetLogy()

    vhprim_unclean[yieldqval][yieldbarange][yieldmult].SetLineColor(ROOT.kBlue)
    vhprim_unclean[yieldqval][yieldbarange][yieldmult].SetLineWidth(2)
    vhprim_Cdsub[yieldqval][yieldbarange][yieldmult].SetLineColor(ROOT.kGreen)
    vhprim_Cdsub[yieldqval][yieldbarange][yieldmult].SetLineWidth(2)
    vhprim_clean[yieldqval][yieldbarange][yieldmult].SetLineColor(ROOT.kBlack)
    vhprim_clean[yieldqval][yieldbarange][yieldmult].SetLineWidth(2)
    vsecondaryhists[3].SetLineColor(ROOT.kRed)
    vsecondaryhists[3].SetLineWidth(2)

    vhprim_unclean[yieldqval][yieldbarange][yieldmult].Draw("hist")
    vhprim_Cdsub[yieldqval][yieldbarange][yieldmult].Draw("hist same")
    vhprim_clean[yieldqval][yieldbarange][yieldmult].Draw("hist same")
    vsecondaryhists[3].Draw("hist same")

    legend5 = TLegend(0.1, 0.7, 0.28, 0.9)
    legend5.AddEntry(vhprim_unclean[yieldqval][yieldbarange][yieldmult], "vhprim_unclean_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend5.AddEntry(vhprim_Cdsub[yieldqval][yieldbarange][yieldmult], "vhprim_Cdsub_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend5.AddEntry(vhprim_clean[yieldqval][yieldbarange][yieldmult], "vhprim_clean_temp_yield_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend5.AddEntry(vsecondaryhists[3], "Cd112_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend5.Draw()

    gPad.Modified()
    gPad.Update()

    c10000.cd()
    c10000.cd()
    
    # all to 113
    legend6 = TLegend(0.1, 0.7, 0.28, 0.9)

    hcprim_comp_clean_to_113.cd()
    gPad.SetLogx()
    gPad.SetLogy()

    vsecondaryhists[13].SetLineColor(ROOT.kCyan)
    vsecondaryhists[13].SetLineWidth(2)

    vhprim_unclean[yieldqval][yieldbarange][yieldmult].Draw("hist")
    vhprim_Cdsub[yieldqval][yieldbarange][yieldmult].Draw("hist same")
    vhprim_clean[yieldqval][yieldbarange][yieldmult].Draw("hist same")
    vsecondaryhists[13].Draw("hist same")

    legend6.AddEntry(vhprim_unclean[yieldqval][yieldbarange][yieldmult], "vhprim_unclean_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend6.AddEntry(vhprim_Cdsub[yieldqval][yieldbarange][yieldmult], "vhprim_Cdsub_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend6.AddEntry(vhprim_clean[yieldqval][yieldbarange][yieldmult], "vhprim_clean_temp_yield_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend6.AddEntry(vsecondaryhists[13], "Cd113_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend6.Draw()

    gPad.Modified()
    gPad.Update()

    c10000.cd()
    c10000.cd()

    # all to 112 and 113

    legend7 = TLegend(0.1, 0.7, 0.28, 0.9)

    hcprim_comp_clean_to_112_and_113.cd()
    gPad.SetLogx()
    gPad.SetLogy()


    vhprim_unclean[yieldqval][yieldbarange][yieldmult].Draw("hist")
    vhprim_Cdsub[yieldqval][yieldbarange][yieldmult].Draw("hist same")
    vhprim_clean[yieldqval][yieldbarange][yieldmult].Draw("hist same")
    vsecondaryhists[3].Draw("hist same")
    vsecondaryhists[13].Draw("hist same")


    legend7.AddEntry(vhprim_unclean[yieldqval][yieldbarange][yieldmult], "vhprim_unclean_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend7.AddEntry(vhprim_Cdsub[yieldqval][yieldbarange][yieldmult], "vhprim_Cdsub_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend7.AddEntry(vhprim_clean[yieldqval][yieldbarange][yieldmult], "vhprim_clean_temp_yield_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend7.AddEntry(vsecondaryhists[3], "Cd112_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend7.AddEntry(vsecondaryhists[13], "Cd113_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult", "l")
    legend7.Draw()


    c10000.cd()
    c10000.cd()

    #yield
    htemp_yield.cd()
    gPad.SetLogx()
    gPad.SetLogy()

    vhprim_clean[yieldqval][yieldbarange][yieldmult].Draw("hist")
    gPad.Update()

    c10000.cd()
    c10000.cd()

    # ***************Diagnostic plots for yield shape****************
    # Check quality of bin by bin multiplicity scaling and subtraction to see the multiplicities to include in final esum

    legend7a = TLegend(0.1, 0.7, 0.28, 0.9)

    for barange in range(len(ba_low)):
        hprimary_sub.GetXaxis().SetRangeUser(0.005, 5e6)
        hprimary_sub.GetYaxis().SetRangeUser(0., 20.)
        hprimary_sub.GetZaxis().SetRangeUser(0., 20.)
        vprimary_histsbbb[barange].GetXaxis().SetRangeUser(0.005, 5e6)
        vprimary_histsbbb[barange].GetYaxis().SetRangeUser(0., 20.)
        vprimary_histsbbb[barange].GetZaxis().SetRangeUser(0., 20.)
        vsecondary_histsbbb[barange].GetXaxis().SetRangeUser(0.005, 5e6)
        vsecondary_histsbbb[barange].GetYaxis().SetRangeUser(0., 20.)
        vsecondary_histsbbb[barange].GetZaxis().SetRangeUser(0., 20.)
        for mult in range(hprimary_sub.GetNbinsZ()):
            hprimary_sub.GetZaxis().SetRangeUser(mult, mult + 1)
            vprimary_histsbbb[barange].GetZaxis().SetRangeUser(mult, mult + 1)
            vsecondary_histsbbb[barange].GetZaxis().SetRangeUser(mult, mult + 1)
            for Engate in range(len(vEnlow)):
                if mult >= 2 and mult <= 7:
                    subdiagnostics[barange][mult][Engate].cd()
                    gPad.SetLogy()
                    hprimary_sub.GetXaxis().SetRangeUser(Enlowbin[Engate], Enhighbin[Engate])
                    vprimary_histsbbb[barange].GetXaxis().SetRangeUser(Enlowbin[Engate], Enhighbin[Engate])
                    vsecondary_histsbbb[barange].GetXaxis().SetRangeUser(Enlowbin[Engate], Enhighbin[Engate])

                    vprimbf[barange][mult][Engate] = hprimary_sub.Project3D(f"y_{barange}_{mult}_{Engate}")
                    vprimbf[barange][mult][Engate].SetNameTitle(f"hprimary_bf_{ba_low[barange]}_{ba_high[barange]}_MeV_{mult}_{mult+1}_{vEnlow[Engate]}_{vEnhigh[Engate]}", f"hprimary_bf_{ba_low[barange]}_{ba_high[barange]}_MeV_{mult}_{mult+1}_{vEnlow[Engate]}_{vEnhigh[Engate]}")

                    vprimaf[barange][mult][Engate] = vprimary_histsbbb[barange].Project3D(f"y_{barange}_{mult}_{Engate}")
                    vprimaf[barange][mult][Engate].SetNameTitle(f"hprimary_af_{ba_low[barange]}_{ba_high[barange]}_MeV_{mult}_{mult+1}_{vEnlow[Engate]}_{vEnhigh[Engate]}", f"hprimary_af_{ba_low[barange]}_{ba_high[barange]}_MeV_{mult}_{mult+1}_{vEnlow[Engate]}_{vEnhigh[Engate]}")

                    vpbscaled[barange][mult][Engate] = vsecondary_histsbbb[barange].Project3D(f"y_{barange}_{mult}_{Engate}")
                    vpbscaled[barange][mult][Engate].SetNameTitle(f"hpbscaled_{ba_low[barange]}_{ba_high[barange]}_MeV_{mult}_{mult+1}_{vEnlow[Engate]}_{vEnhigh[Engate]}", f"hpbscaled_{ba_low[barange]}_{ba_high[barange]}_MeV_{mult}_{mult+1}_{vEnlow[Engate]}_{vEnhigh[Engate]}")

                    vprimbf[barange][mult][Engate].SetLineColor(ROOT.kBlack)
                    vprimbf[barange][mult][Engate].SetLineWidth(2)
                    vprimaf[barange][mult][Engate].SetLineColor(ROOT.kBlue)
                    vprimaf[barange][mult][Engate].SetLineWidth(2)
                    vpbscaled[barange][mult][Engate].SetLineColor(ROOT.kGreen)
                    vpbscaled[barange][mult][Engate].SetLineWidth(2)
                    vpbscaled[barange][mult][Engate].SetTitle("; Esum [MeV]; Counts/100 keV")
                    vpbscaled[barange][mult][Engate].GetXaxis().CenterTitle(True)
                    vpbscaled[barange][mult][Engate].GetYaxis().CenterTitle(True)

                    #draw unsubtracted, yield and scaled Pb
                    vpbscaled[barange][mult][Engate].Draw("hist")
                    vprimbf[barange][mult][Engate].Draw("histsame")
                    vprimaf[barange][mult][Engate].Draw("histsame")
    
    c10000.cd()
    c10000.cd()

    #draw only yield
    lyn1 = ROOT.TLine(4.0, 0.0, 10.0, 0.0)
    lyn1.SetLineColor(ROOT.kRed)
    lyn1.SetLineWidth(2)

    for barange in range(len(ba_low)):
        for mult in range(hprimary_sub.GetNbinsZ()):
            for Engate in range(len(vEnlow)):
                yielddiagnostics[barange][mult][Engate].cd()
                vprimaf[barange][mult][Engate].GetXaxis().SetRangeUser(4, 10)
                vprimaf[barange][mult][Engate].Draw("hists")
                lyn1.Draw("same")
                yielddiagnostics[barange][mult][Engate].Update()

    c10000.cd()
    c10000.cd()

    #check the right bpd to use beyond 10 keV (checks done at 400 keV)
    print("\n\n")
    vrebinfactor = [1, 2, 4, 10, 20]
    binsperdec = [200, 100, 50, 20, 10]
    Energy1eV = 1.0
    Energy10eV = 10.0
    Energy100eV = 100.0
    Energy400keV = 400000.0
    Energy4eV = 4.0
    Energy8eV = 8.0
    Energy39eV = 39.0

    c10000.cd()
    c10000.cd()

    # check the Esum shape/peak for the chosen bpd at 400 keV 
    hprim3D_uncleanEsum = TH3D()
    hprim3D_CdsubEsum = TH3D()
    hprim3D_cleanEsum = TH3D()
    hsecondaryPb3Dunscaled = TH3D()
    hsecondaryPb3D = TH3D()

    hprim2D_uncleanEsum = TH2D()
    hprim2D_CdsubEsum = TH2D()
    hprim2D_cleanEsum = TH2D()
    hsecondaryPb2Dunscaled = TH2D()
    hsecondaryPb2D = TH2D()

    hprim1D_uncleanEsum = TH1D()
    hprim1D_CdsubEsum = TH1D()
    hprim1D_cleanEsum = TH1D()
    hsecondaryPb1Dunscaled = TH1D()
    hsecondaryPb1D = TH1D()
    hprim1D_uncleanEsummid = TH1D()
    hprim1D_CdsubEsummid = TH1D()
    hprim1D_cleanEsummid = TH1D()
    hsecondaryPb1Dunscaledmid = TH1D()
    hsecondaryPb1Dmid = TH1D()
    hprim1D_uncleanEsumhighlow = TH1D()
    hprim1D_CdsubEsumhighlow = TH1D()
    hprim1D_cleanEsumhighlow = TH1D()
    hsecondaryPb1Dunscaledhighlow = TH1D()
    hsecondaryPb1Dhighlow = TH1D()
    hprim1D_uncleanEsumlow = TH1D()
    hprim1D_CdsubEsumlow = TH1D()
    hprim1D_cleanEsumlow = TH1D()
    hsecondaryPb1Dunscaledlow = TH1D()
    hsecondaryPb1Dlow = TH1D()

    #vectors

    vhprim_uncleanEsum = []
    vhprim_CdsubEsum = []
    vhprim_cleanEsum = []
    vhsecPb_Esumunscaled = []
    vhsecPb_Esumscaled = []
    vhprim_uncleanEsummid = []
    vhprim_CdsubEsummid = []
    vhprim_cleanEsummid = []
    vhsecPb_Esumunscaledmid = []
    vhsecPb_Esumscaledmid = []
    vhprim_uncleanEsumhighlow = []
    vhprim_CdsubEsumhighlow = []
    vhprim_cleanEsumhighlow = []
    vhsecPb_Esumunscaledhighlow = []
    vhsecPb_Esumscaledhighlow = []
    vhprim_uncleanEsumlow = []
    vhprim_CdsubEsumlow = []
    vhprim_cleanEsumlow = []
    vhsecPb_Esumunscaledlow = []
    vhsecPb_Esumscaledlow = []

    vrebinfactor = [1, 2, 4, 10, 20]

    for _ in range(len(vrebinfactor)):
        vhprim_uncleanEsum.append([])
        vhprim_CdsubEsum.append([])
        vhprim_cleanEsum.append([])
        vhsecPb_Esumunscaled.append([])
        vhsecPb_Esumscaled.append([])
        vhprim_uncleanEsummid.append([])
        vhprim_CdsubEsummid.append([])
        vhprim_cleanEsummid.append([])
        vhsecPb_Esumunscaledmid.append([])
        vhsecPb_Esumscaledmid.append([])
        vhprim_uncleanEsumhighlow.append([])
        vhprim_CdsubEsumhighlow.append([])
        vhprim_cleanEsumhighlow.append([])
        vhsecPb_Esumunscaledhighlow.append([])
        vhsecPb_Esumscaledhighlow.append([])
        vhprim_uncleanEsumlow.append([])
        vhprim_CdsubEsumlow.append([])
        vhprim_cleanEsumlow.append([])
        vhsecPb_Esumunscaledlow.append([])
        vhsecPb_Esumscaledlow.append([])

    for qvwin in range(len(vrebinfactor)):
        vhprim_uncleanEsum[qvwin].resize(len(ba_low))
        vhprim_CdsubEsum[qvwin].resize(len(ba_low))
        vhprim_cleanEsum[qvwin].resize(len(ba_low))
        vhsecPb_Esumunscaled[qvwin].resize(len(ba_low))
        vhsecPb_Esumscaled[qvwin].resize(len(ba_low))
        vhprim_uncleanEsummid[qvwin].resize(len(ba_low))
        vhprim_CdsubEsummid[qvwin].resize(len(ba_low))
        vhprim_cleanEsummid[qvwin].resize(len(ba_low))
        vhsecPb_Esumunscaledmid[qvwin].resize(len(ba_low))
        vhsecPb_Esumscaledmid[qvwin].resize(len(ba_low))
        vhprim_uncleanEsumhighlow[qvwin].resize(len(ba_low))
        vhprim_CdsubEsumhighlow[qvwin].resize(len(ba_low))
        vhprim_cleanEsumhighlow[qvwin].resize(len(ba_low))
        vhsecPb_Esumunscaledhighlow[qvwin].resize(len(ba_low))
        vhsecPb_Esumscaledhighlow[qvwin].resize(len(ba_low))
        vhprim_uncleanEsumlow[qvwin].resize(len(ba_low))
        vhprim_CdsubEsumlow[qvwin].resize(len(ba_low))
        vhprim_cleanEsumlow[qvwin].resize(len(ba_low))
        vhsecPb_Esumunscaledlow[qvwin].resize(len(ba_low))
        vhsecPb_Esumscaledlow[qvwin].resize(len(ba_low))

        for barange in range(len(ba_low)):
            vhprim_uncleanEsum[qvwin][barange].resize(len(vmultlow))
            vhprim_CdsubEsum[qvwin][barange].resize(len(vmultlow))
            vhprim_cleanEsum[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumunscaled[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumscaled[qvwin][barange].resize(len(vmultlow))
            vhprim_uncleanEsummid[qvwin][barange].resize(len(vmultlow))
            vhprim_CdsubEsummid[qvwin][barange].resize(len(vmultlow))
            vhprim_cleanEsummid[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumunscaledmid[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumscaledmid[qvwin][barange].resize(len(vmultlow))
            vhprim_uncleanEsumhighlow[qvwin][barange].resize(len(vmultlow))
            vhprim_CdsubEsumhighlow[qvwin][barange].resize(len(vmultlow))
            vhprim_cleanEsumhighlow[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumunscaledhighlow[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumscaledhighlow[qvwin][barange].resize(len(vmultlow))
            vhprim_uncleanEsumlow[qvwin][barange].resize(len(vmultlow))
            vhprim_CdsubEsumlow[qvwin][barange].resize(len(vmultlow))
            vhprim_cleanEsumlow[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumunscaledlow[qvwin][barange].resize(len(vmultlow))
            vhsecPb_Esumscaledlow[qvwin][barange].resize(len(vmultlow))


    for qvwin in range(len(vrebinfactor)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                vhprim_uncleanEsum[qvwin][barange][vmult] = TH1D()
                vhprim_CdsubEsum[qvwin][barange][vmult] = TH1D()
                vhprim_cleanEsum[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumunscaled[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumscaled[qvwin][barange][vmult] = TH1D()
                vhprim_uncleanEsummid[qvwin][barange][vmult] = TH1D()
                vhprim_CdsubEsummid[qvwin][barange][vmult] = TH1D()
                vhprim_cleanEsummid[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumunscaledmid[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumscaledmid[qvwin][barange][vmult] = TH1D()
                vhprim_uncleanEsumhighlow[qvwin][barange][vmult] = TH1D()
                vhprim_CdsubEsumhighlow[qvwin][barange][vmult] = TH1D()
                vhprim_cleanEsumhighlow[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumscaledhighlow[qvwin][barange][vmult] = TH1D()
                vhprim_uncleanEsumlow[qvwin][barange][vmult] = TH1D()
                vhprim_CdsubEsumlow[qvwin][barange][vmult] = TH1D()
                vhprim_cleanEsumlow[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumunscaledlow[qvwin][barange][vmult] = TH1D()
                vhsecPb_Esumscaledlow[qvwin][barange][vmult] = TH1D()


    c10000.cd()
    c10000.cd()

    #canvas
    vecEsum_peak = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]
    vecEsum_peakhighmid = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]
    vecEsum_peakhighlow = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]
    vecEsum_peaklow = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]

    vecEsum_peak = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]
    vecEsum_peakhighmid = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]
    vecEsum_peakhighlow = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]
    vecEsum_peaklow = [[TCanvas() for _ in range(len(ba_low))] for _ in range(len(vrebinfactor))]

    for qvwin in range(len(vrebinfactor)):
        for barange in range(len(ba_low)):
            hist3D_primEsumshape = hist3D_primary.Clone("hist3D_primEsumshape")
            hist3D_primEsumshape.RebinX(vrebinfactor[qvwin])
            Enaxisss = hist3D_primEsumshape.GetXaxis()
            binat400keV = Enaxisss.FindBin(Energy400keV)
            binat39eV = Enaxisss.FindBin(Energy39eV)
            binat8eV = Enaxisss.FindBin(Energy8eV)
            binat4eV = Enaxisss.FindBin(Energy4eV)

            vecEsum_peak[qvwin][barange] = TCanvas(f"cvecEsum_peak_{binsperdec[qvwin]}_bpd_{Energy400keV}_eV_bin_{binat400keV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat400keV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat400keV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}", f"cvecEsum_peak_{Energy400keV}_eV_bin_{binat400keV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat400keV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat400keV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}")
            vecEsum_peakhighmid[qvwin][barange] = TCanvas(f"cvecEsum_peakmid_{binsperdec[qvwin]}_bpd_{Energy39eV}_eV_bin_{binat39eV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat39eV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat39eV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}", f"cvecEsum_peakmid_{Energy39eV}_eV_bin_{binat39eV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat39eV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat39eV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}")
            vecEsum_peakhighlow[qvwin][barange] = ROOT.TCanvas(f"cvecEsum_peakhighlow_{binsperdec[qvwin]}_bpd_{Energy8eV}_eV_bin_{binat8eV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat8eV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat8eV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}",f"cvecEsumlow_peaklow_{Energy8eV}_eV_bin_{binat8eV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat8eV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat4eV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}")
            vecEsum_peaklow[qvwin][barange] = ROOT.TCanvas(f"cvecEsum_peaklow_{binsperdec[qvwin]}_bpd_{Energy4eV}_eV_bin_{binat4eV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat4eV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat4eV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}",f"cvecEsumlow_peaklow_{Energy4eV}_eV_bin_{binat4eV}_{hist3D_primEsumshape.GetXaxis().GetBinLowEdge(binat4eV)}_{hist3D_primEsumshape.GetXaxis().GetBinUpEdge(binat4eV)}_eV_binwidth_{ba_low[barange]}_{ba_high[barange]}")


    c10000.cd()
    c10000.cd()

    #(a lot of stuff was commented out in tutu's code here)
    #(i left it out of this code)

    #rebinned diagnostics
    hprimraw_sum_rebinned = hprimary_rebinned.Project3D("x").Clone("hprimraw_sum_rebinned")
    hprimcdsub_sum_rebinned = hprimary_rebinned.Project3D("x").Clone("hprimcdsub_sum_rebinned")
    hprimclean_bbb_rebinned = hprimary_rebinned.Project3D("x").Clone("hprimclean_bbb_rebinned")

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                hprim3D_unclean = hprimary_rebinned.Clone(f"hprim_raw_rebinned_{Cd114_low[qvwin]}_{Cd114_high[qvwin]}_MeV_{ba_low[barange]}_{ba_high[barange]}_{vmultlow[vmult]-1}_{vmulthigh[vmult]-1}")
                hprim3D_unclean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                hprim2D_unclean = hprim3D_unclean.Project3D(f"yx_{qvwin}_{barange}_{vmult}_raw_rebinned")

                hprim3D_Cdsub = hprimary_sub_rebinned.Clone(f"hprim_Cdsub_rebinned_{Cd114_low[qvwin]}_{Cd114_high[qvwin]}_MeV_{ba_low[barange]}_{ba_high[barange]}_{vmultlow[vmult]-1}_{vmulthigh[vmult]-1}")
                hprim3D_Cdsub.GetZaxis().SetRangeUser(0.0, 20.0)
                hprim3D_Cdsub.GetXaxis().SetRangeUser(0.005, 5e6)
                hprim3D_Cdsub.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                hprim2D_Cdsub = hprim3D_Cdsub.Project3D(f"yx_{qvwin}_{barange}_{vmult}_Cdsub_rebinned")

                hprim3D_clean = vprimary_histsbbb_rebinned[barange].Clone(f"hprim_clean_rebinned_{Cd114_low[qvwin]}_{Cd114_high[qvwin]}_MeV_{ba_low[barange]}_{ba_high[barange]}_{vmultlow[vmult]-1}_{vmulthigh[vmult]-1}")
                hprim3D_clean.GetZaxis().SetRangeUser(0.0, 20.0)
                hprim3D_clean.GetXaxis().SetRangeUser(0.005, 5e6)
                hprim3D_clean.GetZaxis().SetRangeUser(vmultlow[vmult], vmulthigh[vmult])
                hprim2D_clean = hprim3D_clean.Project3D(f"yx_{qvwin}_{barange}_{vmult}_clean")
                hprimraw_sum_rebinned.Reset()
                hprimcdsub_sum_rebinned.Reset()
                hprimclean_bbb_rebinned.Reset()

                for i in range(hprimraw_sum_rebinned.GetNbinsX()):
                    EsumAxisnew = hprim2D_unclean.GetYaxis()
                    EnAxisnew = hprim2D_unclean.GetXaxis()
                    bincentvalraw = hprim2D_unclean.GetXaxis().GetBinCenter(i)
                    bincentvalraw /= 1e6
                    totalbincontraw = 0.
                    totalbinconterrorraw = 0.
                    totalbincontCdsub = 0.
                    totalbinconterrorCdsub = 0.
                    totalbincontclean = 0.
                    totalbinconterrorclean = 0.
                    esumwinlow = EsumAxisnew.FindBin(Cd114_low[qvwin] + bincentvalraw)
                    esumwinhigh = EsumAxisnew.FindBin(Cd114_high[qvwin] + bincentvalraw)
                
                    for j in range(esumwinlow, esumwinhigh + 1):
                        totalbincontraw += hprim2D_unclean.GetBinContent(i, j)
                        totalbinconterrorraw += hprim2D_unclean.GetBinError(i, j)

                        totalbincontCdsub += hprim2D_Cdsub.GetBinContent(i, j)
                        totalbinconterrorCdsub += hprim2D_Cdsub.GetBinError(i, j)

                        totalbincontclean += hprim2D_clean.GetBinContent(i, j)
                        totalbinconterrorclean += hprim2D_clean.GetBinError(i, j)
                    hprimraw_sum_rebinned.SetBinContent(i, totalbincontraw)
                    hprimraw_sum_rebinned.SetBinError(i, totalbinconterrorraw)

                    hprimcdsub_sum_rebinned.SetBinContent(i, totalbincontCdsub)
                    hprimcdsub_sum_rebinned.SetBinError(i, totalbinconterrorCdsub)

                    hprimclean_bbb_rebinned.SetBinContent(i, totalbincontclean)
                    hprimclean_bbb_rebinned.SetBinError(i, totalbinconterrorclean)
                
                #unclean
                hprim1D_unclean = hprimraw_sum_rebinned.Clone("hprimraww_rebinned_{}_{}_{}".format(qvwin, barange, vmult))
                hprim1D_unclean.SetNameTitle("hprim_raw1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_raw1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                hprim1D_uncleanclone = hprimraw_sum_rebinned.Clone("hprimrawwclone_rebinned_{}_{}_{}".format(qvwin, barange, vmult))
                hprim1D_uncleanclone.SetNameTitle("hprim_raw1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_raw1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                vhprim_unclean_rebinned[qvwin][barange][vmult] = hprim1D_unclean
                vhprim_unclean_rebinnedclone[qvwin][barange][vmult] = hprim1D_uncleanclone

                #Cdsub
                hprim1D_Cdsub = hprimcdsub_sum_rebinned.Clone("hprimCdsubb_rebinned_{}_{}_{}".format(qvwin, barange, vmult))
                hprim1D_Cdsub.SetNameTitle("hprim_Cdsub1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_Cdsub1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                hprim1D_Cdsubclone = hprimcdsub_sum_rebinned.Clone("hprimCdsubbclone_rebinned_{}_{}_{}".format(qvwin, barange, vmult))
                hprim1D_Cdsubclone.SetNameTitle("hprim_Cdsub1D_rebinnedclone_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_Cdsub1D_rebinnedclone_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                vhprim_Cdsub_rebinned[qvwin][barange][vmult] = hprim1D_Cdsub
                vhprim_Cdsub_rebinnedclone[qvwin][barange][vmult] = hprim1D_Cdsubclone

                #clean
                hprim1D_clean = hprimclean_bbb_rebinned.Clone("hprim1D_cleann_rebinned_{}_{}_{}".format(qvwin, barange, vmult))
                hprim1D_clean.SetNameTitle("hprim_clean1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_clean1D_rebinned_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                hprim1D_cleanclone = hprimclean_bbb_rebinned.Clone("hprim1D_cleannclone_rebinned_{}_{}_{}".format(qvwin, barange, vmult))
                hprim1D_cleanclone.SetNameTitle("hprim_clean1D_rebinnedclone_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1), "hprim_clean1D_rebinnedclone_{:.2f}_{:.2f}_MeV_q_val_{:.2f}_{:.2f}_MeV_Ba_range_{}_{}_mult".format(Cd114_low[qvwin], Cd114_high[qvwin], ba_low[barange], ba_high[barange], vmultlow[vmult]-1, vmulthigh[vmult]-1))
                vhprim_clean_rebinned[qvwin][barange][vmult] = hprim1D_clean
                vhprim_clean_rebinnedclone[qvwin][barange][vmult] = hprim1D_cleanclone
                vhprim_yield_rebinned[qvwin][barange][vmult] = hprim1D_clean

    # choose temporal yield and compare to secondary to see how subtraction did
    print("names of rebinned histograms for identification ...")
    # get name of clean primaries
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                print(qvwin, ",", barange, ",", vmult, ", name of prim hist =", vhprim_clean_rebinned[qvwin][barange][vmult].GetName())

    # yield rebinned
    htemp_yield_rebinned = TCanvas("htemp_yield_rebinned", "htemp_yield_rebinned")
    htemp_yield_rebinned.cd()
    gPad.SetLogx()
    gPad.SetLogy()
    vhprim_clean_rebinned[yieldqval][yieldbarange][yieldmult].Draw("hist")
    gPad.Update()

    c10000.cd()
    c10000.cd()

    print("\n^^^^^^^^^^^ yield =", yieldqval, "element of qval window vector,", yieldbarange, "element of Ba range vector, and", yieldmult, "element of mult vector")

    # pass 3D Pb208 histogram to norm_Au; currently not being used
    kappacopy, kappacopy_uncertainty, numofatomsCd114, numofatomsCd114uncertainty = norm_Au(hsecondary_Pb208_Au)

    # pass to main from norm_au
    kappa = kappacopy
    kappa_uncertainty = kappacopy_uncertainty
    numofatoms_Cd114 = numofatomsCd114
    numofatoms_Cd114uncertainty = numofatomsCd114uncertainty

    # qvalue windows for primary
    for qvwin in range(len(Cd114_low)):
        Cd114qvaluewinlow.append(Cd114_low[qvwin])
        Cd114qvaluewinhigh.append(Cd114_high[qvwin])

    # Barium integration window for scatter subtraction
    for barange in range(len(ba_low)):
        Bariumrangelow.append(ba_low[barange])
        Bariumrangehigh.append(ba_high[barange])

    # multiplicity cuts
    for vmult in range(len(vmultlow)):
        Multcutlow.append(vmultlow[vmult])
        Multcuthigh.append(vmulthigh[vmult])

    # if yield is good, make a copy clean vector to be passed to main
    # vhprim_yield, a 3D vector has been passed up
    histofrawprim1D = hprimary.Project3D("x")
    histofrawprim1D.SetNameTitle("histofrawprim1D", "histofrawprim1D")
    histofyield = vhprim_clean[yieldqval][yieldbarange][yieldmult].Clone("histofyield")

    # vhprim_yield_rebinned, a 3D vector has been passed up
    histofrawprim1D_rebinned = hprimary_rebinned.Project3D("x")
    histofrawprim1D_rebinned.SetNameTitle("histofrawprim1D_rebinned", "histofrawprim1D_rebinned")
    histofyield_rebinned = vhprim_clean_rebinned[yieldqval][yieldbarange][yieldmult].Clone("histofyield_rebinned")

    fileout.cd()

    # before and after Cd-sub
    hprimary_beforesub.Write()
    hprimary_beforesub2D.Write()
    hprimary_afterCdsub.Write()
    hprimary_afterCdsub2D.Write()

    # raw, cd-sub and yield spectra
    hcprim_raw.Write()     # raw
    hcprim_Cdsub.Write()   # Cd-sub
    hcprim_clean.Write()   # yield

    # compare chosen yield unsub, Cd-sub
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            vecprim_comp[qvwin][barange].Write()


    # compare chosen yield unsub, Cd-sub and sec
    hcprim_comp_clean_to_112.Write()
    hcprim_comp_clean_to_113.Write()
    hcprim_comp_clean_to_112_and_113.Write()
    htemp_yield.Write()

    # yield for the various q-value windows, Barium integration windows, and mult cuts
    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                vhprim_cleanclone[qvwin][barange][vmult].Write()


    # yield/peak shape at specific En ranges
    for barange in range(len(ba_low)):
        for mult in range(hprimary_sub.GetNbinsZ()):
            for Engate in range(len(vEnlow)):
                if mult >= 2 and mult <= 7:
                    subdiagnostics[barange][mult][Engate].Write()
    
    # yield/peak
    for barange in range(len(ba_low)):
        for mult in range(hprimary_sub.GetNbinsZ()):
            for Engate in range(len(vEnlow)):
                if mult >= 2 and mult <= 7:
                    yielddiagnostics[barange][mult][Engate].Write()

    # yield/peak shape after rebinning for high En
    for qvwin in range(len(vrebinfactor)):
        for barange in range(len(ba_low)):
            vecEsum_peak[qvwin][barange].Write()

    # yield/peak shape after rebinning for mid En
    for qvwin in range(len(vrebinfactor)):
        for barange in range(len(ba_low)):
            vecEsum_peakhighmid[qvwin][barange].Write()

    # yield/peak shape after rebinning for low En
    for qvwin in range(len(vrebinfactor)):
        for barange in range(len(ba_low)):
            vecEsum_peakhighlow[qvwin][barange].Write()

    # yield/peak shape after rebinning for low En
    for qvwin in range(len(vrebinfactor)):
        for barange in range(len(ba_low)):
            vecEsum_peaklow[qvwin][barange].Write()

    # rebinned histograms
    hprimary_rebinned.Write()
    hprimary_sub_rebinned.Write()
    histofrawprim1D_rebinned.Write()
    vhprim_clean_rebinned[yieldqval][yieldbarange][yieldmult].Write()
    htemp_yield_rebinned.Write()

    for qvwin in range(len(Cd114_low)):
        for barange in range(len(ba_low)):
            for vmult in range(len(vmultlow)):
                vhprim_yield_rebinned[qvwin][barange][vmult].Write()
                # vhprim_clean_rebinned[qvwin][barange][vmult].Write()

    fileout.Write()












