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

def subtract3D(hist3D_primary, hist3D_subisitope, primaryisotope, subisotope, ratios, normfactors, histofyield, vhprim_yield, histofrawprim1D, histofyield_rebinned, vhprim_yield_rebinned, histofrawprim1D_rebinned, kappa, kappa_uncertainty, numofatoms_Cd114, numofatoms_Cd114uncertainty, Cd114qvaluewinlow, Cd114qvaluewinhigh, Bariumrangelow, Bariumrangehigh, Multcutlow, Multcuthigh):

    #output file path
    fileout = TFile("/data/lansce/analysis/yields/hCd114_all_jr2514.root", "RECREATE")
    
    #define histograms
    hprimary = TH3D()
    hprimary_subtract = TH3D()
    hsecondary_Pb208_Au = TH3D()
    hsecondary_Pb208_Au_rebinned = TH3D()
    hprimaryn = TH3D()
    hscalefactors = TH3D()
    hprimary_rebinned = TH3D()
    hprimary_subtract_rebinned = TH3D()
    hprimary_yx = TH2D()
    hprimary_subtract_yx = TH2D()
    hsubisotope_yx = TH2D()
    hprimary_yx_projx = TH1D()
    hprimary_yx_projy = TH1D()
    hprimary_subtract_yx_projx = TH1D()
    hprimary_subtract_yx_projy = TH1D()
    hsubisotope_yx_projx = TH1D()
    hsubisotope_yx_projy = TH1D()
    hsubisotope_112_yx_projx = TH1D()
    hsubisotope_113_yx_projx = TH1D()
    
    #define vectors
    vprimary_hists = []
    vsubisotope_hists = []
    vprimary_histsbbb = []
    hist3D_subisotope_orig = []
    vsubisotope_histsbbb = []
    vscalefactors = []

    subisitope2D = []
    subisotope1D_projx = []
    subisotope1D_projy = []
    vprimary_bfPb = []
    vprimary_afPb = []
    vpb_scaled = []

    c10000 = TCanvas() #for changing canvas paths
    
    #target props (in mg)
    mass_primary_target = 98.0 #Cd114
    err_mass_primary_target = 0.1
    err_mass_subisotope = 0.1
    mass_subisotope_targets = [95.7, 10.7, 16.3]
    
    #q value windows
    primary_low = [4.4, 4.4, 5.1, 5.1, 5.2]
    primary_high = [6.9, 7.2, 6.9, 7.2, 7.2]
    primarylowbin = []
    primaryhighbin = []
    
    #dont need barium stuff, so commenting out
    #Ba integration ranges
    #ba_low = [7.50, 7.50, 7.50]
    #ba_high = [8.50, 9.00, 9.50]
    
    #vector of multiplicities; mult range for diagnostic and yield determination (list is bin numbers: bin3 corresponds to multiplicity 2)
    vmultlow = [3, 3]
    vmulthigh = [6, 7]
    
    #yield params
    yieldqval = 3
    #yieldbarange = 2
    yieldmult = 1
    
    checkbins = [661, 756, 842, 910, 1160, 1515] #bin numbers at which scaling factors are checked
    vEnlow = [35.0, 56.098, 121.323, 461.0, 232.0, 537.0, 666.739] #1st & 4th non-res regions,2nd and 3rd on resonance 5th edge of big res, 6th small res
    vEnhigh = [45.0, 56.7471, 122.713, 490.0, 242.0, 574.0, 674.437]
    Enlowbin = []
    Enhighbin = []

    #get histogram to be subtracted; hprimary is to be used as a check of subtractions and subisitope hists
    lowenfactor = 1
    hprimary = hist3D_primary.Clone("hprimary")
    hprimary.RebinX(lowenfactor)
    hprimary_subtract = hist3D_primary.Clone("hprimary_subtract")
    hprimary_subtract.RebinX(lowenfactor)
    
    for i in range(len(subisotope)):
        hsubisotope3D_orig = hist3D_subisitope[i].Clone(f"hsec3D_orig_{i}")
        hsubisotope3D_orig.RebinX(lowenfactor)
        hist3D_subisotope_orig.append(hsubisotope3D_orig)
        
    #hist for axes setting
    #hprimaryn = (TH3D*)hist3D_primary->Clone("hprimarynn");   #set axis and vector sizes
    hprimaryn = hprimary.Clone("hprimarynn")
    EnAxis = hprimaryn.GetXaxis()
    EsumAxis = hprimaryn.GetYaxis()
    MultAxis = hprimaryn.GetZaxis()
    
    #primary window bins
    for qvwindow in range(len(primary_low)):
        primarylowbin.append(EsumAxis.FindBin(primary_low[qvwindow]))
        primaryhighbin.append(EsumAxis.FindBin(primary_high[qvwindow]))

    #En gates over which scatter subtraction is checked
    for Engate in range(len(vEnlow)):
        Enlowbin.append(EnAxis.FindBin(vEnlow[Engate]))
        Enhighbin.append(EnAxis.FindBin(vEnhigh[Engate]))
    

    
    print("\n")
    #Output file path
    #fileout = ROOT.TFile("/data/lansce/analysis/yields/hCd114_all.root", "RECREATE")
    print("\n******************** SUBTRACTING CONTAMINANTS TO GET YIELD *************************\n")
    
    #read assay info for Cd isotopes via assay.txt, not including Pb208 in the assay(jr2514)
    row = 7
    column = 7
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
                
    #assignment of assay lines to the input primary and subisotope isotopes
    #we will be accessing the relevant info with the assay[][] array via:
    #assay[primary_assay][subisotope_assay[i]]
    
    primary_assay = 0

    subisotope_assay = []
    for i in range(1, column):
        subisotope_assay.append(i)

    #mass of targets
    primary_targmass = 98.0 #Cd114

    subisotope_targmass = []
    for i in range(1,column): #range(1,column) because column 0 is occupied by primary
        subisomass = "subisotope" + str(i) + "_targmass"
        subisotope_targmass.append(subisomass)
        #subisotope depends on the column it is located in
                                  #column 0 -- Cd114 primary
    subisotope_targmass[0] = 10.7 #column 1 -- Cd113
    subisotope_targmass[1] = 95.7 #column 2 -- Cd112
    subisotope_targmass[2] = 95.8 #column 3 -- Cd111
    subisotope_targmass[3] = 96.4 #column 4 -- Cd110
    subisotope_targmass[4] = 0.0  #column 5 -- Cd108
    subisotope_targmass[5] = 0.0  #column 6 -- Cd106
    
 

    #if secondary[i] == 208:
        #secondary_mass.append(158.2)
            
    #Relative atomic masses of Cd isotopes: published by M. Wang, G. Audi, A.H. Wapstra, F.G. Kondev, M. MacCormick, X. Xu, and B. Pfeiffer in The AME2012 Atomic Mass Evaluation
    primary_molar_mass = 0.0
    secondary_molar_mass = []

    if primaryisotope == 114:
        primary_molar_mass = 113.90336509
    elif primaryisotope == 113:
        primary_molar_mass = 112.90440813
    elif primaryisotope == 112:
        primary_molar_mass = 111.90276287
    elif primaryisotope == 111:
        primary_molar_mass = 110.90418287
    elif primaryisotope == 110:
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
        print(f"ratio of proton scalers {primaryisotope}/{secondary[i]} = {ratios[i]}")

    # Normalize secondary isotopes to primary and subtract using calculated scale factor
    for i in range(len(ratios)):
        Scalefactor = 0.0
        print("check on scale factors:")
        print(f"primary = {primaryisotope}, primary_assay = {primary_assay}")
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
        hprimary_subtract.Sumw2()
        hist3D_secondary_orig[i].Sumw2()

        #*** check the errors before Cd scaling and subtractions
        output_file = open("output_file.txt", "w")
        output_file2 = open("output_file2.txt", "w")

        hprim_con_n_Err = ROOT.TH3D(f"hprim_con_n_Err_subtract_{secondary[i]}", f"hprim_con_n_Err_subtract_{secondary[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
        hprim_con_n_Err.Reset()
        hsec_con_n_Err_unsc = ROOT.TH3D(f"hsec_con_n_Err_unsc_{secondary[i]}", f"hsec_con_n_Err_unsc_{secondary[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
        hsec_con_n_Err_unsc.Reset()
        hsec_con_n_Err_scaled = ROOT.TH3D(f"hsec_con_n_Err_scaled_{secondary[i]}", f"hsec_con_n_Err_scaled_{secondary[i]}", hprimary_subtract.GetNbinsX(), 0.005, 5e6, hprimary_subtract.GetNbinsY(), 0, 20, hprimary_subtract.GetNbinsZ(), 0, 20)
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
            output_file = open(f"/data/lansce/analysis/yields/errortracking_before_{secondary[i]}Cd_subtract.txt", "w")
            output_file2 = open(f"/data/lansce/analysis/yields/errortracking_after_{secondary[i]}Cd_subtract.txt", "w")
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        primbincontraw = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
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
                        
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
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
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        # to check to be sure hist info hasn't changed
                        primbincont = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterr = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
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
                            hprimary_subtract.SetBinContent(numofbinsx, numofbinsy, numofbinsz, prim_minus_sec)
                            # hprimary_sub.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncertainty)
                            hprimary_subtract.SetBinError(numofbinsx, numofbinsy, numofbinsz, prop_uncert_total)
                            hprimary_subtract.SetDrawOption("box")
                            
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
            for numofbinsx in range(hprimary_subtract.GetNbinsX()):
                for numofbinsy in range(hprimary_subtract.GetNbinsY()):
                    for numofbinsz in range(hprimary_subtract.GetNbinsZ()):
                        # before scaling and subtraction
                        primbincontraw = hprim_con_n_Err.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterrorraw = hprim_con_n_Err.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        # after scaling and subtraction
                        primbincont = hprimary_subtract.GetBinContent(numofbinsx, numofbinsy, numofbinsz)
                        primbinconterr = hprimary_subtract.GetBinError(numofbinsx, numofbinsy, numofbinsz)
                        if primbincontraw > 0 and numofbinsx <= 0 and numofbinsy <= 3:
                            print("****bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", secondary[i], "sub =", primbincontraw, ", error =", primbinconterrorraw, ", error cal =", sqrt(primbincontraw), ", %error =", (primbinconterrorraw / primbincontraw) * 100, ", prim bincont af", secondary[i], "sub =", primbincont, ", error =", primbinconterr, ", error cal =", sqrt(primbincont), ", %error =", (primbinconterr / primbincont) * 100)
                        if primbincontraw > 0:
                            output_file2.write("bin x,y,z =", numofbinsx, ",", numofbinsy, ",", numofbinsz, ", prim bincont bf", secondary[i], "sub =", primbincontraw, ", error =", primbinconterrorraw, ", error cal =", sqrt(primbincontraw), ", %error =", (primbinconterrorraw / primbincontraw) * 100, ", prim bincont af", secondary[i], "sub =", primbincont, ", error =", primbinconterr, ", error cal =", sqrt(primbincont), ", %error =", (primbinconterr / primbincont) * 100)
                
        print()
        