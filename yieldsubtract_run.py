# be sure to include all the header files
#this is just to help me understand what I am doing


import ROOT
import sys
from protonscalers import protonscalers
from yieldsubtract import yieldsubtract

def yieldsubtract_run():
    
    yieldsubt_fout = ROOT.TFile("/home/jr2514/Lansce Data Analysis/lansce_outputs/yieldsubt_out.root", "RECREATE")

    print("\n\n******************** READING IN HISTOGRAMS  *************************\n\n")

    # First argument given on command line is an integer for the Cadmium isotope we want to use as the primary analysis
    # All other arguments will be used for subtraction from the primary analysis isotope
    if len(sys.argv) < 4:
        print("Proper usage is:  filename elementsymbol primary# sub# sub#(in ascending order)  ...(at least 4 arguments required)")
        exit(-1)


    # Read in primary element symbol
    primaryelement = str(sys.argv[1])

    # Read in primary isotope number
    primaryisotope = int(sys.argv[2])


    # Vector for subordinate isotope numbers
    subisotope = []

    print("primary analysis nucleus =", primaryelement, primaryisotope)

    # Read in subordinate isotopes
    for i in range(3, len(sys.argv)):
        subisotope.append(int(sys.argv[i]))

    # Print out subordinate isotopes
    for i in range(len(subisotope)):
        print("secondary subordinate analysis of nucleus =", primaryelement, subisotope[i])



    # Histograms
    primhist = primaryelement + str(primaryisotope) + "_En_Etot_Mcl"
    primname = primaryelement + str(primaryisotope)
    primhist = ROOT.TH3D()


    subhist = []
    #subhistname = []
    subname=[]
    for i in range(len(subisotope)):
        subnaming = primaryelement + str(subisotope[i]) + "_En_Etot_Mcl"
        subhist.append(subnaming)
        #subhistname.append(subnaming)
        subnaming2 = primaryelement + str(subisotope[i])
        subname.append(subnaming2)

    for i in range(len(subhist)):
        subhist[i]= ROOT.TH3D()


    histofyield = ROOT.TH1D()
    histofyield_rebinned = ROOT.TH1D()
    histofrawprim1D = ROOT.TH1D()
    histofrawprim1D_rebinned = ROOT.TH1D()
    NeutronFlux_pereVfinal = ROOT.TH1D()
    NeutronFluxfinal = ROOT.TH1D()
    NeutronFlux_pereVfinal_rebinned = ROOT.TH1D()
    NeutronFluxfinal_rebinned = ROOT.TH1D()

    #  No idea how to do this. Look into. //3D vector of yield  
    #vector<vector<vector<TH1D*>>> vhprim_yield,vhprim_yield_rebinned;


    #naming files
    subfilepath = []
    for i in range(len(subisotope)):
        subfilenaming = primaryelement + str(subisotope[i]) + "_filepath"
        subfilepath.append(subfilenaming)
        #print(i, subfilenaming)

    primfilepath = primaryelement + str(primaryisotope) + "_filepath"


    #input filepath, when inputting the filepath, please realize the order of how each isotope was entered. to check, print(i,subfilenaming)
    primfilepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018_threshold_180keV.root"
    subfilepath[3] = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018_threshold_180keV.root"
    subfilepath[2] = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018_threshold_180keV.root"
    subfilepath[1] = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root"  # 10 ns CW
    subfilepath[0] = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root"  # 10 ns CW

    primary_file = ROOT.TFile(primfilepath)
    sub_file = []
    for i in range(len(subisotope)):
        sub_file_temp = ROOT.TFile(subfilepath[i])
        sub_file.append(sub_file_temp)


    # get primary 3d histogram
    hist3D_primary = primary_file.Get("En_Etot_Mcl")
    print("primary 3D histogram for", primname, "is loaded" )

    # get sub and background scattering isotope 3d histograms
    hist3D_subisotope = []
    for i in range(len(subisotope)):
        subhist[i] = sub_file[i].Get("En_Etot_Mcl")
        hist3D_subisotope.append(subhist[i])
        print("subordinate isotope 3D histogram for", subname[i], "is loaded" )
    


    print("Beginning Analysis")

    threshold_runs = []
    ratios = []

    #uses protonscalers()  function
    for i in range(len(subisotope)):
        ratios.append(protonscalers(primaryisotope, subisotope[i]))

    #subtraction
    yieldsubtract(hist3D_primary, hist3D_subisotope, primaryelement, primaryisotope, subisotope, ratios)

    yieldsubt_fout.Write()

if __name__ == "__main__":
    yieldsubtract_run()

