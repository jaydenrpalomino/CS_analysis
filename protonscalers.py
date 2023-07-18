import ROOT
from ROOT import TFile

def protonscalers(primaryisotope, subisotope):
    pathtofile = "/data2/lansce/analysis/stage0_root/"
    infile = ""
    
    
    startrun_prim = [108038, 108256, 108589]  # all 2018 data for Cd 114
    endrun_prim = [108121, 108473, 108771]  # all 2018 data for Cd 114

    startrun_sub3 = [108124]  # all 2018 data for Cd 113
    endrun_sub3 = [108178]  # all 2018 data for Cd 113

    startrun_sub2 = [108181]  # all 2018 data for Cd 112
    endrun_sub2 = [108253]  # all 2018 data for Cd 112

    startrun_sub1 = [116417, 116615]  # 2019 data for Cd 111
    endrun_sub1 = [116443, 116631]  # 2019 data for Cd 111

    startrun_sub0 = [116389, 116586]  # 2019 data for Cd 110
    endrun_sub0 = [116414, 116603]  # 2019 data for Cd 110

    #startrun_backgscat0 = [107992, 108476]  # all 2018 data for Pb 208
    #endrun_backgscat0 = [108026, 108560]  # all 2018 data for Pb 208

    primary_proton_scaler_total = 0
    primary_proton_scaler = 0
    subisotope_proton_scaler_total = 0
    subisotope_proton_scaler = 0
    #backgscat_proton_scaler = 0
    #backgscat_proton_scaler_total = 0
    


    ratio = 0.0

    count_threshold = 1000000



    for j in range(len(startrun_prim)):
        for i in range(startrun_prim[j], endrun_prim[j]+1):
            infile = pathtofile + "Stage0_Histograms_Run_" + str(i) + "_500ns_CW_0ns_CBT_0ns_DEBT.root"
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")
            primary_proton_scaler = hScaler.GetBinContent(6)
            if primary_proton_scaler >= count_threshold:
                primary_proton_scaler_total += primary_proton_scaler
            rootfiles.Close()

    for j in range(len(startrun_sub3)):
        for i in range(startrun_sub3[j], endrun_sub3[j]+1):
            infile = pathtofile + "Stage0_Histograms_Run_" + str(i) + "_500ns_CW_0ns_CBT_0ns_DEBT.root"
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")            
            subisotope_proton_scaler = hScaler.GetBinContent(6)
            if subisotope_proton_scaler >= count_threshold:
                subisotope_proton_scaler_total += subisotope_proton_scaler
            rootfiles.Close()

    for j in range(len(startrun_sub2)):
        for i in range(startrun_sub2[j], endrun_sub2[j]+1):
            infile = pathtofile + "Stage0_Histograms_Run_" + str(i) + "_500ns_CW_0ns_CBT_0ns_DEBT.root"
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")            
            subisotope_proton_scaler = hScaler.GetBinContent(6)
            if subisotope_proton_scaler >= count_threshold:
                subisotope_proton_scaler_total += subisotope_proton_scaler
            rootfiles.Close()

    for j in range(len(startrun_sub1)):
        for i in range(startrun_sub1[j], endrun_sub1[j]+1):
            infile = pathtofile + "Stage0_Histograms_Run_" + str(i) + "_500ns_CW_0ns_CBT_0ns_DEBT.root"
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")            
            subisotope_proton_scaler = hScaler.GetBinContent(6)
            if subisotope_proton_scaler >= count_threshold:
                subisotope_proton_scaler_total += subisotope_proton_scaler
            rootfiles.Close()

    for j in range(len(startrun_sub0)):
        for i in range(startrun_sub0[j], endrun_sub0[j]+1):
            infile = pathtofile + "Stage0_Histograms_Run_" + str(i) + "_500ns_CW_0ns_CBT_0ns_DEBT.root"
            rootfiles = TFile.Open(infile)
            hScaler = rootfiles.Get("Scalers")            
            subisotope_proton_scaler = hScaler.GetBinContent(6)
            if subisotope_proton_scaler >= count_threshold:
                subisotope_proton_scaler_total += subisotope_proton_scaler
            rootfiles.Close()

    #for j in range(len(startrun_backgscat0)):
        #for i in range(startrun_backgscat0[j], endrun_backgscat0[j]+1):
            #infile = pathtofile + "Stage0_Histograms_Run_" + str(i) + "_500ns_CW_0ns_CBT_0ns_DEBT.root"
            #rootfiles = TFile.Open(infile)
            #hScaler = rootfiles.Get("Scalers")            
            #subisotope_proton_scaler = hScaler.GetBinContent(6)
            #if backgscat_proton_scaler >= count_threshold:
             #   backgscat_proton_scaler_total += backgscat_proton_scaler
            #rootfiles.Close()

    ratio = float(primary_proton_scaler_total) / float(subisotope_proton_scaler_total)
    return ratio
            

            

