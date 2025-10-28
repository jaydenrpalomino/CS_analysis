########################################################
#   used for debugging why some contaminants 
#   are not being subtracted from primary
#   JRP
########################################################


import ROOT
import os

isotope_of_interest = 'Cd114'
yearofdata = '2019'


if isotope_of_interest == 'Cd110':
    E_low = 81 
    E_high = 96 
    protonscaler = 0.8858010654308496

if isotope_of_interest == 'Cd111':
    E_low = 20
    E_high = 40 
    protonscaler = 0.9592297455439841

if isotope_of_interest == 'Cd112':
    E_low = 60
    E_high = 70
    protonscaler = 0.32679691394044336

if isotope_of_interest == 'Cd113':
    E_low = 78
    E_high = 88
    protonscaler = 13.902626826085214

if isotope_of_interest == 'Cd114':
    protonscaler = 1.0
    E_low = 111
    E_high = 127

# Store results
run_resonance_data = []
runs = []
scalers = []
# Read run numbers from file
with open(f'../threshold_runs_{isotope_of_interest}_{yearofdata}.txt', 'r') as file:
    for line in file:
        value = line.split()
        runs.append(int(value[0])) 
        scalers.append(float(value[1]))


with open(f"runnum_analysis_{isotope_of_interest}_{yearofdata}.txt", "w") as file:
    file.write("runnum scaler max_value ratio\n")
    # Process each run
    for i in range(len(runs)):
        runnum = runs[i]
        scaler = scalers[i]
        filepath = f'/data2/lansce/jr2514/stage1_root/Stage1_Histograms_Run_{runnum}_10ns_CW_0ns_CBT_0ns_DEBT.root'

        rootfile = ROOT.TFile(filepath)
        hist = rootfile.Get("En_Etot_Mcl")
        hist_yx = hist.Project3D("yx")
        hist_yx_projx = hist_yx.ProjectionX("hist_yx_projx")

        highbin = hist_yx_projx.GetXaxis().FindBin(E_high)
        lowbin = hist_yx_projx.GetXaxis().FindBin(E_low)

        max_bin = lowbin
        max_value = hist_yx_projx.GetBinContent(lowbin)  # Use the correct histogram

        for bin in range(lowbin, highbin + 1):
            content = hist_yx_projx.GetBinContent(bin)  # Access projection histogram
            #print(bin, content)
            if content > max_value:
                max_value = content
                max_bin = bin

        resonance_maxbin = hist_yx_projx.GetXaxis().GetBinCenter(max_bin)

        if max_value != 0:
            print(int(runnum), scaler, max_value, scaler/max_value, file=file)
            run_resonance_data.append((int(runnum), scaler/max_value))
        else:
            print(int(runnum), scaler, max_value, max_value,file=file)
            run_resonance_data.append((int(runnum), max_value))

    # Append (runnum, resonance_maxbin) to list
    #run_resonance_data.append((int(runnum), resonance_maxbin))
    

# Determine the minimum and maximum run numbers to define the histogram range.
run_numbers = [run for run, _ in run_resonance_data]
min_run = min(run_numbers)
max_run = max(run_numbers)

# Create your TGraph (assuming run_resonance_data is already defined)
nPoints = len(run_resonance_data)
graph = ROOT.TGraph(nPoints)
#for i, (runnum, resonance_maxbin) in enumerate(run_resonance_data):
    #graph.SetPoint(i, runnum, resonance_maxbin)
#graph.SetTitle("Run Number vs. Resonance Max Bin;Run Number;Resonance Max Bin")
for i, (runnum, ratio) in enumerate(run_resonance_data):
    graph.SetPoint(i, runnum, ratio)

graph.SetTitle("Run number vs. proton scaler/max resonance height; Run number; proton scaler/max resonance height")
graph.SetLineStyle(0)
graph.SetMarkerStyle(20)
graph.SetMarkerColor(ROOT.kRed)

# Expand the tilde to your home directory
#output_path = os.path.expanduser(f"~/Lansce Data Analysis/lansce_analysis/runnum_vs_resonancemaxbin_{isotope_of_interest}_{yearofdata}.root")
output_path = os.path.expanduser(f"~/Lansce Data Analysis/lansce_analysis/analysis_tests/runnum_vs_scaler_over_resonancemaxheight_{isotope_of_interest}_{yearofdata}.root")
# Create a ROOT file and write the TGraph into it
output_file = ROOT.TFile(output_path, "RECREATE")
#graph.Write("runnum_vs_resonancemaxbin")
canvas = ROOT.TCanvas("runnum_vs_scaler_over_resonancemaxheight", "runnum_vs_scaler_over_resonancemaxheight", 800, 600)

graph.Draw("AP")
canvas.Write()
output_file.Close()

print(f"Graph saved to {output_path}")