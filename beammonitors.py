########################################################
#   beammonitors.py  
#   obtains you neutron flux information from the 6Li
#   BM data and 6Li ENDF data and the normalized   
#   (to 6Li) 235U BM data and 235U ENDF data. 
#   JRP
########################################################


import ROOT
import math
import yaml
import os
from array import array
from colorama import Fore, init

test = True
make_rebinned_histograms = False




def read_endf(filepath):
    energy = []
    cross_section = []
    with open(filepath, 'r') as f:
        lines = f.readlines()[6:]
        for line in lines:
            if "#" in line:
                break
            if "," in line:
                parts = line.strip().split(',')
            else:
                parts = line.strip().split()
            #print(parts[0], parts[1])
            energy.append(float(parts[0]))
            cross_section.append(float(parts[1]))
    return energy, cross_section

def beammonitors(yaml_file, primaryelement, primaryisotope):

    highenfactor = 20

    init(autoreset = True) # for coloring output
    
    #open yaml file as info[]
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    yearofdata = info['yearofdata']
    print(yearofdata)
    fileout_path = info[f'year{yearofdata}']['filepaths'][f'beammonitors_output_{primaryelement}{primaryisotope}']
    fout = ROOT.TFile(fileout_path, "RECREATE")

    # define canvases
    c_Li6_En_corr = ROOT.TCanvas("Li6_En_corr")
    c_U235_En_corr = ROOT.TCanvas("U235_En_corr")
    c_ENDF_Li6_n_tot = ROOT.TCanvas("ENDF_Li6_n_total")
    c_Li6_flux = ROOT.TCanvas("Li6_flux")
    c_ENDF_U235_n_totfission = ROOT.TCanvas("ENDF_U235_n_totalfission")
    c_U235_flux = ROOT.TCanvas("U235_flux")
    c_n_flux = ROOT.TCanvas("neutron_flux")
    c_T_n_flux = ROOT.TCanvas("tgraph_neutron_flux")
    c_n_flux_per_eV = ROOT.TCanvas("neutron_flux_per_eV")
    c_T_n_flux_per_eV = ROOT.TCanvas("tgraph_neutron_flux_per_eV")
    c_n_flux_rebinned = ROOT.TCanvas("neutron_flux_rebinned")
    c_n_flux_per_eV_rebinned = ROOT.TCanvas("neutron_flux_per_eV_rebinned")
    canvas = ROOT.TCanvas()

    print("\n********************STARTING BEAM MONITOR ANALYSIS*************************\n")

    # get summed histogram file
    primary_file = ROOT.TFile(info[f'year{yearofdata}']['filepaths'][f'sumfilepath_{primaryelement}{primaryisotope}'], "READ")
    print("primary summed file:", primary_file)
    
    # get and draw Li6 histogram
    Li6_En_corr = primary_file.Get("Li6_En_corr")
    Li6_En_corr.SetTitle("; Neutron Energy [eV]; Counts")
    Li6_En_corr.GetXaxis().CenterTitle(True)
    Li6_En_corr.GetYaxis().CenterTitle(True)
    Li6_En_corr.GetXaxis().SetRangeUser(0.3, 4000000.)
    c_Li6_En_corr.cd()
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    Li6_En_corr.RebinX(1)
    Li6_En_corr.Draw()


    # get and draw U235 histogram
    U235_En_corr = primary_file.Get("U235_En_corr")
    U235_En_corr.SetTitle("; Neutron Energy [eV]; Counts")
    U235_En_corr.GetXaxis().CenterTitle(True)
    U235_En_corr.GetYaxis().CenterTitle(True)
    U235_En_corr.GetXaxis().SetRangeUser(0.3, 4000000.)
    c_U235_En_corr.cd()
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    U235_En_corr.RebinX(1)
    U235_En_corr.Draw()


    # read Li6 ENDF file
    Li6_energy, Li6_cross_section = read_endf(info[f'year{yearofdata}']['filepaths']['Li6_ENDF'])
    
    # fill Li6 ENDF TGraph
    endf_Li6 = ROOT.TGraph()
    for i in range(len(Li6_energy)):
        endf_Li6.SetPoint(endf_Li6.GetN(), Li6_energy[i], Li6_cross_section[i])

    # draw Li6 ENDF TGraph
    c_ENDF_Li6_n_tot.cd()
    endf_Li6.SetLineColor(ROOT.kBlue)
    endf_Li6.SetLineWidth(2)
    endf_Li6.GetXaxis().SetLimits(0.3, 4000000.)
    endf_Li6.GetHistogram().SetMinimum(0.1)
    endf_Li6.GetHistogram().SetMaximum(1000.)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    endf_Li6.SetTitle("endf_Li6_nt; Neutron Energy [eV]; Cross Section [b]")
    endf_Li6.GetXaxis().CenterTitle(True)
    endf_Li6.GetYaxis().CenterTitle(True)
    endf_Li6.Draw("AL")


    # Compare Li6 ENDF data to experimental data
    Li6_bincenter = []
    Li6_expval_by_endfval = []
    Li6_expval_by_endfval_err = []
    Li6_bincont = []
    Li6_bincent = []
    Li6_expt_over_endf = []
    Li6_expt_over_endf_err = []

    for i in range(Li6_En_corr.GetNbinsX()):
        expval = Li6_En_corr.GetBinContent(i)
        expval_error = Li6_En_corr.GetBinError(i)
        Libincent = Li6_En_corr.GetXaxis().GetBinCenter(i)
        endfval = endf_Li6.Eval(Li6_En_corr.GetBinCenter(i))
        endfval_error = 0.0  # endf_Li6.GetErrorY(i) is not implemented; force to 0

        if endfval > 0 and expval != 0: # avoiding division by zero
            beamflux = expval / endfval # Y_BM / (sigma)_BM = Flux
            beamflux_error = beamflux * math.sqrt((expval_error / expval) ** 2) # beam flux error defined
        else:
            beamflux = 0
            beamflux_error = 0

        Li6_expval_by_endfval.append(beamflux)
        Li6_expval_by_endfval_err.append(beamflux_error)
        Li6_bincenter.append(Libincent)

        if 0.2 <= Libincent <= 5000:
            Li6_bincont.append(expval)
            Li6_bincent.append(Libincent)
            Li6_expt_over_endf.append(beamflux)
            Li6_expt_over_endf_err.append(beamflux_error)

    # fill Li6 flux TGraph
    flux_Li6 = ROOT.TGraph()
    for i in range(len(Li6_bincenter)):
        flux_Li6.SetPoint(flux_Li6.GetN(), Li6_bincenter[i], Li6_expval_by_endfval[i])

    # draw Li6 flux TGraph
    c_Li6_flux.cd()
    flux_Li6.SetLineColor(ROOT.kBlue)
    flux_Li6.SetLineWidth(2)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    flux_Li6.Draw("AL")

    # fill Li6 flux histogram
    hflux_Li6 = Li6_En_corr.Clone("hflux_Li6")
    hflux_Li6.Reset()
    for i in range(len(Li6_expval_by_endfval)): # list contains beamflux values
        hflux_Li6.Fill(Li6_bincenter[i], Li6_expval_by_endfval[i])


    # read U235 ENDF file
    U235_energy, U235_cross_section = read_endf(info[f'year{yearofdata}']['filepaths']['U235_ENDF'])

    # fill U235 ENDF TGraph
    endf_U235 = ROOT.TGraph()
    for i in range(len(U235_energy)):
        endf_U235.SetPoint(endf_U235.GetN(), U235_energy[i], U235_cross_section[i])

    # draw U235 ENDF TGraph
    c_ENDF_U235_n_totfission.cd()
    endf_U235.SetLineColor(ROOT.kBlue)
    endf_U235.SetLineWidth(2)
    endf_U235.GetXaxis().SetLimits(0.3, 4000000.)
    endf_U235.GetHistogram().SetMinimum(0.1)
    endf_U235.GetHistogram().SetMaximum(1000.)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    endf_U235.SetTitle("endf_U235_nf; Neutron Energy [eV]; Cross Section [b]")
    endf_U235.GetXaxis().CenterTitle(True)
    endf_U235.GetYaxis().CenterTitle(True)
    endf_U235.Draw("AL")


    # Compare U235 ENDF data to experimental data
    U235_bincenter = []
    U235_expval_by_endfval = []
    U235_expval_by_endfval_Error = []
    U235_bincont = []
    U235_bincent = []
    U235_expt_over_endf = []
    U235_expt_over_endf_Error = []

    for i in range(U235_En_corr.GetNbinsX()):
        expval = U235_En_corr.GetBinContent(i)
        expval_error = U235_En_corr.GetBinError(i)
        Ubincent = U235_En_corr.GetXaxis().GetBinCenter(i)
        endfval = endf_U235.Eval(U235_En_corr.GetBinCenter(i))
        endfval_error = 0.0

        if endfval > 0 and expval != 0:
            beamflux = expval / endfval
            beamflux_error = beamflux * math.sqrt((expval_error / expval) ** 2)
        else:
            beamflux = 0
            beamflux_error = 0

        U235_expval_by_endfval.append(beamflux)
        U235_expval_by_endfval_Error.append(beamflux_error)
        U235_bincenter.append(Ubincent)

        if 5000 <= Ubincent <= 1000000:
            U235_bincont.append(expval)
            U235_bincent.append(Ubincent)
            U235_expt_over_endf.append(beamflux)
            U235_expt_over_endf_Error.append(beamflux_error)

    # fill U235 flux TGraph
    flux_U235 = ROOT.TGraph()
    for i in range(len(U235_bincenter)):
        flux_U235.SetPoint(flux_U235.GetN(), U235_bincenter[i], U235_expval_by_endfval[i])

    # draw U235 flux TGraph
    c_U235_flux.cd()
    flux_U235.SetLineColor(ROOT.kBlue)
    flux_U235.SetLineWidth(2)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    flux_U235.Draw("AL")

    # fill U235 flux histogram
    hflux_U235 = U235_En_corr.Clone("hflux_U235")
    hflux_U235.Reset()
    for i in range(len(U235_expval_by_endfval)):
        hflux_U235.Fill(U235_bincenter[i], U235_expval_by_endfval[i])


    # Normalize U235 monitor to Li6 monitor between 3-5 keV 
          # Li6 BM used from 1-5 keV, U235 used from 3 keV to 1 MeV 
          # ==> need normalization from 3-5 keV                 
        
    # Calculate integrals between 3-5 keV 
    Energy3keV = 3000
    Energy5keV = 5000

    neutronfluxaxis = hflux_Li6.GetXaxis()
    Flux3keVbin = neutronfluxaxis.FindBin(Energy3keV)
    Flux5keVbin = neutronfluxaxis.FindBin(Energy5keV)
    print(f"Integrate from flux bin {Flux3keVbin} to bin {Flux5keVbin}")

    # to make sure they have same binning (they do)
    '''
    print("Bin width Li6:", hflux_Li6.GetXaxis().GetBinWidth(100))
    print("Bin width U235:", hflux_U235.GetXaxis().GetBinWidth(100))
    print("Li6 bin edges:", hflux_Li6.GetXaxis().GetXmin(), hflux_Li6.GetXaxis().GetXmax())
    print("U235 bin edges:", hflux_U235.GetXaxis().GetXmin(), hflux_U235.GetXaxis().GetXmax())
    '''
    integral_Li6flux = hflux_Li6.Integral(Flux3keVbin, Flux5keVbin)
    integral_U235flux = hflux_U235.Integral(Flux3keVbin, Flux5keVbin) 
    fluxnorm_U235_to_Li6 = integral_Li6flux / integral_U235flux if integral_U235flux != 0 else 0

    print(f"Integral of hflux_Li6 between 3keV and 5keV is = {integral_Li6flux}, "
          f"and that of hflux_U235 is = {integral_U235flux}, "
          f"norm factor is = {fluxnorm_U235_to_Li6}")


    # create neutron flux histogram and tgraph
    NeutronFlux = Li6_En_corr.Clone("NeutronFlux")
    NeutronFlux.GetXaxis().SetRangeUser(0.2, 1000000.)
    NeutronFlux.Reset()
    NeutronFlux.SetTitle("Neutron_Flux_per_barn")
    tgNeutronFlux = ROOT.TGraphErrors()

    # fill neutronflux hist and tgraph with Li6 flux data
    for i in range(len(Li6_expt_over_endf)):
        bin_idx = NeutronFlux.FindBin(Li6_bincent[i])
        NeutronFlux.SetBinContent(bin_idx, Li6_expt_over_endf[i])
        NeutronFlux.SetBinError(bin_idx, Li6_expt_over_endf_err[i])
        tgNeutronFlux.SetPoint(i, Li6_bincent[i], Li6_expt_over_endf[i])
        tgNeutronFlux.SetPointError(i, 0, Li6_expt_over_endf_err[i])

    # fill neutronflux hist and tgraph with normalized U235 flux data
    for i in range(len(U235_expt_over_endf)):
        idx = i + len(Li6_expt_over_endf)
        flux_val = U235_expt_over_endf[i] * fluxnorm_U235_to_Li6
        flux_err = U235_expt_over_endf_Error[i] * fluxnorm_U235_to_Li6
        bin_idx = NeutronFlux.FindBin(U235_bincent[i])
        NeutronFlux.SetBinContent(bin_idx, flux_val)
        NeutronFlux.SetBinError(bin_idx, flux_err)
        tgNeutronFlux.SetPoint(idx, U235_bincent[i], flux_val)
        tgNeutronFlux.SetPointError(idx, 0, flux_err)    

    # draw neutronflux histogram
    c_n_flux.cd()
    NeutronFlux.SetLineColor(ROOT.kBlue)
    NeutronFlux.SetLineWidth(2)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    NeutronFlux.Draw("hist")
    #print("^^^^^^^^^^^^bin 600 bincontent =", NeutronFlux.GetBinContent(600), ", error =", NeutronFlux.GetBinError(600))
    #print("***Li =", len(Li6_bincent), ", U =", len(U235_bincent), ", sum =", len(Li6_bincent) + len(U235_bincent))
    #print("&&&Energies: Li =", Li6_bincent[-1], ", U =", U235_bincent[0])

    canvas.cd()

    # draw neutronflux TGraph
    c_T_n_flux.cd()
    tgNeutronFlux.SetMarkerStyle(21)
    tgNeutronFlux.SetMarkerSize(0.5)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    tgNeutronFlux.GetXaxis().SetLimits(0.20, 1000000.)
    tgNeutronFlux.GetHistogram().SetMinimum(10.)
    tgNeutronFlux.GetHistogram().SetMaximum(2000.)
    tgNeutronFlux.Draw("AP")

    canvas.cd()

    # create and fill neutron flux per eV per barn histogram (hist of interest)
    NeutronFlux_per_eV = NeutronFlux.Clone("NeutronFlux_per_eV")
    NeutronFlux_per_eV.Reset()
    NeutronFlux_per_eV.SetTitle("Neutron_Flux_per_eV_per_barn")
    tgNeutronFlux_per_eV = ROOT.TGraph()

    for i in range(len(Li6_expt_over_endf)):
        bin_idx = NeutronFlux.FindBin(Li6_bincent[i])
        bin_width = NeutronFlux.GetXaxis().GetBinWidth(bin_idx)
        value = Li6_expt_over_endf[i] / bin_width
        NeutronFlux_per_eV.SetBinContent(bin_idx, value)
        tgNeutronFlux_per_eV.SetPoint(i, Li6_bincent[i], value)

    for i in range(len(U235_expt_over_endf)):
        idx = i + len(Li6_expt_over_endf)
        bin_idx = NeutronFlux.FindBin(U235_bincent[i])
        bin_width = NeutronFlux.GetXaxis().GetBinWidth(bin_idx)
        value = (U235_expt_over_endf[i] * fluxnorm_U235_to_Li6) / bin_width
        NeutronFlux_per_eV.SetBinContent(bin_idx, value)
        tgNeutronFlux_per_eV.SetPoint(idx, U235_bincent[i], value)

    NeutronFlux_per_eV.SetTitle("; Neutron Energy [eV]; Neutron Flux [counts/b/eV]")
    NeutronFlux_per_eV.GetXaxis().CenterTitle(True)
    NeutronFlux_per_eV.GetYaxis().CenterTitle(True)
    c_n_flux_per_eV.cd()
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    NeutronFlux_per_eV.Draw("hist")

    canvas.cd()

    c_T_n_flux_per_eV.cd()
    tgNeutronFlux_per_eV.SetMarkerStyle(21)
    tgNeutronFlux_per_eV.SetMarkerSize(0.5)
    tgNeutronFlux_per_eV.GetXaxis().SetLimits(1., 1000000.)
    tgNeutronFlux_per_eV.GetHistogram().SetMinimum(1.)
    tgNeutronFlux_per_eV.GetHistogram().SetMaximum(3000000.)
    ROOT.gPad.SetLogx()
    ROOT.gPad.SetLogy()
    tgNeutronFlux_per_eV.Draw("AP")
    tgNeutronFlux_per_eV.SetTitle("; Neutron Energy [eV]; Y_{BM}/#sigma_{BM} [counts/(b eV)]")
    tgNeutronFlux_per_eV.GetXaxis().CenterTitle(True)
    tgNeutronFlux_per_eV.GetYaxis().CenterTitle(True)




    if make_rebinned_histograms == True:
        #clone hists before rebinning
        NeutronFluxfinal = NeutronFlux.Clone("NeutronFluxfinal")
        NeutronFlux_per_eVfinal = NeutronFlux_per_eV.Clone("NeutronFlux_per_eVfinal")
        tgNeutronFluxfinal = tgNeutronFlux.Clone("tgNeutronFluxfinal")

        NeutronFluxfinal_rebinned = NeutronFlux.Clone("NeutronFluxfinal_rebinned")
        NeutronFluxfinal_rebinned.RebinX(highenfactor)
        c_n_flux_rebinned.cd()
        ROOT.gPad.SetLogx()
        ROOT.gPad.SetLogy()
        NeutronFluxfinal_rebinned.Draw("hist")

        canvas.cd()

        NeutronFluxfinal_rebinned.SetNameTitle("NeutronFluxfinal_rebinned", "NeutronFluxfinal_rebinned")
        NeutronFlux_per_eVfinal_rebinned = NeutronFlux_per_eV.Clone("NeutronFlux_per_eVfinal_rebinned")
        NeutronFlux_per_eVfinal_rebinned.RebinX(highenfactor)
        NeutronFlux_per_eVfinal_rebinned.SetNameTitle("NeutronFlux_per_eVfinal_rebinned", "NeutronFlux_per_eVfinal_rebinned")
        c_n_flux_per_eV_rebinned.cd()
        ROOT.gPad.SetLogx()
        ROOT.gPad.SetLogy()
        NeutronFlux_per_eVfinal_rebinned.Draw("hist")

    fout.cd()
    U235_En_corr.Write("U235_En_corr")
    Li6_En_corr.Write("Li6_En_corr")
    c_Li6_En_corr.Write()
    c_U235_En_corr.Write()
    c_ENDF_Li6_n_tot.Write()
    c_Li6_flux.Write()
    hflux_Li6.Write()
    c_ENDF_U235_n_totfission.Write()
    c_U235_flux.Write()
    hflux_U235.Write()
    NeutronFlux.Write()
    c_n_flux.Write()
    c_T_n_flux.Write()
    NeutronFlux_per_eV.Write()
    c_n_flux_per_eV.Write()
    c_T_n_flux_per_eV.Write()
    if make_rebinned_histograms == True:
        NeutronFluxfinal_rebinned.Write()
        c_n_flux_rebinned.Write()
        NeutronFlux_per_eVfinal_rebinned.Write()
        c_n_flux_per_eV_rebinned.Write()
    fout.Write()