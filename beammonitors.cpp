#include "beammonitors.h"
#include <sstream>
using namespace std;


TCanvas *c2 = new TCanvas("Li6_En_Correctedd");
TCanvas *c3 = new TCanvas("U235_En_Correctedd");
TCanvas *c4 = new TCanvas("ENDF_Li6_n_total");
TCanvas *c5 = new TCanvas("Li6_flux");
TCanvas *c6 = new TCanvas("ENDF_U235_n_totalfission");
TCanvas *c7 = new TCanvas("U235_flux");
TCanvas *c8 = new TCanvas("Neutron_flux");
TCanvas *c8a = new TCanvas("tgraph_Neutron_flux");
TCanvas *c9 = new TCanvas("Neutron_flux_per_eV");
TCanvas *c9a = new TCanvas("tgraph_Neutron_flux_per_eV");
TCanvas *c10 = new TCanvas("Neutron_flux_rebinned");
TCanvas *c11 = new TCanvas("Neutron_flux_per_eV_rebinned");

TCanvas *c10000 = new TCanvas();

void beammonitors(int primary,TH1D* &NeutronFluxfinal, TH1D* &NeutronFlux_pereVfinal, TGraphErrors* &tgNeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal_rebinned,TH1D* &NeutronFluxfinal_rebinned){
  
  //output file
  TFile *fout = new TFile("/data/lansce/analysis/yields/flux_new.root","RECREATE");

  cout << endl << "********************STARTING BEAM MONITOR ANALYSIS*************************" << endl << endl;

  //*************************************read in expt data**********************************
  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018.root";
    string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018.root";
    string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018.root";
    string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  
    string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  
    string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_all_2018.root";*/

  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
    string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
    string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
    string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  //10 ns CW
    string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  //10 ns CW
    string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";*/

  string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018_threshold_180keV.root";
  string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018_threshold_180keV.root";
  string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018_threshold_180keV.root";
  string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  //10 ns CW
  string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  //10 ns CW
  string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_all_2018_threshold_180keV.root";

  Int_t lowenfactor2 = 1, highenfactor2 = 20; 
  
  //assigning pramary isotope
  TFile *primary_file;
  if(primary == 114){
    primary_file = new TFile(Cd114_filepath.c_str());
  }else if(primary == 113){
    primary_file = new TFile(Cd113_filepath.c_str());
  }else if(primary == 112){
    primary_file = new TFile(Cd112_filepath.c_str());
  }else if(primary == 111){
    primary_file = new TFile(Cd111_filepath.c_str());
  }else if(primary == 110){
    primary_file = new TFile(Cd110_filepath.c_str());
  }
  
  //select Li6_En_Corrected
  TH1D* Li6_En_Corrected = (TH1D*)primary_file->Get("Li6_En_corr");
  c2->cd();
  Li6_En_Corrected->SetTitle("; Neutron Energy [eV]; Counts");
  Li6_En_Corrected->GetXaxis()->CenterTitle(true);
  Li6_En_Corrected->GetYaxis()->CenterTitle(true);
  Li6_En_Corrected->GetXaxis()->SetRangeUser(0.3,4000000.);
  gPad->SetLogx();
  gPad->SetLogy();
  //rebin
  Li6_En_Corrected->RebinX(lowenfactor2);
  Li6_En_Corrected->Draw();

  //select U235_En_Corrected
  TH1D* U235_En_Corrected = (TH1D*)primary_file->Get("U235_En_corr");
  c3->cd();
  U235_En_Corrected->SetTitle("; Neutron Energy [eV]; Counts");
  U235_En_Corrected->GetXaxis()->CenterTitle(true);
  U235_En_Corrected->GetYaxis()->CenterTitle(true);
  U235_En_Corrected->GetXaxis()->SetRangeUser(0.3,4000000.);
  gPad->SetLogx();
  gPad->SetLogy();
  //rebin
  U235_En_Corrected->RebinX(lowenfactor2);
  U235_En_Corrected->Draw();
  

  //read in Li6 endf data from a text file
  vector<double> Li6_na_Energy;
  vector<double> Li6_na_CS;
  //vector of CS uncertainty
  string line; 
  ifstream text6Li("/home/kta38/lansce/Analysis/ENDF_Li6_nt.txt");
  if(text6Li.is_open()){
    int linecount = 0;
    while (getline(text6Li,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 6){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Li6_na_Energy.push_back(atof(temp_e1.c_str()));
	  Li6_na_CS.push_back(atof(temp_cs1.c_str()));
 	}
      }
    }
  }    
  //fill TGraph one point at a time
  TGraph *endf_Li6 = new TGraph();
  for(int i = 0; i < Li6_na_Energy.size(); i++){
    endf_Li6->SetPoint(endf_Li6->GetN(),Li6_na_Energy.at(i),Li6_na_CS.at(i));
  }
  c4->cd();
  endf_Li6->SetLineColor(kBlue); 
  endf_Li6->SetLineWidth(2);
  endf_Li6->GetXaxis()->SetLimits(0.3,4000000.);
  endf_Li6->GetHistogram()->SetMinimum(0.1);
  endf_Li6->GetHistogram()->SetMaximum(1000.);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Li6->Draw();
  endf_Li6->SetTitle("endf_Li6_nt; Neutron Energy [eV]; Cross Section [b]");
  endf_Li6->GetXaxis()->CenterTitle(true);
  endf_Li6->GetYaxis()->CenterTitle(true);

  //comparing endf data to expt data
  Double_t Libincent = 0.0;
  vector<double> Li6_bincenter,Li6_expval_by_endfval,Li6_expval_by_endfval_Error,Li_bincont,Li_bincent,Li_expt_over_endf,Li_expt_over_endf_Error;
  
  for(int i = 0; i < Li6_En_Corrected->GetNbinsX(); i++){
    Double_t expval = Li6_En_Corrected->GetBinContent(i);
    Double_t expval_error =  Li6_En_Corrected->GetBinError(i);           //error on expt data
    Libincent = Li6_En_Corrected->GetXaxis()->GetBinCenter(i);
    Double_t endfval = endf_Li6->Eval(Li6_En_Corrected->GetBinCenter(i));
    Double_t endfval_error = endf_Li6->GetErrorY(i);                     //error on endf data
    endfval_error = 0.0;                                                 //set endf error to zero for now
    Double_t beamflux = expval/endfval; 
    Double_t beamflux_error = beamflux * sqrt(pow((expval_error/expval),2) + pow((endfval_error/endfval),2));
    //cout <<"%%%%%%%%%% "<< i << ", Li6 bincont expt = " << expval << ", error = " << expval_error << ", endf bincont = " << endfval << ", endf error = " << endfval_error << ", flux = " << beamflux << ", error = " << beamflux_error << endl;    
    Li6_expval_by_endfval.push_back(beamflux);
    Li6_expval_by_endfval_Error.push_back(beamflux_error);
    Li6_bincenter.push_back(Libincent);
    
    if(Libincent >= 0.2 && Libincent <= 5000){
      Li_bincont.push_back(expval);
      Li_bincent.push_back(Libincent);
      Li_expt_over_endf.push_back(beamflux);
      Li_expt_over_endf_Error.push_back(beamflux_error);
    }
  }
  //Li flux as a TGraph
  TGraph *flux_Li6 = new TGraph();
  for(int i = 0; i < Li6_bincenter.size(); i++){
    flux_Li6->SetPoint(flux_Li6->GetN(),Li6_bincenter.at(i),Li6_expval_by_endfval.at(i));
  }
  c5->cd();
  flux_Li6->SetLineColor(kBlue);
  flux_Li6->SetLineWidth(2);  
  gPad->SetLogx();
  gPad->SetLogy();
  flux_Li6->Draw();

  //Li flux as a histogram
  TH1D *hflux_Li6 = (TH1D*)Li6_En_Corrected->Clone("hflux_Li6");
  hflux_Li6->Reset();
  for(int i = 0; i < Li6_expval_by_endfval.size(); i++){
    hflux_Li6->Fill(Li6_bincenter[i],Li6_expval_by_endfval[i]);
  }


  //read in U235 endf data from a text file
  vector<double> U235_na_Energy;
  vector<double> U235_na_CS;
  string line1;
  ifstream textU235("/home/kta38/lansce/Analysis/ENDF_U235_nf.txt"); //n_totalfission
  if(textU235.is_open()){
    int linecount = 0;
    while (getline(textU235,line1)){
      if(strcmp(line1.c_str(),"#END")!=0){   //if end was somewhere in the data
	linecount++;
	if(linecount > 6){       //skipping descriptions
	  stringstream iss(line1);
	  string temp1_e1;
	  string temp1_cs1;
	  iss >> temp1_e1;
	  iss >> temp1_cs1;
	  U235_na_Energy.push_back(atof(temp1_e1.c_str()));
	  U235_na_CS.push_back(atof(temp1_cs1.c_str()));
	}
      }
    }
  }  
  //fill TGraph one point at a time 
  TGraph *endf_U235 = new TGraph();
  for(int i = 0; i < U235_na_Energy.size(); i++){
    endf_U235->SetPoint(endf_U235->GetN(),U235_na_Energy.at(i),U235_na_CS.at(i));
  }
  c6->cd();
  endf_U235->SetLineColor(kBlue); 
  endf_U235->SetLineWidth(2);
  endf_U235->GetXaxis()->SetLimits(0.3,4000000.);
  endf_U235->GetHistogram()->SetMinimum(0.1);
  endf_U235->GetHistogram()->SetMaximum(1000.);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_U235->Draw();           
  endf_U235->SetTitle("endf_U235_nf; Neutron Energy [eV]; Cross Section [b]");
  endf_U235->GetXaxis()->CenterTitle(true);
  endf_U235->GetYaxis()->CenterTitle(true);
  
  //comparing endf data to expt data
  Double_t Ubincent = 0.0;
  vector<Double_t> U235_bincenter,U235_expval_by_endfval,U235_expval_by_endfval_Error,U_bincont,U_bincent,U_expt_over_endf,U_expt_over_endf_Error;
  
  for(int i = 0; i < U235_En_Corrected->GetNbinsX(); i++){
    Double_t expval = U235_En_Corrected->GetBinContent(i);
    Double_t expval_error = U235_En_Corrected->GetBinError(i);
    Ubincent = U235_En_Corrected->GetXaxis()->GetBinCenter(i);
    Double_t endfval = endf_U235->Eval(U235_En_Corrected->GetBinCenter(i));
    Double_t endfval_error = endf_U235->GetErrorY(i);
    endfval_error = 0.0;
    Double_t beamflux = expval/endfval; 
    Double_t beamflux_error = beamflux * sqrt(pow((expval_error/expval),2) + pow((endfval_error/endfval),2));
    //cout <<"%%%%%%%%%% "<< i << ", U235 bincont expt = " << expval << ", error = " << expval_error << ", endf bincont = " << endfval << ", endf error = " << endfval_error << ", flux = " << beamflux << ", error = " << beamflux_error << endl;
    U235_expval_by_endfval.push_back(beamflux); 
    U235_expval_by_endfval_Error.push_back(beamflux_error);
    U235_bincenter.push_back(Ubincent);
    
    if(Ubincent >= 5000 && Ubincent <= 1000000){
      U_bincont.push_back(expval);
      U_bincent.push_back(Ubincent);
      U_expt_over_endf.push_back(beamflux);
      U_expt_over_endf_Error.push_back(beamflux_error);
    }
  }
  //U flux as a TGraph
  TGraph *flux_U235 = new TGraph();
  for(int i = 0; i < U235_bincenter.size(); i++){
    flux_U235->SetPoint(flux_U235->GetN(),U235_bincenter.at(i),U235_expval_by_endfval.at(i));
  }   
  c7->cd();
  flux_U235->SetLineColor(kBlue);
  flux_U235->SetLineWidth(2);  
  gPad->SetLogx();
  gPad->SetLogy();
  flux_U235->Draw();

  //U flux as a histogram
  TH1D *hflux_U235 = (TH1D*)U235_En_Corrected->Clone("hflux_U235");
  hflux_U235->Reset();
  for(int i = 0; i < U235_expval_by_endfval.size(); i++){
    hflux_U235->Fill(U235_bincenter[i],U235_expval_by_endfval[i]);
  }

  //beam flux
  //calculate integrals between 3-5keV of the Li and U histograms
  Int_t Energy3keV = 3000,Energy5keV = 5000;
  //expt data divded by endf to get flux
  TAxis *neutronfluxaxis = hflux_Li6->GetXaxis();
  Int_t Flux3keVbin = neutronfluxaxis->FindBin(Energy3keV);
  Int_t Flux5keVbin = neutronfluxaxis->FindBin(Energy5keV);
  cout << "Integrate from flux bin " << Flux3keVbin << " to bin " << Flux5keVbin << endl;
  Double_t integral_Li6flux = hflux_Li6->Integral(Flux3keVbin,Flux5keVbin);
  Double_t integral_U235flux = hflux_U235->Integral(Flux3keVbin,Flux5keVbin);
  Double_t fluxnorm_U235_to_Li6 = integral_Li6flux/integral_U235flux;
  cout << "Integral of hflux_Li6 between 3keV and 5keV is = " << integral_Li6flux << ", and that of hflux_U235 is = " << integral_U235flux << ", norm factor is = " << fluxnorm_U235_to_Li6 << endl;

  TH1D *NeutronFlux = (TH1D*)Li6_En_Corrected->Clone("NeutronFlux");                      
  NeutronFlux->GetXaxis()->SetRangeUser(0.2,1000000.);                          
  NeutronFlux->Reset();
  NeutronFlux->SetTitle("Neutron_Flux_per_barn");
  TGraphErrors *tgNeutronFlux = new TGraphErrors();
  
  for(int i = 0; i < Li_expt_over_endf.size(); i++){
    //NeutronFlux->Fill(Li_bincent[i],Li_expt_over_endf[i]);
    NeutronFlux->SetBinContent(NeutronFlux->FindBin(Li_bincent[i]),Li_expt_over_endf[i]);
    NeutronFlux->SetBinError(NeutronFlux->FindBin(Li_bincent[i]),Li_expt_over_endf_Error[i]);
    /*if(i > 869){
      cout << "************ " << i << " " << NeutronFlux->FindBin(Li_bincent[i]) <<" bincontent = " << Li_expt_over_endf[i] << ", Li_expt_over_endf_Error = " << Li_expt_over_endf_Error[i] << endl;
      cout << "neutron flux = " << NeutronFlux->GetBinContent(NeutronFlux->FindBin(Li_bincent[i])) << ", error = " << NeutronFlux->GetBinError(NeutronFlux->FindBin(Li_bincent[i])) << endl;
      }*/
    tgNeutronFlux->SetPoint(i,Li_bincent.at(i),Li_expt_over_endf.at(i));
    tgNeutronFlux->SetPointError(i,0,Li_expt_over_endf_Error.at(i));
  }
  for(int i = 0; i < U_expt_over_endf.size(); i++){
    //NeutronFlux->Fill(U_bincent[i],U_expt_over_endf[i] * fluxnorm_U235_to_Li6); 
    NeutronFlux->SetBinContent(NeutronFlux->FindBin(U_bincent[i]),U_expt_over_endf[i] * fluxnorm_U235_to_Li6);
    NeutronFlux->SetBinError(NeutronFlux->FindBin(U_bincent[i]),U_expt_over_endf_Error[i] * fluxnorm_U235_to_Li6);
    /*if(i < 21){
      cout << "************ " << i << " " << NeutronFlux->FindBin(U_bincent[i]) << " bincontent = " << (U_expt_over_endf[i] * fluxnorm_U235_to_Li6) << ", U_expt_over_endf_Error = " << (U_expt_over_endf_Error[i] * fluxnorm_U235_to_Li6) << endl;
      cout << "neutron flux = " << NeutronFlux->GetBinContent(NeutronFlux->FindBin(U_bincent[i])) << ", error = " << NeutronFlux->GetBinError(NeutronFlux->FindBin(U_bincent[i])) << endl;
      }*/
    tgNeutronFlux->SetPoint((i+Li_expt_over_endf.size()),U_bincent.at(i),U_expt_over_endf.at(i) * fluxnorm_U235_to_Li6);
    tgNeutronFlux->SetPointError((i+Li_expt_over_endf.size()),0,U_expt_over_endf_Error.at(i) * fluxnorm_U235_to_Li6);
  }
  c8->cd();
  NeutronFlux->SetLineColor(kBlue);
  NeutronFlux->SetLineWidth(2);  
  gPad->SetLogx();
  gPad->SetLogy();
  NeutronFlux->Draw("hist");
  cout << "^^^^^^^^^^^^bin 600 bincontent = " << NeutronFlux->GetBinContent(600) << ", error = " << NeutronFlux->GetBinError(600) << endl;
  cout << "***Li = " << Li_bincent.size() << ", U = " << U_bincent.size() << ", sum = "<< (Li_bincent.size()+U_bincent.size()) << endl;
  cout << "&&&Energies: Li = " << Li_bincent.at(Li_bincent.size()-1) << ", U = " << U_bincent.at(0) << endl;

  c10000->cd();
   
  c8a->cd();
  tgNeutronFlux->SetMarkerStyle(21);
  tgNeutronFlux->SetMarkerSize(0.5); 
  gPad->SetLogx();
  gPad->SetLogy();
  tgNeutronFlux->GetXaxis()->SetLimits(0.20,1000000.);;
  tgNeutronFlux->GetHistogram()->SetMinimum(10.);
  tgNeutronFlux->GetHistogram()->SetMaximum(2000.);
  tgNeutronFlux->Draw("AP");

  c10000->cd();

  //flux per eV
  TH1D *NeutronFlux_pereV = (TH1D*)NeutronFlux->Clone("NeutronFlux_per_eV");
  NeutronFlux_pereV->Reset();
  NeutronFlux_pereV->SetTitle("Neutron_Flux_per_eV_per_barn");
  TGraph *tgNeutronFlux_pereV = new TGraph();

  for(int i = 0; i < Li_expt_over_endf.size(); i++){
    NeutronFlux_pereV->SetBinContent(NeutronFlux->FindBin(Li_bincent[i]),(Li_expt_over_endf.at(i)/(NeutronFlux->GetXaxis()->GetBinWidth(i))));
    tgNeutronFlux_pereV->SetPoint(i,Li_bincent.at(i),(Li_expt_over_endf.at(i)/(NeutronFlux->GetXaxis()->GetBinWidth(i))));
  }     
  for(int i = 0; i < U_expt_over_endf.size(); i++){
    NeutronFlux_pereV->SetBinContent(NeutronFlux->FindBin(U_bincent[i]),(U_expt_over_endf.at(i) * fluxnorm_U235_to_Li6)/(NeutronFlux->GetXaxis()->GetBinWidth(i+Li_expt_over_endf.size())));
    tgNeutronFlux_pereV->SetPoint((i+Li_expt_over_endf.size()),U_bincent.at(i),(U_expt_over_endf.at(i) * fluxnorm_U235_to_Li6)/(NeutronFlux->GetXaxis()->GetBinWidth(i+Li_expt_over_endf.size())));
  }
  NeutronFlux_pereV->SetTitle("; Neutron Energy [eV]; Neutron Flux [counts/b/eV]");
  NeutronFlux_pereV->GetXaxis()->CenterTitle(true);
  NeutronFlux_pereV->GetYaxis()->CenterTitle(true);
  c9->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  NeutronFlux_pereV->Draw("hist");

  c10000->cd();
 
  c9a->cd();
  tgNeutronFlux_pereV->SetMarkerStyle(21);
  tgNeutronFlux_pereV->SetMarkerSize(0.5); 
  tgNeutronFlux_pereV->GetXaxis()->SetLimits(1.,1000000.);
  tgNeutronFlux_pereV->GetHistogram()->SetMinimum(1.);
  tgNeutronFlux_pereV->GetHistogram()->SetMaximum(3000000.);
  gPad->SetLogx();
  gPad->SetLogy();
  tgNeutronFlux_pereV->Draw("AP");
  tgNeutronFlux_pereV->SetTitle("; Neutron Energy [eV]; Y_{BM}/#sigma_{BM} [counts/(b eV)]");
  tgNeutronFlux_pereV->GetXaxis()->CenterTitle(true);
  tgNeutronFlux_pereV->GetYaxis()->CenterTitle(true);



  

  //cloning the flux histogram to a global variable that can be passed from the main to other sub codes
  NeutronFluxfinal = (TH1D*)NeutronFlux->Clone("NeutronFluxfinal");
  NeutronFlux_pereVfinal = (TH1D*)NeutronFlux_pereV->Clone("NeutronFlux_pereVfinal");
  tgNeutronFluxfinal = (TGraphErrors*)tgNeutronFlux->Clone("tgNeutronFluxfinal");

  //rebinned flux
  NeutronFluxfinal_rebinned = (TH1D*)NeutronFlux->Clone("NeutronFluxfinal_rebinned");
  NeutronFluxfinal_rebinned->RebinX(highenfactor2);
  //NeutronFluxfinal_rebinned->RebinX(20);
  c10->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  NeutronFluxfinal_rebinned->Draw("hist");

  c10000->cd();

  NeutronFluxfinal_rebinned->SetNameTitle("NeutronFluxfinal_rebinned","NeutronFluxfinal_rebinned");
  NeutronFlux_pereVfinal_rebinned = (TH1D*)NeutronFlux_pereV->Clone("NeutronFlux_pereVfinal_rebinned");
  NeutronFlux_pereVfinal_rebinned->RebinX(highenfactor2);
  //NeutronFlux_pereVfinal_rebinned->RebinX(20);
  NeutronFlux_pereVfinal_rebinned->SetNameTitle("NeutronFlux_pereVfinal_rebinned","NeutronFlux_pereVfinal_rebinned");
  c11->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  NeutronFlux_pereVfinal_rebinned->Draw("hist");

  fout->cd();
  
  U235_En_Corrected->Write("U235_En_Corrected");
  Li6_En_Corrected->Write("Li6_En_Corrected");
  c2->Write();
  c3->Write();
  c4->Write();
  c5->Write();
  hflux_Li6->Write();
  c6->Write();
  c7->Write();
  hflux_U235->Write();
  NeutronFlux->Write();
  c8->Write();
  c8a->Write();
  NeutronFlux_pereV->Write();
  c9->Write();
  c9a->Write();

  NeutronFluxfinal_rebinned->Write();
  c10->Write();
  NeutronFlux_pereVfinal_rebinned->Write();
  c11->Write();
  
  fout->Write();
}
