#include "transmission.h"
#include <sstream>
#include <TLatex.h>

using namespace std;

//*****************************************function to fit transmission to get beta***************************************
//fit function ... Au approach
TH1D *hNBM_normalizedc3;
Double_t whatisbeta(Double_t *x, Double_t *par){
  Double_t xx = x[0];
  Int_t bin = hNBM_normalizedc3->GetXaxis()->FindBin(xx);
  Double_t bincontent = hNBM_normalizedc3->GetBinContent(bin);
  return (1 -par[0] + par[0] * bincontent);
}

//Double_t findingbeta(Double_t *x, Double_t *par, Double_t *crosssection){
Double_t findingbeta(Double_t *x, Double_t *par){
  //return (1 - par[0] + par[0]*exp(-0.0009*crosssection));
  //return (1 - par[0] + par[0]*Cd114_nt_broad_trans[i])
  return (1 - par[0] + par[0]);
}

//gaussian Peak function
/*Double_t invgaussianpeak(Double_t *x, Double_t *par){
//Double_t fitvluued = par[0]*exp(-0.5*((x[0]-par[1])/par[2])*((x[0]-par[1])/par[2]));
Double_t fitvluued =  par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2));;
return -fitvluued;
}*/

//Linear background function
Double_t LinBackground(Double_t *x, Double_t *par){
  return par[0] + par[1]*x[0];
  //return par[0] + par[1]*x[0] + par[2]*x[0]*x[0];
}
//Lorentzian Peak function
Double_t LorentzianPeaks(Double_t *x, Double_t *par) {
  //return (0.5*par[0]*par[1]/TMath::Pi()) / TMath::Max(1.e-10,(x[0]-par[2])*(x[0]-par[2])+ .25*par[1]*par[1])+(0.5*par[3]*par[4]/TMath::Pi()) / TMath::Max(1.e-10,(x[0]-par[5])*(x[0]-par[5])+ .25*par[4]*par[4]);
  return (0.5*par[0]*par[1]/TMath::Pi()) / TMath::Max(1.e-10,(x[0]-par[2])*(x[0]-par[2])+ .25*par[1]*par[1]);
}
//Sum of background and peak function
Double_t fitFunction(Double_t *x, Double_t *par) {
  //return background(x,par) + lorentzianPeak(x,&par[3]);
  return LinBackground(x,par) + LorentzianPeaks(x,&par[2]) + LorentzianPeaks(x,&par[5]);
}

//linear background and lorentzian
Double_t LinLor(Double_t *x, Double_t *par){
  return LinBackground(x,par) + LorentzianPeaks(x,&par[2]);
}

//boundaries for background and capture regions in TOF
Int_t bckgnd1low = 215;
Int_t bckgnd1high = 245;
Int_t bckgnd2low = 500;
Int_t bckgnd2high = 600;

//Bool_t reject2;
Double_t fitfunc(Double_t *x, Double_t *par){
  if(x[0] > bckgnd1high && x[0] < bckgnd2low){ //if(reject2 && x[0] > bckgnd1high && x[0] < bckgnd2low){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1]*x[0];
}



void transmission(int primary,TGraphErrors* &transmissionfactor,TGraphErrors* &transmissionfactor_rebinned){
  
  //output file
  TFile *fout = new TFile("/data/lansce/analysis/yields/transmission.root","RECREATE");

  //read experimental data
  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_04152021.root";    //BM En bins = 1800
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_02282022.root";    //BM En bins = 2160
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_02282022b.root";    //BM En bins = 2519
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_03012022.root";    //BM En bins = 3239
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09152021.root";    //BM En bins = 3599
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09162021.root";    //BM En bins = 5399
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09172021.root";    //BM En bins = 7200
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09172021b.root";   //BM En bins = 8999
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09182021.root";    //BM En bins = 10799
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09182021b.root";   //BM En bins = 12600
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09192021.root";    //BM En bins = 14399
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09292021.root";    //BM En bins = 16199
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09292021b.root";    //BM En bins = 18000
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_10042021.root";    //BM En bins = 19800
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_10052021.root";    //BM En bins = 21600
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_10072021.root";    //BM En bins = ****
  string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_113Cd_10ns_CW_0ns_CBT_0ns_DEBT_04152021.root";
  string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_112Cd_10ns_CW_0ns_CBT_0ns_DEBT_04152021.root";
  string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_111Cd_10ns_CW_0ns_CBT_0ns_DEBT.root";
  string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_110Cd_10ns_CW_0ns_CBT_0ns_DEBT.root";
  string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_208Pb_10ns_CW_0ns_CBT_0ns_DEBT_04152021.root";

  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_10072021.root";       //BM En bins = ****
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_10052021.root";       //BM En bins = 2160
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_10042021.root";       //BM En bins = 19800
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09292021b.root";      //BM En bins = 18000
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09292021.root";       //BM En bins = 16199
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09192021.root";       //BM En bins = 14399
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09182021b.root";      //BM En bins = 12600
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09182021.root";       //BM En bins = 10799
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09172021b.root";      //BM En bins = 8999
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09172021.root";       //BM En bins = 7200
  //String Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09162021.root";       //BM En bins = 5399
  //string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT_09152021.root";       //BM En bins = 3599
  string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018.root";                                           //BM En bins = 1800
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

  //assigning primary isotope
  TFile *primary_file;
  if(primary == 114){
    primary_file = new TFile(Cd114_filepath.c_str());
  }
  else if(primary == 113){
    primary_file = new TFile(Cd113_filepath.c_str());
  }else if(primary == 112){
    primary_file = new TFile(Cd112_filepath.c_str());
  }
  
  //histograms
  TH1D *Li6_En_Corrected,*Li6_numofneutrons,*U235_En_Corrected,*U235_numofneutrons,*hNBM,*hNBM_rebinned,*hNBM_normalized,*hNBM_normalized_fit,*hNBM_normalized_shftd,*hNBM_normalizedc1,*hNBM_normalizedc2,*hNBM_normalizedc4,*hNBM_normalizedc5,*hNBM_normalized_brutef,*hNBM_normalized_betterbeta,*hNBM_normalized_shftd_rebinned,*hNBM_normalized_betterbeta_rebinned;

  TH1D *hbetas = new TH1D("hbetas","histogram of betas",500,0,0.25);
  
  //canvases
  TCanvas *c100 = new TCanvas("Li6_En_Corrected");
  TCanvas *c101 = new TCanvas("U235_En_Corrected");
  TCanvas *c102 = new TCanvas("Cd114_ng_ENDF");
  TCanvas *c103 = new TCanvas("Cd114_ng_trans");
  TCanvas *c104 = new TCanvas("Cd114_ng_ENDF__transmision");
  TCanvas *c106 = new TCanvas("Cd113_ng_ENDF");
  TCanvas *c107 = new TCanvas("Cd113_ng_trans");
  TCanvas *c108 = new TCanvas("Cd113_ng_ENDF__transmision");
  TCanvas *c108b = new TCanvas("Cd113_ng_ENDF__transmision__transmision_scaled");
  TCanvas *c110 = new TCanvas("Cd112_ng_ENDF");
  TCanvas *c111 = new TCanvas("Cd112_ng_trans");
  TCanvas *c111b = new TCanvas("Cd112_ng_ENDF__transmision__transmision_scaled");
  TCanvas *c112 = new TCanvas("Cd112_ENDF__transmision");
  TCanvas *c114 = new TCanvas("ENDF_ng_scaled_by_constituents_of_Cd114_target");
  TCanvas *c115 = new TCanvas("ENDF_ng_scaled_by_constituents_of_Cd113_target");
  TCanvas *c116 = new TCanvas("ENDF_ng_scaled_by_constituents_of_Cd112_target");
  TCanvas *c200 = new TCanvas("Cd114_nt_ENDF");
  TCanvas *c201 = new TCanvas("Cd114_nt_trans");
  TCanvas *c202 = new TCanvas("Cd114_nt_ENDF__transmision");
  TCanvas *c203 = new TCanvas("Cd113_nt_ENDF");
  TCanvas *c204 = new TCanvas("Cd113_nt_trans");
  TCanvas *c205 = new TCanvas("Cd113_nt_ENDF__transmision");
  TCanvas *c206 = new TCanvas("Cd112_nt_ENDF");
  TCanvas *c207 = new TCanvas("Cd112_nt_trans");
  TCanvas *c208 = new TCanvas("Cd112_nt_ENDF__transmision");
  TCanvas *c209 = new TCanvas("ENDF_nt_scaled_by_constituents_of_Cd114_target");
  TCanvas *c210 = new TCanvas("ENDF_nt_scaled_by_constituents_of_Cd113_target");
  TCanvas *c211 = new TCanvas("ENDF_nt_scaled_by_constituents_of_Cd112_target");
  TCanvas *c220 = new TCanvas("Cd_ng_comparison");
  TCanvas *c300 = new TCanvas("Li6_nt_ENDF");
  TCanvas *c301 = new TCanvas("U235_nf_ENDF");
  TCanvas *c302 = new TCanvas("Li6_numofneutrons");
  TCanvas *c303 = new TCanvas("U235_numofneutrons");
  TCanvas *c304 = new TCanvas("hNBM");
  TCanvas *c305 = new TCanvas("hNBM_normalized");
  TCanvas *c306 = new TCanvas("hNBM_normalized_shftd");
  TCanvas *c400 = new TCanvas("Cd114_nt_broadened_ENDF");
  TCanvas *c401 = new TCanvas("Cd114_nt_ENDF_broadened_transmision");
  TCanvas *c402 = new TCanvas("Comparing_hNBM_normalized_and_Cd114_nt_ENDF_broadened_tran");
  TCanvas *c403 = new TCanvas("Comparing_hNBM_normalized_and_Cd114_nt_ENDF_broadened_tran2");
  TCanvas *c404 = new TCanvas("Comparing_hNBM_normalized_shftd_and_Cd114_nt_ENDF_broadened_tran2");
  TCanvas *c405 = new TCanvas("beta_fit_brutef");
  TCanvas *c406 = new TCanvas("expo_fit");
  TCanvas *c407 = new TCanvas("beta_fit");
  TCanvas *c408 = new TCanvas("Linear_backgrnd_Purple_1st_Lorentzian_Green_2nd_Lorentzian_Black_all_Components_Red","Linear_backgrnd_Purple_1st_Lorentzian_Green_2nd_Lorentzian_Black_all_Components_Red");

  TCanvas *c500 = new TCanvas("beta_vs_numofbins","beta_vs_numofbins");
  TCanvas *c501 = new TCanvas("histogram_of_betas","histogram_of_betas");
  TCanvas *c502 = new TCanvas("transmission_factor","transmission_factor");

  TCanvas *c600 = new TCanvas("Cd114_nt_ENDF_broadened_transmision_rebinned","Cd114_nt_ENDF_broadened_transmision_rebinned");
  TCanvas *c602 = new TCanvas("transmission_factor_rebinned","transmission_factor_rebinned");
  
  TCanvas *c10000 = new TCanvas();

  //TGraphs
  TGraph *endf_Cd114ng = new TGraph();
  TGraph *endf_Cd114ng_tr = new TGraph();
  TGraph *endf_Cd114ng_clone = new TGraph();
  TGraph *endf_Cd114ng_tr_clone = new TGraph();
  TGraph *endf_Cd114ng_tr_clone2 = new TGraph();
  TGraph *endf_Cd113ng_only_tran = new TGraph();
  TGraph *endf_Cd113ng = new TGraph();
  TGraph *endf_Cd113ng_tr = new TGraph();
  TGraph *endf_Cd113ng_clone = new TGraph();
  TGraph *endf_Cd113ng_tr_clone = new TGraph();
  TGraph *endf_Cd113ng_tr_clone2 = new TGraph();
  TGraph *endf_Cd112ng_only_tran = new TGraph();
  TGraph *endf_Cd112ng = new TGraph();
  TGraph *endf_Cd112ng_tr = new TGraph();
  TGraph *endf_Cd112ng_clone = new TGraph();
  TGraph *endf_Cd112ng_tr_clone = new TGraph();
  TGraph *endf_Cd112ng_tr_clone2 = new TGraph();
  TGraph *endftr_Cd113_in_Cd114 = new TGraph();
  TGraph *endftr_Cd112_in_Cd114 = new TGraph();
  TGraph *endftr_Cd114_in_Cd113 = new TGraph();
  TGraph *endftr_Cd112_in_Cd113 = new TGraph();
  TGraph *endftr_Cd114_in_Cd112 = new TGraph();
  TGraph *endftr_Cd113_in_Cd112 = new TGraph();

  TGraph *endf_Cd114nt = new TGraph();
  TGraph *endf_Cd114nt_tr = new TGraph();
  TGraph *endf_Cd114nt_clone = new TGraph();
  TGraph *endf_Cd114nt_tr_clone = new TGraph();
  TGraph *endf_Cd114nt_tr_clone2 = new TGraph();
  TGraph *endf_Cd113nt = new TGraph();
  TGraph *endf_Cd113nt_tr = new TGraph();
  TGraph *endf_Cd113nt_clone = new TGraph();
  TGraph *endf_Cd113nt_tr_clone = new TGraph();
  TGraph *endf_Cd113nt_tr_clone2 = new TGraph();
  TGraph *endf_Cd112nt = new TGraph();
  TGraph *endf_Cd112nt_tr = new TGraph();
  TGraph *endf_Cd112nt_clone = new TGraph();
  TGraph *endf_Cd112nt_tr_clone = new TGraph();
  TGraph *endf_Cd112nt_tr_clone2 = new TGraph();
  TGraph *endftran_Cd113_in_Cd114 = new TGraph();
  TGraph *endftran_Cd112_in_Cd114 = new TGraph();
  TGraph *endftran_Cd114_in_Cd113 = new TGraph();
  TGraph *endftran_Cd112_in_Cd113 = new TGraph();
  TGraph *endftran_Cd114_in_Cd112 = new TGraph();
  TGraph *endftran_Cd113_in_Cd112 = new TGraph();
  TGraph *endf_Li6nt = new TGraph();
  TGraph *endf_U235nf = new TGraph();
  TGraph *endf_Cd114nt_broad = new TGraph();
  TGraph *endf_Cd114nt_broad_trans = new TGraph();
  TGraph *endf_Cd114nt_broad_transc1 = new TGraph();
  TGraph *endf_Cd114nt_broad_transc2 = new TGraph();
  TGraph *endf_Cd114nt_broad_transc3 = new TGraph();
  TGraph *endf_Cd114nt_broad_transc4 = new TGraph();
  TGraph *endf_Cd114nt_broad_brutefbeta = new TGraph();
  TGraph *endf_Cd114nt_broad_betterbeta = new TGraph();

  TGraph *endf_Cd114nt_broad_trans_rebinned = new TGraph();

  //TGraph *beta_vs_numofbins = new TGraph();
  TGraphErrors *beta_vs_numofbins = new TGraphErrors();
  TGraphErrors *beta_vs_numofbins2 = new TGraphErrors();
  TGraphErrors *transmission_factor = new TGraphErrors();
  TGraphErrors *transmission_factor_rebinned = new TGraphErrors();

  //parameters and vectors
  string line,line2;
  vector<Double_t> Cd114_ng_Energy,Cd114_ng_Count,Cd114_ng_trans,Cd114_ng_114_in_113,Cd114_ng_114_in_112;
  vector<Double_t> Cd113_ng_Energy,Cd113_ng_Count,Cd113_ng_trans,Cd113_ng_113_in_114,Cd113_ng_113_in_112;
  vector<Double_t> Cd112_ng_Energy,Cd112_ng_Count,Cd112_ng_trans,Cd112_ng_112_in_114,Cd112_ng_112_in_113;
  vector<Double_t> Cd114_nt_Energy,Cd114_nt_Count,Cd114_nt_trans,Cd114_nt_114_in_113,Cd114_nt_114_in_112;
  vector<Double_t> Cd113_nt_Energy,Cd113_nt_Count,Cd113_nt_trans,Cd113_nt_113_in_114,Cd113_nt_113_in_112;
  vector<Double_t> Cd112_nt_Energy,Cd112_nt_Count,Cd112_nt_trans,Cd112_nt_112_in_114,Cd112_nt_112_in_113;
  vector<Double_t> Cd113_ng_all,Cd112_ng_all;
  vector<Double_t> Li6_na_Energy, Li6_na_CS,U235_nf_Energy, U235_nf_CS, Libincenter, Libincontent, Ubincenter, Ubincontent;
  vector<Double_t> Cd114_nt_broad_Energy,Cd114_nt_broad_CS,Cd114_nt_broad_bincenters,Cd114_nt_broad_CS_aligned,Cd114_nt_broad_bincenters_rebinned,Cd114_nt_broad_trans,Cd114_nt_broad_CS_aligned_rebinned,Cd114_nt_broad_trans_rebinned;
  
  vector<Double_t> Li6_nt_e,Li6_nt_p0,Li6_nt_p1;

  Double_t AvogadroNumber = 6.02214076e23, lowEnlim = 30.0, upEnlim = 10000.0;
  Double_t mass_Cd114 = 0.0980, molarmass_Cd114 = 113.90336509,radius_Cd114 = 0.2, N_Cd114 = 0.0, thickness_Cd114 = 0.0;
  Double_t mass_Cd113 = 0.0107, molarmass_Cd113 = 112.904408,radius_Cd113 = 0.2, N_Cd113 = 0.0, thickness_Cd113 = 0.0;
  Double_t mass_Cd112 = 0.0975, molarmass_Cd112 = 111.902764,radius_Cd112 = 0.2, N_Cd112 = 0.0, thickness_Cd112 = 0.0;
  Double_t amt_114in114 = 0.9869, amt_113in114 = 0.0048, amt_112in114 = 0.0037; //components of Cd114 target
  Double_t amt_114in113 = 0.0275, amt_113in113 = 0.9510, amt_112in113 = 0.0143; //components of Cd113 target
  Double_t amt_114in112 = 0.0052, amt_113in112 = 0.0060, amt_112in112 = 0.9827; //components of Cd112 target

  Double_t err_mass_Cd114 = 1e-4;
  Double_t error_amt_114in114 = 0.0002; //Double_t error_amt_114in114 = 0.01*0.9869;

  Double_t bincent = 0.0, bincont = 0.0, binconterror = 0.0, endfbincont = 0.0, numofneutrons = 0.0,numofneutronsErr = 0.0, area_LiF = 12.0, volume_LiF = 0.0024, density_LiF = 2.635, molarmass_LiF = 25.9394032, radius_U235 = 3.495, area_U235 = 0.0, density_U235 = 0.0013, molarmass_U235 = 235.04393, N_LiF = 0.0, N_U235 = 0.0, integral_Li6 = 0.0,integral_U235 = 0.0, norm_factor = 0.0, bincounts, scalefactor; //values from jandel and kevin, volume in cm^3
  Int_t Energy3keV = 3000, Energy5keV = 5000, Energy3keVbin, Energy5keVbin;

  Int_t lowenfactor3 = 1, highenfactor3 = 20;
 
  //density_U235 * area_U235/molarmass_U235
  cout << endl << endl << "********************STARTING TRANSMISSION FACTOR CALCULATION*************************" << endl << endl;
  
  cout << "Calculate the number of atoms (assuming 100% composition) and thickness of Cd114, Cd113 and Cd112 targets" << endl; 
  //Calculate thickness of Cd114 target in atoms/cm^2
  N_Cd114 = (mass_Cd114/molarmass_Cd114) * AvogadroNumber; 
  thickness_Cd114 = N_Cd114/(TMath::Pi() * radius_Cd114 * radius_Cd114);
  cout << "N_Cd114 = " << N_Cd114 << ", thickness in atoms/cm^2 = " << thickness_Cd114 << endl;
  
  //Calculate thickness of Cd113 target in atoms/cm^2
  N_Cd113 = (mass_Cd113/molarmass_Cd113) * AvogadroNumber; 
  thickness_Cd113 = N_Cd113/(TMath::Pi() * radius_Cd113 * radius_Cd113);
  cout << "N_Cd113 = " << N_Cd113 << ", thickness in atoms/cm^2 = " << thickness_Cd113 << endl;

  //Calculate thickness of Cd113 target in atoms/cm^2
  N_Cd112 = (mass_Cd112/molarmass_Cd112) * AvogadroNumber; 
  thickness_Cd112 = N_Cd112/(TMath::Pi() * radius_Cd112 * radius_Cd112);
  cout << "N_Cd112 = " << N_Cd112 << ", thickness in atoms/cm^2 = " << thickness_Cd112 << endl << endl;

  //for the primary isotope, select Li6_En_Corrected and U235_En_Corrected
  //Li6_En_Corrected = (TH1D*)primary_file->Get("Li6_En_Corrected");
  Li6_En_Corrected = (TH1D*)primary_file->Get("Li6_En_corr"); //name changed in new code
  c100->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  //rebin
  Li6_En_Corrected->RebinX(lowenfactor3);
  Li6_En_Corrected->Draw();

  //U235_En_Corrected = (TH1D*)primary_file->Get("U235_En_Corrected");
  U235_En_Corrected = (TH1D*)primary_file->Get("U235_En_corr");
  c101->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  //rebin
  U235_En_Corrected->RebinX(lowenfactor3);
  U235_En_Corrected->Draw();

  //****************calculate self-absorption factors of Cd114, Cd113 and Cd112 using their respective ENDF capture cross sections****************  
  //ENDF  48-Cd-114(n,g) data
  ifstream text114Cdng("/home/kta38/lansce/Analysis/ENDF_Cd114_ng.txt");
  if(text114Cdng.is_open()){
    int linecount = 0;
    while(getline(text114Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd114_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd114_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill Cd114ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd114_ng_Energy.size(); i++){
    //if(Cd114_ng_Energy[i] >= 10.0 && Cd114_ng_Energy[i] <= 10000.0){
    endf_Cd114ng->SetPoint(endf_Cd114ng->GetN(),Cd114_ng_Energy.at(i),Cd114_ng_Count.at(i));
    //}
  }
  c102->cd();
  endf_Cd114ng->SetLineColor(kBlue); 
  endf_Cd114ng->SetLineWidth(2);
  //endf_Cd114ng->SetLineColor(kRed);
  //endf_Cd114ng->GetHistogram()->SetMinimum(10.);
  //endf_Cd114ng->GetHistogram()->SetMaximum(20000.);
  //endf_Cd114ng->GetXaxis()->SetLimits(10.,10000.);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd114ng->Draw();    //ALC       AL RX
  endf_Cd114ng->SetTitle("endf_Cd114_ng");
  
  //calculate self-absorption factor for Cd114 and use it to fill a TGraph
  for(Int_t i = 0; i < Cd114_ng_Count.size(); i++){
    Cd114_ng_trans.push_back(exp(-thickness_Cd114 * amt_114in114 * Cd114_ng_Count[i] * 1e-24));        //114 scaled by amt of 114 in 114 target 
    Cd114_ng_114_in_113.push_back(exp(-thickness_Cd113 * amt_114in113 * Cd114_ng_Count[i] * 1e-24));   //114 scaled by amt of 114 in 113 target 
    Cd114_ng_114_in_112.push_back(exp(-thickness_Cd112 * amt_114in112 * Cd114_ng_Count[i] * 1e-24));   //114 scaled by amt of 114 in 112 target
  }
  for(Int_t i = 0; i < Cd114_ng_Count.size(); i++){
    endf_Cd114ng_tr->SetPoint(endf_Cd114ng_tr->GetN(),Cd114_ng_Energy.at(i),Cd114_ng_trans.at(i));
    endftr_Cd114_in_Cd113->SetPoint(endftr_Cd114_in_Cd113->GetN(),Cd114_ng_Energy.at(i),Cd114_ng_114_in_113.at(i));
    endftr_Cd114_in_Cd112->SetPoint(endftr_Cd114_in_Cd112->GetN(),Cd114_ng_Energy.at(i),Cd114_ng_114_in_112.at(i));
  }
  c103->cd();
  endf_Cd114ng_tr->SetLineColor(kBlue);
  endf_Cd114ng_tr->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd114ng_tr->Draw();
  endf_Cd114ng_tr->SetTitle("endf_Cd114_ng_Self-Absorption Factor");
  
  //Draw raw Cd114ng_endf data and transmission on a canvas
  endf_Cd114ng_clone = (TGraph*)endf_Cd114ng->Clone();
  TAxis *endfng_xaxis = endf_Cd114ng_clone->GetXaxis();
  endfng_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd114ng_tr_clone = (TGraph*)endf_Cd114ng_tr->Clone();
  TAxis *endftr_xaxis = endf_Cd114ng_tr_clone->GetXaxis();
  endftr_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd114ng_tr_clone->GetHistogram()->SetMaximum(1.05);
  endf_Cd114ng_tr_clone->GetHistogram()->SetMinimum(-0.05);

  c104->Divide(1,2);
  c104->cd(1);
  endf_Cd114ng_clone->SetTitle("; Neutron Energy [eV]; Cross Section [b]");
  endf_Cd114ng_clone->GetXaxis()->CenterTitle(true);
  endf_Cd114ng_clone->GetYaxis()->CenterTitle(true);
  endf_Cd114ng_clone->SetLineColor(kBlack); 
  endf_Cd114ng_clone->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd114ng_clone->Draw();  
  c104->cd(2);
  endf_Cd114ng_tr_clone->SetTitle("; Neutron Energy [eV]; Transmission Factor");
  endf_Cd114ng_tr_clone->GetXaxis()->CenterTitle(true);
  endf_Cd114ng_tr_clone->GetYaxis()->CenterTitle(true);
  endf_Cd114ng_tr_clone->SetLineColor(kBlue);
  endf_Cd114ng_tr_clone->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd114ng_tr_clone->Draw();  

  //ENDF  48-Cd-113(n,g) data
  ifstream text113Cdng("/home/kta38/lansce/Analysis/ENDF_Cd113_ng.txt");
  if(text113Cdng.is_open()){
    int linecount = 0;
    while(getline(text113Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd113_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd113_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill Cd113ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd113_ng_Energy.size(); i++){
    endf_Cd113ng->SetPoint(endf_Cd113ng->GetN(),Cd113_ng_Energy.at(i),Cd113_ng_Count.at(i));
  }
  c106->cd();
  endf_Cd113ng->SetLineColor(kBlue); 
  endf_Cd113ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd113ng->Draw();           
  endf_Cd113ng->SetTitle("endf_Cd113_ng");

  //calculate self-absorption factor for Cd113 and use it to fill a TGraph
  for(Int_t i = 0; i < Cd113_ng_Count.size(); i++){
    Cd113_ng_all.push_back(exp(-thickness_Cd113 * Cd113_ng_Count[i] * 1e-24));
    Cd113_ng_trans.push_back(exp(-thickness_Cd113 * amt_113in113 * Cd113_ng_Count[i] * 1e-24));       //113 scaled by amt of 113 in 113 target 
    Cd113_ng_113_in_114.push_back(exp(-thickness_Cd114 * amt_113in114 * Cd113_ng_Count[i] * 1e-24));  //113 scaled by amt of 113 in 114 target 
    Cd113_ng_113_in_112.push_back(exp(-thickness_Cd112 * amt_113in112 * Cd113_ng_Count[i] * 1e-24));   //113 scaled by amt of 113 in 112 target
  }
  for(Int_t i = 0; i < Cd113_ng_Count.size(); i++){
    endf_Cd113ng_only_tran->SetPoint(endf_Cd113ng_only_tran->GetN(),Cd113_ng_Energy.at(i),Cd113_ng_all.at(i));
    endf_Cd113ng_tr->SetPoint(endf_Cd113ng_tr->GetN(),Cd113_ng_Energy.at(i),Cd113_ng_trans.at(i)); 
    endftr_Cd113_in_Cd114->SetPoint(endftr_Cd113_in_Cd114->GetN(),Cd113_ng_Energy.at(i),Cd113_ng_113_in_114.at(i));
    endftr_Cd113_in_Cd112->SetPoint(endftr_Cd113_in_Cd114->GetN(),Cd113_ng_Energy.at(i),Cd113_ng_113_in_112.at(i));
  }
  c107->cd();
  endf_Cd113ng_tr->SetLineColor(kBlue);
  endf_Cd113ng_tr->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd113ng_tr->Draw();
  endf_Cd113ng_tr->SetTitle("endf_Cd113_ng_Self-Absorption Factor");

  //Draw raw Cd113ng_endf data and transmission on a canvas
  endf_Cd113ng_clone = (TGraph*)endf_Cd113ng->Clone();
  TAxis *endf113ng_xaxis = endf_Cd113ng_clone->GetXaxis();
  endf113ng_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd113ng_tr_clone = (TGraph*)endf_Cd113ng_tr->Clone();
  TAxis *endf113tr_xaxis = endf_Cd113ng_tr_clone->GetXaxis();
  endf113tr_xaxis->SetLimits(lowEnlim,upEnlim);

  c108->Divide(1,2);
  c108->cd(1);
  endf_Cd113ng_clone->SetLineColor(kBlue); 
  endf_Cd113ng_clone->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd113ng_clone->Draw();
  c108->cd(2);
  endf_Cd113ng_tr_clone->SetLineColor(kBlue);
  endf_Cd113ng_tr_clone->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd113ng_tr_clone->Draw();

  //draw raw Cd113ng_endf data transmission and transmission-scaled on a canvas  
  TGraph *endf_Cd113ng_clonenew = (TGraph*)endf_Cd113ng_clone->Clone();
  TGraph *endftr_Cd113_in_Cd114new = (TGraph*)endftr_Cd113_in_Cd114->Clone();
  TAxis *endf_Cd113ng_clonenew_axis = endf_Cd113ng_clonenew->GetXaxis();
  endf_Cd113ng_clonenew_axis->SetLimits(10,20000);
  TAxis *endf_Cd113ng_only_tran_axis = endf_Cd113ng_only_tran->GetXaxis();
  endf_Cd113ng_only_tran_axis->SetLimits(10.,20000.);
  endf_Cd113ng_only_tran->GetHistogram()->SetMinimum(0.53); 
  endf_Cd113ng_only_tran->GetHistogram()->SetMaximum(1.00); 

  c108b->Divide(1,2);
  c108b->cd(1);
  endf_Cd113ng_clonenew->SetLineColor(kBlack);
  endf_Cd113ng_clonenew->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd113ng_clonenew->SetTitle("; Neutron Energy [eV]; Cross Section [b]");
  endf_Cd113ng_clonenew->GetXaxis()->CenterTitle(true);
  endf_Cd113ng_clonenew->GetYaxis()->CenterTitle(true);
  endf_Cd113ng_clonenew->Draw();
  c108b->cd(2);
  endf_Cd113ng_only_tran->SetLineColor(kBlue);
  endf_Cd113ng_only_tran->SetLineWidth(2);
  endftr_Cd113_in_Cd114new->SetLineColor(kRed);
  endftr_Cd113_in_Cd114new->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd113ng_only_tran->SetTitle("; Neutron Energy [eV]; Transmission Factor");
  endf_Cd113ng_only_tran->GetXaxis()->CenterTitle(true);
  endf_Cd113ng_only_tran->GetYaxis()->CenterTitle(true);
  endf_Cd113ng_only_tran->Draw();
  endftr_Cd113_in_Cd114new->Draw("same");

  //ENDF 48-Cd-112(n,g) data
  ifstream text112Cdng("/home/kta38/lansce/Analysis/ENDF_Cd112_ng.txt");
  if(text112Cdng.is_open()){
    int linecount = 0;
    while(getline(text112Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd112_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd112_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  } 
  //fill Cd112ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd112_ng_Energy.size(); i++){
    endf_Cd112ng->SetPoint(endf_Cd112ng->GetN(),Cd112_ng_Energy.at(i),Cd112_ng_Count.at(i));
  }
  c110->cd();
  endf_Cd112ng->SetLineColor(kBlue); 
  endf_Cd112ng->SetLineWidth(2);
  /*endf_Cd112ng->SetTitle("endf_Cd112_ng; Neutron Energy [eV]; Cross Section [b]");
  endf_Cd112ng->GetXaxis()->CenterTitle(true);
  endf_Cd112ng->GetYaxis()->CenterTitle(true);*/
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd112ng->Draw();           
  endf_Cd112ng->SetTitle("endf_Cd112_ng; Neutron Energy [eV]; Cross Section [b]");
  endf_Cd112ng->GetXaxis()->CenterTitle(true);
  endf_Cd112ng->GetYaxis()->CenterTitle(true);

  //calculate self-absorption factor for Cd112 and use it to fill a TGraph
  for(Int_t i = 0; i < Cd112_ng_Count.size(); i++){
    Cd112_ng_all.push_back(exp(-thickness_Cd112 * Cd112_ng_Count[i] * 1e-24));
    Cd112_ng_trans.push_back(exp(-thickness_Cd112 * amt_112in112 * Cd112_ng_Count[i] * 1e-24));       //112 scaled by amt of 112 in 112 target 
    Cd112_ng_112_in_114.push_back(exp(-thickness_Cd114 * amt_112in114 * Cd112_ng_Count[i] * 1e-24));  //112 scaled by amt of 112 in 114 target
    Cd112_ng_112_in_113.push_back(exp(-thickness_Cd113 *amt_112in113 * Cd112_ng_Count[i] * 1e-24));   //112 scaled by amt of 112 in 113 target
  }
  for(Int_t i = 0; i < Cd112_ng_Count.size(); i++){
    endf_Cd112ng_only_tran->SetPoint(endf_Cd112ng_only_tran->GetN(),Cd112_ng_Energy.at(i),Cd112_ng_all.at(i));
    endf_Cd112ng_tr->SetPoint(endf_Cd112ng_tr->GetN(),Cd112_ng_Energy.at(i),Cd112_ng_trans.at(i)); 
    endftr_Cd112_in_Cd114->SetPoint(endftr_Cd112_in_Cd114->GetN(),Cd112_ng_Energy.at(i),Cd112_ng_112_in_114.at(i));
    endftr_Cd112_in_Cd113->SetPoint(endftr_Cd112_in_Cd113->GetN(),Cd112_ng_Energy.at(i),Cd112_ng_112_in_113.at(i));
  }
  c111->cd();
  endf_Cd112ng_tr->SetLineColor(kBlue);
  endf_Cd112ng_tr->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd112ng_tr->Draw();
  endf_Cd112ng_tr->SetTitle("endf_Cd112_ng_Self-Absorption Factor");

  //Draw raw Cd112ng_endf data and transmission on a canvas
  endf_Cd112ng_clone = (TGraph*)endf_Cd112ng->Clone();
  TAxis *endf112ng_xaxis = endf_Cd112ng_clone->GetXaxis();
  endf112ng_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd112ng_tr_clone = (TGraph*)endf_Cd112ng_tr->Clone();
  TAxis *endf112tr_xaxis = endf_Cd112ng_tr_clone->GetXaxis();
  endf112tr_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd112ng_tr_clone->GetHistogram()->SetMaximum(1.05);
  endf_Cd112ng_tr_clone->GetHistogram()->SetMinimum(0.0005);

  c112->Divide(1,2);
  c112->cd(1);
  endf_Cd112ng_clone->SetLineColor(kBlue); 
  endf_Cd112ng_clone->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd112ng_clone->Draw();
  c112->cd(2);
  endf_Cd112ng_tr_clone->SetLineColor(kBlue);
  endf_Cd112ng_tr_clone->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd112ng_tr_clone->Draw();

  //draw raw Cd112ng endf data transmission and transmission-scaled on a canvas  
  TGraph *endf_Cd112ng_clonenew = (TGraph*)endf_Cd112ng_clone->Clone();
  TGraph *endftr_Cd112_in_Cd114new = (TGraph*)endftr_Cd112_in_Cd114->Clone();
  TAxis *endf_Cd112ng_clonenew_axis = endf_Cd112ng_clonenew->GetXaxis();
  endf_Cd112ng_clonenew_axis->SetLimits(10,20000);
  endf_Cd112ng_clonenew->GetHistogram()->SetMinimum(0.0001);
  endf_Cd112ng_clonenew->GetHistogram()->SetMaximum(10000.0);
  TAxis *endf_Cd112ng_only_tran_axis = endf_Cd112ng_only_tran->GetXaxis();
  endf_Cd112ng_only_tran_axis->SetLimits(10,20000.);
  //endf_Cd113ng_only_tran->GetHistogram()->SetMinimum(0.0001); 
  //endf_Cd113ng_only_tran->GetHistogram()->SetMaximum(10000.0);

  c111b->Divide(1,2);
  c111b->cd(1);
  endf_Cd112ng_clonenew->SetLineColor(kBlack);
  endf_Cd112ng_clonenew->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd112ng_clonenew->SetTitle("; Neutron Energy [eV]; Cross Section [b]");
  endf_Cd112ng_clonenew->GetXaxis()->CenterTitle(true);
  endf_Cd112ng_clonenew->GetYaxis()->CenterTitle(true);
  endf_Cd112ng_clonenew->Draw();
  c111b->cd(2);
  endf_Cd112ng_only_tran->SetLineColor(kBlue);
  endf_Cd112ng_only_tran->SetLineWidth(2);
  endftr_Cd112_in_Cd114new->SetLineColor(kRed);
  endftr_Cd112_in_Cd114new->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd112ng_only_tran->SetTitle("; Neutron Energy [eV]; Transmission Factor");
  endf_Cd112ng_only_tran->GetXaxis()->CenterTitle(true);
  endf_Cd112ng_only_tran->GetYaxis()->CenterTitle(true);
  endf_Cd112ng_only_tran->Draw();
  endftr_Cd112_in_Cd114new->Draw("same");

  //consituents of Cd114 target
  endf_Cd114ng_tr_clone2 = (TGraph*)endf_Cd114ng_tr_clone->Clone();
  TAxis *endftr_Cd113_in_Cd114_xaxis = endftr_Cd113_in_Cd114->GetXaxis();
  endftr_Cd113_in_Cd114_xaxis->SetLimits(lowEnlim,upEnlim);
  TAxis *endftr_Cd112_in_Cd114_xaxis = endftr_Cd112_in_Cd114->GetXaxis();
  endftr_Cd112_in_Cd114_xaxis->SetLimits(lowEnlim,upEnlim);

  c114->cd();
  gPad->SetLogx();
  endftr_Cd113_in_Cd114->SetLineColor(kRed);
  endftr_Cd113_in_Cd114->SetLineWidth(2);
  endftr_Cd112_in_Cd114->SetLineColor(kGreen);
  endftr_Cd112_in_Cd114->SetLineWidth(2);
  endf_Cd114ng_tr_clone2->Draw();
  endftr_Cd113_in_Cd114->Draw("same");
  endftr_Cd112_in_Cd114->Draw("same");
  endf_Cd114ng_tr_clone2->SetTitle("Self-Absorption Factors (n,g) corresponding to composition of 114Cd target: Blue = 114, Red = 113, Green = 112");

  //consituents of Cd113 target
  endf_Cd113ng_tr_clone2 = (TGraph*)endf_Cd113ng_tr_clone->Clone();
  TAxis *endftr_Cd114_in_Cd113_xaxis = endftr_Cd114_in_Cd113->GetXaxis();
  endftr_Cd114_in_Cd113_xaxis->SetLimits(lowEnlim,upEnlim);
  TAxis *endftr_Cd112_in_Cd113_xaxis = endftr_Cd112_in_Cd113->GetXaxis();
  endftr_Cd112_in_Cd113_xaxis->SetLimits(lowEnlim,upEnlim);

  c115->cd();
  gPad->SetLogx();
  endftr_Cd114_in_Cd113->SetLineColor(kBlue);
  endftr_Cd114_in_Cd113->SetLineWidth(2);
  endf_Cd113ng_tr_clone2->SetLineColor(kRed);
  endf_Cd113ng_tr_clone2->SetLineWidth(2);
  endftr_Cd112_in_Cd113->SetLineColor(kGreen);
  endftr_Cd112_in_Cd113->SetLineWidth(2);
  endf_Cd113ng_tr_clone2->Draw();
  endftr_Cd114_in_Cd113->Draw("same");
  endftr_Cd112_in_Cd113->Draw("same");
  endf_Cd113ng_tr_clone2->SetTitle("Self-Absorption Factors (n,g) corresponding to composition of 113Cd target: Blue = 114, Red = 113, Green = 112");

  //consituents of Cd112 target
  endf_Cd112ng_tr_clone2 = (TGraph*)endf_Cd112ng_tr_clone->Clone();
  TAxis *endftr_Cd114_in_Cd112_xaxis = endftr_Cd114_in_Cd112->GetXaxis();
  endftr_Cd114_in_Cd112_xaxis->SetLimits(lowEnlim,upEnlim);
  TAxis *endftr_Cd113_in_Cd112_xaxis = endftr_Cd113_in_Cd112->GetXaxis();
  endftr_Cd113_in_Cd112_xaxis->SetLimits(lowEnlim,upEnlim);

  c116->cd();
  gPad->SetLogx();
  endftr_Cd114_in_Cd112->SetLineColor(kBlue);
  endftr_Cd114_in_Cd112->SetLineWidth(2);
  endftr_Cd113_in_Cd112->SetLineColor(kRed);
  endftr_Cd113_in_Cd112->SetLineWidth(2);
  endf_Cd112ng_tr_clone2->SetLineColor(kGreen);
  endf_Cd112ng_tr_clone2->SetLineWidth(2);
  endf_Cd112ng_tr_clone2->Draw();
  endftr_Cd114_in_Cd112->Draw("same");
  endftr_Cd113_in_Cd112->Draw("same");
  endf_Cd112ng_tr_clone2->SetTitle("Self-Absorption Factors (n,g) corresponding to composition of 112Cd target: Blue = 114, Red = 113, Green = 112");

  
  //presentation plot
  c220->Divide(1,3); 
  c220->cd(1);
  endf_Cd112ng->Draw();
  c220->cd(2);
  endf_Cd113ng->Draw();
  c220->cd(3);
  endf_Cd114ng->Draw();

  /*c108b->Divide(1,2);
    c108b->cd(1);
    endf_Cd113ng_clonenew->SetLineColor(kBlack);
    endf_Cd113ng_clonenew->SetLineWidth(2);
    gPad->SetLogx();
    gPad->SetLogy();
    endf_Cd113ng_clonenew->SetTitle("; Neutron Energy (eV); Cross Section [b]");
    endf_Cd113ng_clonenew->GetXaxis()->CenterTitle(true);
    endf_Cd113ng_clonenew->GetYaxis()->CenterTitle(true);
    endf_Cd113ng_clonenew->Draw();
    c108b->cd(2);*/


  //****************calculate self-absorption factors of Cd114, Cd113 and Cd112 using their respective ENDF total cross sections**************

  //ENDF 48-Cd-114(n,t) data
  //ifstream text114Cdnt("/home/kta38/lansce/Analysis/ENDF_Cd114_nt.txt");
  ifstream text114Cdnt("/home/kta38/lansce/Analysis/ENDF8_Cd114_nt.txt");
  if(text114Cdnt.is_open()){
    int linecount = 0;
    while(getline(text114Cdnt,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 11){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  iss >> temp_e1;
 	  iss >> temp_cs1;
	  //getline(iss,temp_e1,',');
	  //getline(iss,temp_cs1,',');
	  Cd114_nt_Energy.push_back(atof(temp_e1.c_str()));
	  Cd114_nt_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill TGraph one point at a time
  for(Int_t i = 0; i < Cd114_nt_Energy.size(); i++){
    endf_Cd114nt->SetPoint(endf_Cd114nt->GetN(),1000000*Cd114_nt_Energy.at(i),Cd114_nt_Count.at(i));
  }
  c200->cd();
  endf_Cd114nt->SetLineColor(kBlue); 
  endf_Cd114nt->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd114nt->Draw();           
  endf_Cd114nt->SetTitle("endf8_Cd114_nt");
  
  //calculate self-absorption factor for Cd114 and use it to fill a TGraph
  for(Int_t i = 0; i < Cd114_nt_Count.size(); i++){
    Cd114_nt_trans.push_back(exp(-thickness_Cd114 * amt_114in114 * Cd114_nt_Count[i] * 1e-24));        //114 scaled by amt of 114 in 114 target 
    Cd114_nt_114_in_113.push_back(exp(-thickness_Cd113 * amt_114in113 * Cd114_nt_Count[i] * 1e-24));   //114 scaled by amt of 114 in 113 target 
    Cd114_nt_114_in_112.push_back(exp(-thickness_Cd112 * amt_114in112 * Cd114_nt_Count[i] * 1e-24));   //114 scaled by amt of 114 in 112 target
  }
  for(Int_t i = 0; i < Cd114_nt_Count.size(); i++){
    endf_Cd114nt_tr->SetPoint(endf_Cd114nt_tr->GetN(),1000000*Cd114_nt_Energy.at(i),Cd114_nt_trans.at(i));
    endftran_Cd114_in_Cd113->SetPoint(endftran_Cd114_in_Cd113->GetN(),1000000*Cd114_nt_Energy.at(i),Cd114_nt_114_in_113.at(i));
    endftran_Cd114_in_Cd112->SetPoint(endftran_Cd114_in_Cd112->GetN(),1000000*Cd114_nt_Energy.at(i),Cd114_nt_114_in_112.at(i));
  }
  c201->cd();
  endf_Cd114nt_tr->SetLineColor(kBlue);
  endf_Cd114nt_tr->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd114nt_tr->Draw();
  endf_Cd114nt_tr->SetTitle("endf_Cd114_nt_Self-Absorption Factor");

  //Draw raw Cd114nt_endf data and transmission on a canvas
  endf_Cd114nt_clone = (TGraph*)endf_Cd114nt->Clone();
  TAxis *endfnt_xaxis = endf_Cd114nt_clone->GetXaxis();
  endfnt_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd114nt_tr_clone = (TGraph*)endf_Cd114nt_tr->Clone();
  TAxis *endftran_xaxis = endf_Cd114nt_tr_clone->GetXaxis();
  endftran_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd114nt_tr_clone->GetHistogram()->SetMaximum(1.05);
  endf_Cd114nt_tr_clone->GetHistogram()->SetMinimum(-0.05);
  
  c202->Divide(1,2);
  c202->cd(1);
  endf_Cd114nt_clone->SetLineColor(kBlack); 
  endf_Cd114nt_clone->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd114nt_clone->SetTitle("; Neutron Energy [eV)];Cross Section [b]");
  endf_Cd114nt_clone->GetXaxis()->CenterTitle(true);
  endf_Cd114nt_clone->GetYaxis()->CenterTitle(true);
  endf_Cd114nt_clone->Draw();  
  c202->cd(2);
  endf_Cd114nt_tr_clone->SetLineColor(kBlue);
  endf_Cd114nt_tr_clone->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd114nt_tr_clone->SetTitle("; Neutron Energy [eV]; Transmission Factor");
  endf_Cd114nt_tr_clone->GetXaxis()->CenterTitle(true);
  endf_Cd114nt_tr_clone->GetYaxis()->CenterTitle(true);
  endf_Cd114nt_tr_clone->Draw();  

  //ENDF 48-Cd-113(n,t) data
  ifstream text113Cdnt("/home/kta38/lansce/Analysis/ENDF_Cd113_nt.txt");
  if(text113Cdnt.is_open()){
    int linecount = 0;
    while(getline(text113Cdnt,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd113_nt_Energy.push_back(atof(temp_e1.c_str()));
	  Cd113_nt_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill TGraph one point at a time
  for(Int_t i = 0; i < Cd113_nt_Energy.size(); i++){
    endf_Cd113nt->SetPoint(endf_Cd113nt->GetN(),Cd113_nt_Energy.at(i),Cd113_nt_Count.at(i));
  }
  c203->cd();
  endf_Cd113nt->SetLineColor(kBlue); 
  endf_Cd113nt->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd113nt->Draw();           
  endf_Cd113nt->SetTitle("endf_Cd113_nt");

  //calculate self-absorption factor for Cd113 and use it to fill a TGraph
  for(Int_t i = 0; i < Cd113_nt_Count.size(); i++){
    Cd113_nt_trans.push_back(exp(-thickness_Cd113 * amt_113in113 * Cd113_nt_Count[i] * 1e-24));       //113 scaled by amt of 113 in 113 target 
    Cd113_nt_113_in_114.push_back(exp(-thickness_Cd114 * amt_113in114 * Cd113_nt_Count[i] * 1e-24));  //113 scaled by amt of 113 in 114 target 
    Cd113_nt_113_in_112.push_back(exp(-thickness_Cd112 * amt_113in112 * Cd113_nt_Count[i] * 1e-24));  //113 scaled by amt of 113 in 112 target
  }
  for(Int_t i = 0; i < Cd113_nt_Count.size(); i++){
    endf_Cd113nt_tr->SetPoint(endf_Cd113nt_tr->GetN(),Cd113_nt_Energy.at(i),Cd113_nt_trans.at(i)); 
    endftran_Cd113_in_Cd114->SetPoint(endftran_Cd113_in_Cd114->GetN(),Cd113_nt_Energy.at(i),Cd113_nt_113_in_114.at(i));
    endftran_Cd113_in_Cd112->SetPoint(endftran_Cd113_in_Cd114->GetN(),Cd113_nt_Energy.at(i),Cd113_nt_113_in_112.at(i));
  }
  c204->cd();
  endf_Cd113nt_tr->SetLineColor(kBlue);
  endf_Cd113nt_tr->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd113nt_tr->Draw();
  endf_Cd113nt_tr->SetTitle("endf_Cd113_nt_Self-Absorption Factor");

  //Draw raw Cd113nt_endf data and transmission on a canvas
  endf_Cd113nt_clone = (TGraph*)endf_Cd113nt->Clone();
  TAxis *endf113nt_xaxis = endf_Cd113nt_clone->GetXaxis();
  endf113nt_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd113nt_tr_clone = (TGraph*)endf_Cd113nt_tr->Clone();
  TAxis *endf113tran_xaxis = endf_Cd113nt_tr_clone->GetXaxis();
  endf113tran_xaxis->SetLimits(lowEnlim,upEnlim);

  c205->Divide(1,2);
  c205->cd(1);
  endf_Cd113nt_clone->SetLineColor(kBlue); 
  endf_Cd113nt_clone->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd113nt_clone->Draw();
  c205->cd(2);
  endf_Cd113nt_tr_clone->SetLineColor(kBlue);
  endf_Cd113nt_tr_clone->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd113nt_tr_clone->Draw();

  //ENDF 48-Cd-112(n,t) data
  ifstream text112Cdnt("/home/kta38/lansce/Analysis/ENDF_Cd112_nt.txt");
  if(text112Cdnt.is_open()){
    int linecount = 0;
    while(getline(text112Cdnt,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd112_nt_Energy.push_back(atof(temp_e1.c_str()));
	  Cd112_nt_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill TGraph one point at a time
  for(Int_t i = 0; i < Cd112_nt_Energy.size(); i++){
    endf_Cd112nt->SetPoint(endf_Cd112nt->GetN(),Cd112_nt_Energy.at(i),Cd112_nt_Count.at(i));
  }
  c206->cd();
  endf_Cd112nt->SetLineColor(kBlue); 
  endf_Cd112nt->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd112nt->Draw();           
  endf_Cd112nt->SetTitle("endf_Cd112_nt");

  //calculate self-absorption factor for Cd112 and use it to fill a TGraph
  for(Int_t i = 0; i < Cd112_nt_Count.size(); i++){
    Cd112_nt_trans.push_back(exp(-thickness_Cd112 * amt_112in112 * Cd112_nt_Count[i] * 1e-24));       //112 scaled by amt of 112 in 112 target 
    Cd112_nt_112_in_114.push_back(exp(-thickness_Cd114 * amt_112in114 * Cd112_nt_Count[i] * 1e-24));  //112 scaled by amt of 112 in 114 target
    Cd112_nt_112_in_113.push_back(exp(-thickness_Cd113 *amt_112in113 * Cd112_nt_Count[i] * 1e-24));   //112 scaled by amt of 112 in 113 target
  }
  for(Int_t i = 0; i < Cd112_nt_Count.size(); i++){
    endf_Cd112nt_tr->SetPoint(endf_Cd112nt_tr->GetN(),Cd112_nt_Energy.at(i),Cd112_nt_trans.at(i)); 
    endftran_Cd112_in_Cd114->SetPoint(endftran_Cd112_in_Cd114->GetN(),Cd112_nt_Energy.at(i),Cd112_nt_112_in_114.at(i));
    endftran_Cd112_in_Cd113->SetPoint(endftran_Cd112_in_Cd113->GetN(),Cd112_nt_Energy.at(i),Cd112_nt_112_in_113.at(i));
  }
  c207->cd();
  endf_Cd112nt_tr->SetLineColor(kBlue);
  endf_Cd112nt_tr->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd112nt_tr->Draw();
  endf_Cd112nt_tr->SetTitle("endf_Cd112_nt_Self-Absorption Factor");

  //Draw raw Cd112ng_endf data and transmission on a canvas
  endf_Cd112nt_clone = (TGraph*)endf_Cd112nt->Clone();
  TAxis *endf112nt_xaxis = endf_Cd112nt_clone->GetXaxis();
  endf112nt_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd112nt_tr_clone = (TGraph*)endf_Cd112nt_tr->Clone();
  TAxis *endf112tran_xaxis = endf_Cd112nt_tr_clone->GetXaxis();
  endf112tran_xaxis->SetLimits(lowEnlim,upEnlim);
  endf_Cd112nt_tr_clone->GetHistogram()->SetMaximum(1.05);
  endf_Cd112nt_tr_clone->GetHistogram()->SetMinimum(-0.05);

  c208->Divide(1,2);
  c208->cd(1);
  endf_Cd112nt_clone->SetLineColor(kBlue); 
  endf_Cd112nt_clone->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd112nt_clone->Draw();
  c208->cd(2);
  endf_Cd112nt_tr_clone->SetLineColor(kBlue);
  endf_Cd112nt_tr_clone->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd112nt_tr_clone->Draw();

  //consituents of Cd114 target
  endf_Cd114nt_tr_clone2 = (TGraph*)endf_Cd114nt_tr_clone->Clone();
  TAxis *endftran_Cd113_in_Cd114_xaxis = endftran_Cd113_in_Cd114->GetXaxis();
  endftran_Cd113_in_Cd114_xaxis->SetLimits(lowEnlim,upEnlim);
  TAxis *endftran_Cd112_in_Cd114_xaxis = endftran_Cd112_in_Cd114->GetXaxis();
  endftran_Cd112_in_Cd114_xaxis->SetLimits(lowEnlim,upEnlim);

  c209->cd();
  gPad->SetLogx();
  endftran_Cd113_in_Cd114->SetLineColor(kRed);
  endftran_Cd113_in_Cd114->SetLineWidth(2);
  endftran_Cd112_in_Cd114->SetLineColor(kGreen);
  endftran_Cd112_in_Cd114->SetLineWidth(2);
  endf_Cd114nt_tr_clone2->Draw();
  endftran_Cd113_in_Cd114->Draw("same");
  endftran_Cd112_in_Cd114->Draw("same");
  endf_Cd114nt_tr_clone2->SetTitle("Self-Absorption Factors (n,t) corresponding to composition of 114Cd target: Blue = 114, Red = 113, Green = 112");

  //consituents of Cd113 target
  endf_Cd113nt_tr_clone2 = (TGraph*)endf_Cd113nt_tr_clone->Clone();
  TAxis *endftran_Cd114_in_Cd113_xaxis = endftran_Cd114_in_Cd113->GetXaxis();
  endftran_Cd114_in_Cd113_xaxis->SetLimits(lowEnlim,upEnlim);
  TAxis *endftran_Cd112_in_Cd113_xaxis = endftran_Cd112_in_Cd113->GetXaxis();
  endftran_Cd112_in_Cd113_xaxis->SetLimits(lowEnlim,upEnlim);

  c210->cd();
  gPad->SetLogx();
  endftran_Cd114_in_Cd113->SetLineColor(kBlue);
  endftran_Cd114_in_Cd113->SetLineWidth(2);
  endf_Cd113nt_tr_clone2->SetLineColor(kRed);
  endf_Cd113nt_tr_clone2->SetLineWidth(2);
  endftran_Cd112_in_Cd113->SetLineColor(kGreen);
  endftran_Cd112_in_Cd113->SetLineWidth(2);
  endf_Cd113nt_tr_clone2->Draw();
  endftran_Cd114_in_Cd113->Draw("same");
  endftran_Cd112_in_Cd113->Draw("same");
  endf_Cd113nt_tr_clone2->SetTitle("Self-Absorption Factors (n,t) corresponding to composition of 113Cd target: Blue = 114, Red = 113, Green = 112");

  //consituents of Cd112 target
  endf_Cd112nt_tr_clone2 = (TGraph*)endf_Cd112nt_tr_clone->Clone();
  TAxis *endftran_Cd114_in_Cd112_xaxis = endftran_Cd114_in_Cd112->GetXaxis();
  endftran_Cd114_in_Cd112_xaxis->SetLimits(lowEnlim,upEnlim);
  TAxis *endftran_Cd113_in_Cd112_xaxis = endftran_Cd113_in_Cd112->GetXaxis();
  endftran_Cd113_in_Cd112_xaxis->SetLimits(lowEnlim,upEnlim);

  c211->cd();
  gPad->SetLogx();
  endftran_Cd114_in_Cd112->SetLineColor(kBlue);
  endftran_Cd114_in_Cd112->SetLineWidth(2);
  endftran_Cd113_in_Cd112->SetLineColor(kRed);
  endftran_Cd113_in_Cd112->SetLineWidth(2);
  endf_Cd112nt_tr_clone2->SetLineColor(kGreen);
  endf_Cd112nt_tr_clone2->SetLineWidth(2);
  endf_Cd112nt_tr_clone2->Draw();
  endftran_Cd114_in_Cd112->Draw("same");
  endftran_Cd113_in_Cd112->Draw("same");
  endf_Cd112nt_tr_clone2->SetTitle("Self-Absorption Factors (n,t) corresponding to composition of 112Cd target: Blue = 114, Red = 113, Green = 112");

  //****************************getting the number of neutrons from yield of beam monitors*************************************
  //read in Li6(n,t) endf data
  ifstream text6Lint("/home/kta38/lansce/Analysis/ENDF_Li6_nt.txt"); //6Li(n,t)
  if(text6Lint.is_open()){
    int linecount = 0;
    while (getline(text6Lint,line)){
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
  for(int i = 0; i < Li6_na_Energy.size(); i++){
    endf_Li6nt->SetPoint(endf_Li6nt->GetN(),Li6_na_Energy.at(i),Li6_na_CS.at(i));
  }
  c300->cd();
  endf_Li6nt->SetLineColor(kBlue); 
  endf_Li6nt->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Li6nt->Draw();           
  endf_Li6nt->SetTitle("endf_Li6_nt");

  //read in U235 endf data from a text file  
  ifstream textU235nf("/home/kta38/lansce/Analysis/ENDF_U235_nf.txt"); //n_totalfission
  if(textU235nf.is_open()){
    int linecount = 0;
    while(getline(textU235nf,line2)){
      if(strcmp(line2.c_str(),"#END")!=0){   //if end was somewhere in the data
	linecount++;
	if(linecount > 6){       //skipping descriptions
	  stringstream iss(line2);
	  string temp1_e1;
	  string temp1_cs1;
	  iss >> temp1_e1;
	  iss >> temp1_cs1;
	  U235_nf_Energy.push_back(atof(temp1_e1.c_str()));
	  U235_nf_CS.push_back(atof(temp1_cs1.c_str()));
	}
      }
    }
  }
  //fill TGraph one point at a time 
  for(int i = 0; i < U235_nf_Energy.size(); i++){
    endf_U235nf->SetPoint(endf_U235nf->GetN(),U235_nf_Energy.at(i),U235_nf_CS.at(i));
  }
  c301->cd();
  endf_U235nf->SetLineColor(kBlue); 
  endf_U235nf->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_U235nf->Draw();           
  endf_U235nf->SetTitle("endf_U235_nf");

  //Li and U beam monitors
  Li6_numofneutrons = (TH1D*)Li6_En_Corrected->Clone("Li6_numofneutrons");
  Li6_numofneutrons->Reset();
  U235_numofneutrons = (TH1D*)U235_En_Corrected->Clone("U235_numofneutrons");
  U235_numofneutrons->Reset();
  
  cout << "Calculate the number of atoms in Li6 and U235 beam monitors..." << endl;  
  N_LiF = ((density_LiF * volume_LiF)/molarmass_LiF) * AvogadroNumber; 
  Double_t Li6_NBM = N_LiF/area_LiF;
  
  area_U235 = TMath::Pi() * radius_U235 * radius_U235;
  N_U235 = (density_U235 * area_U235/molarmass_U235) * AvogadroNumber;
  Double_t U235_NBM = N_U235/area_U235;
  cout<< "N_LiF = "<< N_LiF <<", area_LiF = "<< area_LiF <<", Li6_NBM = "<< Li6_NBM << ", N_U235 = " << N_U235 <<", area_U235 = " << area_U235 <<", U235_NBM = " << U235_NBM << endl;

  vector<Double_t> numofneutronsErrLi6, numofneutronsErrU235;
  for(Int_t i = 0; i < Li6_En_Corrected->GetNbinsX(); i++){
    bincent = Li6_En_Corrected->GetBinCenter(i);
    bincont = Li6_En_Corrected->GetBinContent(i);
    binconterror = Li6_En_Corrected->GetBinError(i);
    endfbincont = endf_Li6nt->Eval(bincent);
    numofneutrons = (bincont/(endfbincont * 1e-24 * Li6_NBM));
    numofneutronsErr = sqrt(bincont)/(endfbincont * 1e-24 * Li6_NBM);
    //numofneutronsErr = sqrt((1/(endfbincont * 1e-24 * Li6_NBM))*(1/(endfbincont * 1e-24 * Li6_NBM))*binconterror*binconterror);
    //Li6_numofneutrons->Fill(bincent,numofneutrons);
    Li6_numofneutrons->SetBinContent(i,numofneutrons);
    //Li6_numofneutrons->SetBinError(i,numofneutronsErr);
    numofneutronsErrLi6.push_back(numofneutronsErr);
    /*if(i >= 500 && i <= 550){
      cout << "bin = " << i << ", bincent = " << bincent << ", bincont = " << bincont << ", error = " << binconterror << ", numofneutrons = " << numofneutrons << ", error = " << numofneutronsErr << endl;
      }*/
  }
  c302->cd();
  Li6_numofneutrons->SetLineColor(kBlue); 
  Li6_numofneutrons->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  Li6_numofneutrons->Draw("hist e1");           
  Li6_numofneutrons->SetTitle("Li6_numofneutrons");

  for(Int_t i = 0; i < U235_En_Corrected->GetNbinsX(); i++){
    bincent = U235_En_Corrected->GetBinCenter(i);
    bincont = U235_En_Corrected->GetBinContent(i);
    binconterror = U235_En_Corrected->GetBinError(i);
    endfbincont = endf_U235nf->Eval(bincent);
    numofneutrons = (bincont/(endfbincont * 1e-24 * U235_NBM));
    numofneutronsErr = sqrt(bincont)/(endfbincont * 1e-24 * U235_NBM);
    //numofneutronsErr = sqrt((1/(endfbincont * 1e-24 * U235_NBM))*(1/(endfbincont * 1e-24 * U235_NBM))*binconterror*binconterror);
    //U235_numofneutrons->Fill(bincent,numofneutrons);
    U235_numofneutrons->SetBinContent(i,numofneutrons);
    //U235_numofneutrons->SetBinError(i,numofneutronsErr);
    numofneutronsErrU235.push_back(numofneutronsErr);
    //if(i >= 500 && i <= 550){
    /*if(i >= 950 && i <= 1060){
      cout << "bin = " << i << ", bincent = " << bincent << ", bincont = " << bincont << ", error = " << binconterror << ", numofneutrons = " << numofneutrons << ", error = " << numofneutronsErr << endl;
      }*/
  }
  c303->cd();
  U235_numofneutrons->SetLineColor(kBlue); 
  U235_numofneutrons->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  U235_numofneutrons->Draw("hist e1");           
  U235_numofneutrons->SetTitle("U235_numofneutrons");

  //normalization factor for 3-5keV region
  TAxis *neutronenergy_axis = Li6_En_Corrected->GetXaxis();
  Energy3keVbin = neutronenergy_axis->FindBin(Energy3keV);
  Energy5keVbin = neutronenergy_axis->FindBin(Energy5keV);
  cout << "Integrate from energy bin " << Energy3keVbin << " to bin " << Energy5keVbin << endl;
  
  integral_Li6 = Li6_numofneutrons->Integral(Energy3keVbin,Energy5keVbin);
  integral_U235 = U235_numofneutrons->Integral(Energy3keVbin,Energy5keVbin);
  norm_factor = integral_Li6/integral_U235;
  cout <<"Integral of Li6_numofneutrons 3-5keV = "<<integral_Li6<<", and for U235_numofneutrons = "<<integral_U235<<", normfactor = "<<norm_factor<<endl<<endl;

  //hNBM
  hNBM = (TH1D*)Li6_En_Corrected->Clone("hNBM");
  hNBM->SetTitle("hNBM");
  hNBM->Reset("M");
  
  for(Int_t i = 0; i < Li6_numofneutrons->GetNbinsX(); i++){
    bincent = Li6_numofneutrons->GetBinCenter(i);
    bincont = Li6_numofneutrons->GetBinContent(i);
    //if(bincent >= 1 && bincent <= 5000){
    if(i <= Energy5keVbin){
      Libincenter.push_back(bincent);
      Libincontent.push_back(bincont);
      /*if(bincent >= 4533.95){
	cout << "Li6 binnum = " << i << ", bincent = " << bincent << ", bincont = " << bincont << endl;
	}*/
    }    
  }
  for(Int_t i = 0; i < U235_numofneutrons->GetNbinsX(); i++){
    bincent = U235_numofneutrons->GetBinCenter(i);
    bincont = U235_numofneutrons->GetBinContent(i);
    //if(bincent > 5000 && bincent <= 1000000){
    if(i > Energy5keVbin){
      Ubincenter.push_back(bincent);
      Ubincontent.push_back(bincont);
      /*if(bincent <= 5514.13){
	cout << "U235 binnum = " << i << ", bincent = " << bincent << ", bincont = " << bincont << endl;
	}*/
    }
  }
  
  //fill the hNBM histogram
  for(Int_t i = 0; i < Libincenter.size(); i++){
    //hNBM->Fill(Libincenter[i],Libincontent[i]);
    hNBM->SetBinContent(i+1,Libincontent[i]);
    hNBM->SetBinError(i+1,numofneutronsErrLi6[i]);
    /*if(Libincenter[i] >= 4533.95){
      cout << "filling Li6 = " << i << ", bincent = " << Libincenter[i] << ", bincont = " << Libincontent[i] << endl;
      }*/
  }
  for(Int_t i = 0; i < Ubincenter.size(); i++){
    //hNBM->Fill(Ubincenter[i],Ubincontent[i] * norm_factor);
    hNBM->SetBinContent(Libincontent.size()+i,Ubincontent[i] * norm_factor);
    hNBM->SetBinError(Libincontent.size()+i,numofneutronsErrU235[i] * norm_factor);
    /*if(i < 20){
      cout << i << " " << (Libincontent.size()+i) << " " << bincent << " " << (Ubincontent[i] * norm_factor) << endl;
      }*/
  }
  c304->cd();
  hNBM->SetLineColor(kBlue); 
  hNBM->SetLineWidth(2);
  gPad->SetLogx();
  //gPad->SetLogy();
  hNBM->Draw("hist e1");           
  hNBM->SetTitle("hNBM");
  
  //normalize hNBM
  hNBM_normalized = (TH1D*)hNBM->Clone("hNBM_normalized");
  hNBM_normalized->SetTitle("hNMB_normalized");
  
  //get bin with highest count between range lowbnd and highbnd and use it to normalize
  Double_t lowbnd = 40.0, highbnd = 200.0, maxbincontent = 0.0, maxbincenter = 0.0, totalbincont = 0.0; //lowbnd = 60.0, highbnd = 100.0,  
  TAxis *EnAxis = hNBM_normalized->GetXaxis();
  Int_t lowbndbin = EnAxis->FindBin(lowbnd);
  Int_t highbndbin = EnAxis->FindBin(highbnd);
  Int_t binmax;

  //for(Int_t i = 0; i < hNBM_normalized->GetNbinsX(); i++){  
  for(Int_t j = lowbndbin; j <= highbndbin; j++){
    Double_t temp = hNBM_normalized->GetBinContent(j);
    totalbincont = totalbincont + temp;
  }
  //}
  totalbincont = totalbincont/(highbndbin - lowbndbin);
  scalefactor = 1/totalbincont;
  
  cout << "num of En bins = " << Li6_En_Corrected->GetNbinsX() << ", low bin = " << lowbndbin << ", high bin = " << highbndbin << ", totalbincont = " << totalbincont << ", number of bins averaged = " << (highbndbin - lowbndbin) << ", scalefactor = " << scalefactor << endl;

  hNBM_normalized->Scale(scalefactor);
  c305->cd();
  hNBM_normalized->SetLineColor(kBlue); 
  hNBM_normalized->SetLineWidth(2);
  gPad->SetLogx();
  hNBM_normalized->GetXaxis()->SetRangeUser(10,4000); // recent 10,4000 //old 1,1000000
  hNBM_normalized->Draw("hist e1"); //hist e1
  //hNBM_normalized->Draw("e2 same");
  
  c10000->cd();

  /*Double_t resE = 386.0;
    Int_t resEBin = Li6_En_Corrected->FindBin()
    Double_t resBinNum1800 = (log10(386)-log10(100))*200 + 861; //861 = bin num of Energy = 100 eV with binning of 1800 total bins (200 bins per decade)  
    Double_t binshftE = resE - pow(10,((((resBinNum1800 -1) - 861)/200) + 2)); //change 1 dependin on num of bins .. if 
    Double_t EperBin = (1000 - 100)/(Li6_En_Corrected->GetNbinsX()/9);  
    Double_t numbinshft = binshftE/EperBin;
    cout << "********* resbin1800 = " << resBinNum1800 <<  ", ***** binshftE = " << binshftE << ", numbinshft = " << numbinshft << ", eperBin = " << EperBin << endl;*/
  
  //shifting energy bins to line up with endf data
  //1800 bins shifted by 2 bins, 3599--3, 5399--3, 7200--4, 8999--5, 10799--6, 12600--6, 14399--7, 16199--8, 18000--9, 19800--9, 21600--10, 23399--11
  hNBM_normalized_shftd = (TH1D*)hNBM_normalized->Clone("hNBM_normalized_shftd");  
  for(Int_t i = 0; i < (hNBM_normalized_shftd->GetNbinsX()-2); i++){
    hNBM_normalized_shftd->SetBinContent(i,hNBM_normalized_shftd->GetBinContent(i+2));
  }
  c306->cd();
  c306->SetLogx();
  hNBM_normalized_shftd->Draw("hist e1");

  //extracting beta
  //read in broadened endf_Cd114_nt data
  ifstream textCd114nt("/home/kta38/lansce/Analysis/ENDF8_Cd114_total_broadened.txt"); 
  //ifstream textCd114nt("/home/kta38/lansce/Analysis/ENDF_Cd114_total_broadened.txt"); 
  //ifstream textCd114nt("/home/kta38/lansce/Analysis/ENDF_Cd114_nt.txt");
  if(textCd114nt.is_open()){
    int linecount = 0;
    while (getline(textCd114nt,line)){
      if(strcmp(line.c_str(),"#END")!=0){   //if end was somewhere in the data
	linecount++;
	if(linecount > 4){       //skipping descriptions
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  iss >> temp_e1;
 	  iss >> temp_cs1;
	  //getline(iss,temp_e1,',');
	  //getline(iss,temp_cs1,',');
	  Cd114_nt_broad_Energy.push_back(atof(temp_e1.c_str()));
	  Cd114_nt_broad_CS.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill TGraph one point at a time, using raw endf data beyound 7980 eV (because there's no data at high energies for endf)
  for(int i = 0; i < Cd114_nt_broad_Energy.size(); i++){
    if(Cd114_nt_broad_Energy[i] <= 7980.0){
      endf_Cd114nt_broad->SetPoint(endf_Cd114nt_broad->GetN(),Cd114_nt_broad_Energy.at(i),Cd114_nt_broad_CS.at(i));
    }
  }
  for(Int_t i = 0; i < Cd114_nt_Energy.size(); i++){
    if(1000000*Cd114_nt_Energy[i] > 7980.0){
      endf_Cd114nt_broad->SetPoint(endf_Cd114nt_broad->GetN(),1000000*Cd114_nt_Energy.at(i),Cd114_nt_Count.at(i));
    }
  }
  c400->cd();
  endf_Cd114nt_broad->SetLineColor(kBlue); 
  endf_Cd114nt_broad->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd114nt_broad->Draw();           
  endf_Cd114nt_broad->SetTitle("endf8_Cd114nt_broadened");
  
  c10000->cd();
 
  //evaluate the counts of endf TGraph at bincenters of histograms and use it to calculate transmission
  //for(Int_t i = 0; i < hNBM_normalized->GetNbinsX(); i++){
  for(Int_t i = 0; i < hNBM_normalized_shftd->GetNbinsX(); i++){
    //Cd114_nt_broad_bincenters.push_back(bincent = hNBM_normalized->GetBinCenter(i));
    Cd114_nt_broad_bincenters.push_back(bincent = hNBM_normalized_shftd->GetBinCenter(i));
    if(bincent <= 7980.0){                                                                  //the broadened endf file does not extend beyound 7830eV, this is done to
      Cd114_nt_broad_CS_aligned.push_back(endfbincont = endf_Cd114nt_broad->Eval(bincent)); //to extend the energy range using the raw endf data
    }
    else{
      Cd114_nt_broad_CS_aligned.push_back(endfbincont = endf_Cd114nt->Eval(bincent));
    }
    Cd114_nt_broad_trans.push_back(exp(-thickness_Cd114 * amt_114in114 * endfbincont * 1e-24)); //exp(-thickness_Cd114 * amt_114in114 * Cd114_nt_Count[i] * 1e-24)
  }
  //fill transmission into a TGraph
  for(Int_t i = 0; i < Cd114_nt_broad_bincenters.size(); i++){
    endf_Cd114nt_broad_trans->SetPoint(endf_Cd114nt_broad_trans->GetN(),Cd114_nt_broad_bincenters.at(i),Cd114_nt_broad_trans.at(i));
  }
  c401->cd();
  endf_Cd114nt_broad_trans->SetLineColor(kRed);
  endf_Cd114nt_broad_trans->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd114nt_broad_trans->Draw();
  endf_Cd114nt_broad_trans->SetTitle("endf8_Cd114nt_broad_transmission");

  //comparing hNBM_normalized and endf_Cd114nt_broad_transmission
  //hNBM_normalizedc1 = (TH1D*)hNBM_normalized->Clone("hNBM_normalized_clone1");
  hNBM_normalizedc1 = (TH1D*)hNBM_normalized_shftd->Clone("hNBM_normalized_clone1");
  endf_Cd114nt_broad_transc1 = (TGraph*)endf_Cd114nt_broad_trans->Clone("endf_Cd114nt_broad_trans_clone1");
  c402->cd();
  gPad->SetLogx();
  hNBM_normalizedc1->Draw("hist");
  endf_Cd114nt_broad_transc1->Draw("same");

  //hNBM_normalizedc2 = (TH1D*)hNBM_normalized->Clone("hNBM_normalized_clone2");
  hNBM_normalizedc2 = (TH1D*)hNBM_normalized_shftd->Clone("hNBM_normalized_clone2");
  endf_Cd114nt_broad_transc2 = (TGraph*)endf_Cd114nt_broad_trans->Clone("endf_Cd114nt_broad_trans_clone2");
  c403->cd();
  gPad->SetLogx();
  hNBM_normalizedc2->GetXaxis()->SetRangeUser(295,535); //295,532; 260,550; 180,1950
  hNBM_normalizedc2->Draw("hist");       //hist e
  endf_Cd114nt_broad_transc2->Draw("same");

  c10000->cd();

  //comparing hNBM_normalized_shftd and endf_Cd114nt_broad_transmission
  c404->cd();
  gPad->SetLogx();
  hNBM_normalized_shftd->GetXaxis()->SetRangeUser(295,535);
  hNBM_normalized_shftd->Draw("hist");
  endf_Cd114nt_broad_transc2->Draw("same");

  c10000->cd();
 
  //finding beta using brute force approach :) did ratio of data to endf transmission and used the value as beta
  hNBM_normalized_brutef = (TH1D*)hNBM_normalizedc2->Clone("hNBM_normalized_brutef");
  for(Int_t i = 0; i < Cd114_nt_broad_trans.size(); i++){
    endf_Cd114nt_broad_brutefbeta->SetPoint(endf_Cd114nt_broad_brutefbeta->GetN(),Cd114_nt_broad_bincenters.at(i),(1-0.185+0.185*Cd114_nt_broad_trans.at(i)));
  }
  c405->cd();
  gPad->SetLogx();
  hNBM_normalized_brutef->Draw("hist");
  endf_Cd114nt_broad_brutefbeta->SetLineColor(kRed);
  endf_Cd114nt_broad_brutefbeta->SetLineWidth(2);
  endf_Cd114nt_broad_brutefbeta->Draw("same");

  c10000->cd();

  //Gaussian fit to check the background*****************
  //hNBM_normalizedc5 = (TH1D*)hNBM_normalized->Clone("hNBM_normalized_expofit");
  hNBM_normalizedc5 = (TH1D*)hNBM_normalized_shftd->Clone("hNBM_normalized_expofit");
  TF1 *expofitfunc = new TF1("expofitfunc","[0]-exp([1]-[2]*x)",340,680);//pol2, expo([0]+[1]*x)+[2], exp([0]+[1]*x), [0]*exp(x/[1]), [0]*exp([1]*x), pol0+expo(1)
  //expofitfunc->SetParameter(0,-1);
  //expofitfunc->SetParameter(1,-1);
  hNBM_normalizedc5->Fit(expofitfunc,"MRQ");
  c406->cd();
  gPad->SetLogx();
  hNBM_normalizedc5->GetXaxis()->SetRangeUser(131,905);
  hNBM_normalizedc5->Draw("hist e1");
  expofitfunc->Draw("same");

  //another beta check
  Double_t maxlow = 375.0, maxhigh = 405.0, betalocbincont = 1e9, betaE = 0.0, fitfuncmaxtr = 0.0, betterbeta = 0.0; //was  maxtransmition = 394.0
  Int_t betaloc, maxlowbin = 0, maxhighbin = 0;  //maxlow = 385.0
  maxlowbin = EnAxis->FindBin(maxlow);
  maxhighbin = EnAxis->FindBin(maxhigh);
  
  for(Int_t i = maxlowbin; i < maxhighbin; i++){
    Double_t temprestran = hNBM_normalizedc5->GetBinContent(i);
    if(temprestran < betalocbincont){
      betalocbincont = temprestran;
      betaloc = i;
      betaE = EnAxis->GetBinCenter(i);
    }
  }
  fitfuncmaxtr = expofitfunc->Eval(betaE);
  //betterbeta = (1 - betalocbincont/fitfuncmaxtr);
  betterbeta = fitfuncmaxtr - betalocbincont;
  //cout<<"background @ max transmission = "<<fitfuncmaxtr<<", bin number @ max transmission = "<<betaloc<<", bincontent @ max transmission = "<<betalocbincont<< ", beta = "<< betterbeta<<endl;
 
  //hNBM_normalized_betterbeta = (TH1D*)hNBM_normalizedc2->Clone("hNBM_normalized_betterbeta");
  hNBM_normalized_betterbeta = (TH1D*)hNBM_normalized_shftd->Clone("hNBM_normalized_betterbeta");
  for(Int_t i = 0; i < Cd114_nt_broad_trans.size(); i++){
    endf_Cd114nt_broad_betterbeta->SetPoint(endf_Cd114nt_broad_betterbeta->GetN(),Cd114_nt_broad_bincenters.at(i),(1-betterbeta+betterbeta*Cd114_nt_broad_trans.at(i)));
  }
  c407->cd();
  gPad->SetLogx();
  hNBM_normalized_betterbeta->Draw("hist");     //hist e
  endf_Cd114nt_broad_betterbeta->SetLineColor(kRed);
  endf_Cd114nt_broad_betterbeta->SetLineWidth(2);
  endf_Cd114nt_broad_betterbeta->Draw("same");

  //fitting linear, 1st laurentzian, 2nd laurentzian, and all combined
  TH1D *hNBM_normalized_Gaussian = (TH1D*)hNBM_normalized_shftd->Clone("hNBM_Normalized_Gaussian");
  hNBM_normalized_Gaussian->GetXaxis()->SetRangeUser(210,610);       //222,476
  
  //step-wise fit:  first linear bckgrnd
  TF1 *linebgnd = new TF1("linebgnd",fitfunc,bckgnd1low,bckgnd2high,2); //*linebgnd = new TF1("linebgnd",LinBackground,215.0,500.0,2);
  linebgnd->SetParameters(1.02,-0.00001);
  hNBM_normalized_Gaussian->Fit("linebgnd","MRQ");
  
  //next linear bckgrnd + first lorentzian
  TF1 *LinearLorent = new TF1("LinearLorent",LinLor,215.,363.,5);  //378
  LinearLorent->FixParameter(0,linebgnd->GetParameter(0));
  LinearLorent->FixParameter(1,linebgnd->GetParameter(1));
  LinearLorent->SetParameter(2,-0.51);
  LinearLorent->SetParameter(3,26.3025);
  LinearLorent->SetParameter(4,337.0);
  //LinearLorent->SetParLimits(4,334.0,338.0);
  hNBM_normalized_Gaussian->Fit("LinearLorent","MRQ");
  
  //finally ...
  TF1 *bkgndnpeaks = new TF1("bkgndnpeaks",fitFunction,215,500,8);
  bkgndnpeaks->FixParameter(0,LinearLorent->GetParameter(0));
  bkgndnpeaks->FixParameter(1,LinearLorent->GetParameter(1));
  bkgndnpeaks->FixParameter(2,LinearLorent->GetParameter(2));
  bkgndnpeaks->FixParameter(3,LinearLorent->GetParameter(3));
  bkgndnpeaks->FixParameter(4,LinearLorent->GetParameter(4));
  bkgndnpeaks->SetParameter(5,-0.20);
  //bkgndnpeaks->SetParLimits(5,-0.001,-0.9);
  bkgndnpeaks->SetParameter(6,4.79469); //(width fixed = 5.5 for 1800 to 5399, and 5.2 for 7200 (~ width of 8900 bins))
  bkgndnpeaks->SetParameter(7,392.5);
  bkgndnpeaks->SetParLimits(7,390.0,394.0); 
  hNBM_normalized_Gaussian->Fit("bkgndnpeaks","MRQ");
  
  //displays fit and calculate beta
  TF1 *lorentz1_linear = new TF1("lorentz1_linear",LinLor,215,600,5);
  lorentz1_linear->SetParameters(LinearLorent->GetParameter(0),LinearLorent->GetParameter(1),LinearLorent->GetParameter(2),LinearLorent->GetParameter(3),LinearLorent->GetParameter(4));
  TF1 *lorentz2_linear = new TF1("lorentz2_linear",LinLor,215,600,5);
  lorentz2_linear->SetParameters(bkgndnpeaks->GetParameter(0),bkgndnpeaks->GetParameter(1),bkgndnpeaks->GetParameter(5),bkgndnpeaks->GetParameter(6),bkgndnpeaks->GetParameter(7));
  
  TF1 *linearonly = new TF1("linearonly", LinBackground, 215,600,2);
  linearonly->SetParameters(linebgnd->GetParameter(0),linebgnd->GetParameter(1));
  TF1 *lorentz1only = new TF1("lorentz1only",LorentzianPeaks,215.,600.,3);
  lorentz1only->SetParameters(bkgndnpeaks->GetParameter(2),bkgndnpeaks->GetParameter(3),bkgndnpeaks->GetParameter(4));
  TF1 *lorentz2only = new TF1("lorentz2only",LorentzianPeaks,215.,600.,3);
  lorentz2only->SetParameters(bkgndnpeaks->GetParameter(5),bkgndnpeaks->GetParameter(6),bkgndnpeaks->GetParameter(7));

  Double_t centroid_1stpk = bkgndnpeaks->GetParameter(4);
  Double_t centroid_2stpk = bkgndnpeaks->GetParameter(7);
  Double_t centroid_2stpkErr = bkgndnpeaks->GetParError(7);
  Double_t Width_2nd_pk = bkgndnpeaks->GetParameter(6);
  Double_t Width_2nd_pkErr = bkgndnpeaks->GetParError(6);

  Double_t linearbckgrnd = linearonly->Eval(centroid_2stpk);
  Double_t lorentz1bckgrnd = lorentz1only->Eval(centroid_2stpk);
  Double_t lorentz2bckgrnd = lorentz2only->Eval(centroid_2stpk);
  Double_t value_of_totalfunc = bkgndnpeaks->Eval(centroid_2stpk);
  Double_t bettah = linearbckgrnd + lorentz1bckgrnd - value_of_totalfunc;
  Double_t bettahError = ((bkgndnpeaks->Eval(centroid_2stpk+centroid_2stpkErr)) - (bkgndnpeaks->Eval(centroid_2stpk-centroid_2stpkErr)));

  hNBM_normalized_Gaussian->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy [eV]; Attenuation Correction Factor (fa)");
  hNBM_normalized_Gaussian->GetXaxis()->CenterTitle(true);
  hNBM_normalized_Gaussian->GetYaxis()->CenterTitle(true);
  c408->cd();
  //hNBM_normalized_Gaussian->Draw("e");
  hNBM_normalized_Gaussian->Draw("hist");

  //linebgnd->SetLineColor(28); //28
  //linebgnd->SetLineWidth(2);
  LinearLorent->SetLineColor(kYellow);
  LinearLorent->SetLineWidth(3);
  linearonly->SetLineColor(kViolet);  //49
  linearonly->SetLineWidth(3); 
  lorentz1_linear->SetLineColor(kGreen);
  lorentz1_linear->SetLineWidth(3);
  lorentz2_linear->SetLineColor(kBlack);
  lorentz2_linear->SetLineWidth(3);
  bkgndnpeaks->SetLineColor(kRed); 
  bkgndnpeaks->SetLineWidth(3);

  //linebgnd->Draw("same");
  //LinearLorent->Draw("same");
  bkgndnpeaks->Draw("same");
  linearonly->Draw("same");    
  lorentz1_linear->Draw("same");
  lorentz2_linear->Draw("same");

  cout << "linear bkgnd @ pxn of 2nd peak = " << linearbckgrnd << ", centroid 1st peak = " << centroid_1stpk << ", 1st peak @ pxn of 2nd peak = " << lorentz1bckgrnd << ", centroid 2nd peak = " << centroid_2stpk << ", error = " << centroid_2stpkErr << ", 2nd peak width = " << Width_2nd_pk << ", width error = " << Width_2nd_pkErr << ", 2nd peak @ its pxn = " << value_of_totalfunc << endl << "******* beta = " << bettah << ", ******* beta check = " << -(2*bkgndnpeaks->GetParameter(5))/(TMath::Pi()*Width_2nd_pk) << ", beta check % error = " << Width_2nd_pkErr/Width_2nd_pk << endl << endl;

  //changing bin numbers and checking its impact on beta
  TF1 *transmisssionfit = new TF1("transmisssionfit","pol0",13500.,24025.37);//8434.44,24025.37
  TF1 *transmisssionfitdraw = new TF1("transmisssionfitdraw","pol0",8434.44,24025.37);
  TF1 *transmisssionfit2 = new TF1("transmisssionfit","pol0",8434.44,24025.37);
  Double_t ave_beta = 0.0, ave_betaErr = 0.0, dffrncs = 0.0, sumofdffrncs = 0.0, ave_betaError = 0.0;

  //with binning uncertainty
  //vector<Int_t> binnumbers = {1800, 3599, 5399, 7200, 8999, 10799, 12600, 14399, 16199, 18000, 19800, 21600, 23399}; 
  //vector<Double_t> valueofbeta = {0.120142, 0.128491, 0.129655, 0.133164, 0.132148, 0.137863, 0.132615, 0.137535, 0.139044, 0.133262, 0.135589, 0.13230, 0.133808}; 

  //without binning uncertainty: for 1800 to 7200 bins, the width of the 2nd lorentzian was fixed so root doesn't give width error
  //however, since the error is around 0.28%, I'll put that error on the fits without error 
  vector<Int_t> binnumbers = {1800, 3599, 5399, 7200, 8999, 10799, 12600, 14399, 16199, 18000, 19800, 21600, 23399}; 
  vector<Double_t> valueofbeta = {0.119898, 0.128019, 0.129469, 0.131172, 0.132157, 0.137900, 0.132641, 0.137565, 0.139083, 0.133268, 0.135641, 0.132325, 0.133836};
  vector<Double_t> valueofbetaErr = {0.00290000, 0.00290000, 0.00290000, 0.00290000, 0.00272208911, 0.00293800411, 0.00286922486, 0.00291463998, 0.00289043218, 0.00276091538, 0.00299719064, 0.00287584568, 0.00289183865};
  
  for(Int_t i = 0; i < binnumbers.size(); i++){
    beta_vs_numofbins->SetPoint(i,binnumbers.at(i),valueofbeta.at(i));
    beta_vs_numofbins->SetPointError(i,0,valueofbetaErr.at(i));
  }
  beta_vs_numofbins->SetTitle("beta vs number of bins; number of bins; beta");
  beta_vs_numofbins->GetXaxis()->CenterTitle(true);
  beta_vs_numofbins->GetYaxis()->CenterTitle(true);

  beta_vs_numofbins->Fit(transmisssionfit,"MRQ");
  //Double_t getfitpar = transmisssionfit->GetParameter(0); //>SetParameter(0,-1);
  transmisssionfitdraw->SetParameter(0,transmisssionfit->GetParameter(0));
  c500->cd();
  beta_vs_numofbins->SetMarkerStyle(kFullTriangleUp);
  beta_vs_numofbins->SetMarkerSize(2);
  beta_vs_numofbins->GetHistogram()->SetMinimum(0.10);
  beta_vs_numofbins->GetHistogram()->SetMaximum(0.15);
  beta_vs_numofbins->Draw("AP");
  transmisssionfit->Draw("same");
  transmisssionfitdraw->Draw("same");
  
  //calculate error/standard deviation and fill histogram of betas
  //histogram of betas is used for fit ave beta fit is used to see how hist standard deviation compares with calculated standard deviation and fit error 
  ave_beta = transmisssionfit->GetParameter(0); 
  ave_betaErr = transmisssionfit->GetParError(0);
  for(Int_t i = 4; i < valueofbeta.size(); i++){
    dffrncs = pow((ave_beta - valueofbeta[i]),2);
    sumofdffrncs += dffrncs;
    //cout << "valueofbeta = " << valueofbeta[i] << ", dffrncs = " << dffrncs << ", sumofdffrncs = " << sumofdffrncs << endl; 
    hbetas->Fill(valueofbeta[i]);
  }
  ave_betaError = sqrt(sumofdffrncs/(valueofbeta.size()-4));

  //fill beta histogram
  c501->cd();
  hbetas->Draw();
  //cout << "average beta = " << ave_beta << ", error from fit = " << ave_betaErr << ", calculated standard deviation = " << ave_betaError << ", histogram standard deviation = " << hbetas->GetStdDev() << endl; 
  cout << "average beta = " << ave_beta << ", error = " << ave_betaError << endl;

  //transmission plot with error: this part of code was used to put standard deviation/fit error and try fit; no longer needed  
  /*/vector<Double_t> tranerror = {transerr,transerr,transerr,transerr,transerr,transerr,transerr,transerr,transerr,transerr,transerr,transerr,transerr};
    vector<Double_t> tranerror = {0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25};
    for(Int_t i = 0; i < binnumbers.size(); i++){
    beta_vs_numofbins2->SetPoint(i,binnumbers.at(i),valueofbeta.at(i));
    beta_vs_numofbins2->SetPointError(i,0,0.5*tranerror.at(i));
    }
    beta_vs_numofbins2->SetTitle("beta vs number of bins; number of bins; beta");
    beta_vs_numofbins2->GetXaxis()->CenterTitle(true);
    beta_vs_numofbins2->GetYaxis()->CenterTitle(true);

    beta_vs_numofbins2->Fit(transmisssionfit2,"MRQ");
    c502->cd();
    beta_vs_numofbins2->SetMarkerStyle(kFullTriangleUp);
    beta_vs_numofbins2->SetMarkerSize(2);
    beta_vs_numofbins2->GetHistogram()->SetMinimum(0.100);
    beta_vs_numofbins2->GetHistogram()->SetMaximum(0.160);
    beta_vs_numofbins2->Draw("AP");
    transmisssionfit2->Draw("same");  
    cout << endl << "transmission factor = " << transmisssionfit2->GetParameter(0) << ", error = " << transmisssionfit2->GetParError(0) << ", percentage error = " << transmisssionfit2->GetParError(0)/transmisssionfit2->GetParameter(0) << endl;*/
  
  
  //calculate transmission factor
  Double_t cs_uncert = 0.0625;  //joseph McCabe, A.B. Smith, and J.W. Meadows; Evaluated Nuclear Data Files for the Naturally-Occurring Isotopes of Cd ANL/NDM-129
  vector<Double_t> transmfactor,transmfactorError;
  Double_t transmissionfac = 0.0, transmissionfacErr = 0.0;
  
  for(Int_t i = 0; i < Cd114_nt_broad_trans.size(); i++){
    transmissionfac = (1 - ave_beta + ave_beta * Cd114_nt_broad_trans[i]);
    //transmissionfacErr = sqrt(pow(ave_betaError,2)*(1 + pow(Cd114_nt_broad_trans[i],2)) + pow((ave_beta*mass_Cd114*AvogadroNumber*1e-24/(molarmass_Cd114*TMath::Pi()*radius_Cd114*radius_Cd114)),2)*pow(Cd114_nt_broad_trans[i],2)*(pow(amt_114in114,2)*pow(cs_uncert,2) + pow(Cd114_nt_broad_CS_aligned[i],2)*pow(error_amt_114in114,2)));    
    transmissionfacErr = sqrt(pow(ave_betaError,2)*(1 + pow(Cd114_nt_broad_trans[i],2)) + pow((ave_beta*AvogadroNumber*1e-24/(molarmass_Cd114*TMath::Pi()*radius_Cd114*radius_Cd114)),2)*pow(Cd114_nt_broad_trans[i],2)*(pow((mass_Cd114*amt_114in114),2)*pow(cs_uncert,2) + pow((Cd114_nt_broad_CS_aligned[i]*amt_114in114),2)*pow(err_mass_Cd114,2) + pow((mass_Cd114*Cd114_nt_broad_CS_aligned[i]),2)*pow(error_amt_114in114,2)));

    transmfactor.push_back(transmissionfac);
    transmfactorError.push_back(transmissionfacErr);
  }
  for(Int_t i = 1; i < transmfactor.size(); i++){
    transmission_factor->SetPoint((i-1),Cd114_nt_broad_bincenters.at(i),transmfactor.at(i));
    transmission_factor->SetPointError((i-1),0,transmfactorError.at(i));
  }
  hNBM_normalized_betterbeta->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy [eV]; fa");
  //hNBM_normalized_betterbeta->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy (eV); Attenuation Correction Factor (fa)");
  hNBM_normalized_betterbeta->GetXaxis()->CenterTitle(true);
  hNBM_normalized_betterbeta->GetYaxis()->CenterTitle(true);
  //transmission_factor->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy (eV); Attenuation Correction Factor (fa)");
  transmission_factor->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy [eV]; fa");
  transmission_factor->GetXaxis()->CenterTitle(true);
  transmission_factor->GetYaxis()->CenterTitle(true);
  transmission_factor->GetXaxis()->SetLimits(0.20,1000000);
  c502->cd();
  gPad->SetLogx();
  transmission_factor->SetLineColor(kRed);
  transmission_factor->SetLineWidth(2);
  //transmission_factor->Draw("AC");
  transmission_factor->Draw();
  //hNBM_normalized_betterbeta->Draw("e");
  //transmission_factor->Draw("same");


  //rebinned transmission
  hNBM_normalized_shftd_rebinned = (TH1D*)hNBM_normalized_shftd->Clone("hNBM_normalized_shftd_rebinned");
  hNBM_normalized_shftd_rebinned->RebinX(highenfactor3);
  //hNBM_normalized_shftd_rebinned->RebinX(20);
  hNBM_normalized_shftd_rebinned->SetNameTitle("hNBM_normalized_shftd_rebinned","hNBM_normalized_shftd_rebinned");
  //hNBM_normalized_betterbeta_rebinned = (TH1D*)hNBM_normalized_shftd_rebinned->Clone("hNBM_normalized_shftd_rebinned");
  //hNBM_normalized_betterbeta_rebinned->SetNameTitle("hNBM_normalized__rebinned","hNBM_normalized_shftd_rebinned");

  for(Int_t i = 0; i < hNBM_normalized_shftd_rebinned->GetNbinsX(); i++){
    Cd114_nt_broad_bincenters_rebinned.push_back(bincent = hNBM_normalized_shftd_rebinned->GetBinCenter(i));
    if(bincent <= 7980.0){
      Cd114_nt_broad_CS_aligned_rebinned.push_back(endfbincont = endf_Cd114nt_broad->Eval(bincent));
    }
    else{
      Cd114_nt_broad_CS_aligned_rebinned.push_back(endfbincont = endf_Cd114nt->Eval(bincent));
    }
    Cd114_nt_broad_trans_rebinned.push_back(exp(-thickness_Cd114 * amt_114in114 * endfbincont * 1e-24));
  }
  //fill transmission into a TGraph
  for(Int_t i = 0; i < Cd114_nt_broad_bincenters_rebinned.size(); i++){
    endf_Cd114nt_broad_trans_rebinned->SetPoint(endf_Cd114nt_broad_trans_rebinned->GetN(),Cd114_nt_broad_bincenters_rebinned.at(i),Cd114_nt_broad_trans_rebinned.at(i));
  }
  c600->cd();
  endf_Cd114nt_broad_trans_rebinned->SetLineColor(kRed);
  endf_Cd114nt_broad_trans_rebinned->SetLineWidth(2);
  gPad->SetLogx();
  endf_Cd114nt_broad_trans_rebinned->Draw();
  endf_Cd114nt_broad_trans_rebinned->SetTitle("endf8_Cd114nt_broad_transmission_rebinned");

  //transmission factor rebinned
  vector<Double_t> transmfactor_rebinned,transmfactorError_rebinned;  
  for(Int_t i = 0; i < Cd114_nt_broad_trans_rebinned.size(); i++){
    transmissionfac = (1 - ave_beta + ave_beta * Cd114_nt_broad_trans_rebinned[i]);    
    transmissionfacErr = sqrt(pow(ave_betaError,2)*(1 + pow(Cd114_nt_broad_trans_rebinned[i],2)) + pow((ave_beta*AvogadroNumber*1e-24/(molarmass_Cd114*TMath::Pi()*radius_Cd114*radius_Cd114)),2)*pow(Cd114_nt_broad_trans_rebinned[i],2)*(pow((mass_Cd114*amt_114in114),2)*pow(cs_uncert,2) + pow((Cd114_nt_broad_CS_aligned_rebinned[i]*amt_114in114),2)*pow(err_mass_Cd114,2) + pow((mass_Cd114*Cd114_nt_broad_CS_aligned_rebinned[i]),2)*pow(error_amt_114in114,2)));

    transmfactor_rebinned.push_back(transmissionfac);
    transmfactorError_rebinned.push_back(transmissionfacErr);
  }
  for(Int_t i = 1; i < transmfactor_rebinned.size(); i++){
    transmission_factor_rebinned->SetPoint((i-1),Cd114_nt_broad_bincenters_rebinned.at(i),transmfactor_rebinned.at(i));
    transmission_factor_rebinned->SetPointError((i-1),0,transmfactorError_rebinned.at(i));
  }
  transmission_factor_rebinned->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy [eV]; fa");
  transmission_factor_rebinned->GetXaxis()->CenterTitle(true);
  transmission_factor_rebinned->GetYaxis()->CenterTitle(true);
  transmission_factor_rebinned->GetXaxis()->SetLimits(0.20,1000000);
  c602->cd();
  gPad->SetLogx();
  transmission_factor_rebinned->SetLineColor(kRed);
  transmission_factor_rebinned->SetLineWidth(2);
  transmission_factor_rebinned->Draw();






  /*transmission_factor->SetTitle("Attenuation Correction Factor vs Neutron Energy; Neutron Energy [eV]; fa");
  transmission_factor->GetXaxis()->CenterTitle(true);
  transmission_factor->GetYaxis()->CenterTitle(true);
  transmission_factor->GetXaxis()->SetLimits(0.20,1000000);
  c502->cd();
  gPad->SetLogx();
  transmission_factor->SetLineColor(kRed);
  transmission_factor->SetLineWidth(2);
  //transmission_factor->Draw("AC");
  transmission_factor->Draw();
  //hNBM_normalized_betterbeta->Draw("e");
  //transmission_factor->Draw("same");*/












  cout << endl<< "Transmission factor as a function of neutron energies has been calculated ..." << endl;

  //clonning beta fit to be passed from main to other sub codes
  transmissionfactor = (TGraphErrors*)transmission_factor->Clone("transmissionfactor");
  transmissionfactor_rebinned = (TGraphErrors*)transmission_factor_rebinned->Clone("transmissionfactor_rebinned");
  
  fout->cd();
  Li6_En_Corrected->Write();
  U235_En_Corrected->Write();
  c100->Write();
  c101->Write();
  c102->Write();
  c103->Write();
  c104->Write();
  
  c106->Write();
  c107->Write();
  c108->Write();
  c108b->Write();
  c110->Write();
  c111->Write();
  c112->Write();
  c111b->Write();

  c114->Write();
  c115->Write();
  c116->Write();

  c200->Write();
  c201->Write();
  c202->Write();
  c203->Write();
  c204->Write();
  c205->Write();
  c206->Write();
  c207->Write();
  c208->Write();
  c209->Write();
  c210->Write();
  c211->Write();
  c220->Write();

  c300->Write();
  c301->Write();
  Li6_numofneutrons->Write();
  c302->Write();
  U235_numofneutrons->Write();
  c303->Write();
  hNBM->Write();
  c304->Write();
  hNBM_normalized->Write();
  c305->Write();
  c306->Write();
  hNBM_normalized_shftd->Write();

  c400->Write();
  c401->Write();
  c402->Write();
  c403->Write();
  c404->Write();
  c405->Write();
  c406->Write();
  c407->Write();
  c408->Write();

  c500->Write();
  hbetas->Write();
  c501->Write();
  c502->Write();
  //htransmissionfactor->Write();
  //c503->Write();

  hNBM_normalized_shftd_rebinned->Write();
  c600->Write();
  c602->Write();


  fout->Write();
  //transmission->close();
}
