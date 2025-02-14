#include <iostream>
using namespace std;

#include <iostream>
#include "TH1.h"
#include "TF1.h"
#include "TH2.h"
#include "TF2.h"
#include "TH3.h"
#include "TTree.h"
#include "TPad.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"

   

void diceboxinput(){
  
  TH3D *hCd114,*hCd113,*hCd112,*hCd111,*hCd110;
  TH2D *hGammaCalib,*hGammaCalib2,*hCd114_Esum_En;
  TH1D *hdetthreshold;

  TCanvas *c1 = new TCanvas("hGammaCalib");
  TCanvas *c2 = new TCanvas();

  //x-axis range 
  Double_t lowEsum = 0.0,UpEsum = 0.25; 
  Int_t firstdetector,lastdetector;

  vector<TCanvas*> detectors;
  vector<TH2D*> EsumvsEn114;

  //output file
  TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/dicebox.root ","RECREATE");
  //Cd114 input file
  TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Stage1_Histograms_Run_108043_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //Na22 input file
  TFile *f2 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Stage1_Histograms_Run_107981_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //******************for detector threshold, get hGammaCalib histogram for Na22
  hGammaCalib = (TH2D*)f1->Get("hGammaCalib");
  c1->cd();
  hGammaCalib->Draw("colz");
  hGammaCalib2 = (TH2D*)hGammaCalib->Clone("hGammaCalib2");
  
  //project detectors to show the threshold of each
  for(Int_t i = 0; i < hGammaCalib2->GetNbinsY(); i++){
    c2 = new TCanvas(Form("detectornum_%d",i));
    detectors.push_back(c2);
  }  
  
  for(Int_t i = 0; i < hGammaCalib2->GetNbinsY(); i++){
    detectors[i]->cd();
    //gPad->SetLogy();
    hdetthreshold = hGammaCalib2->ProjectionX(Form("detectornum_%d",i),i,i); 
    hdetthreshold->GetXaxis()->SetRangeUser(lowEsum,UpEsum);
    hdetthreshold->Draw();
  }
 
  //*******************resolution
  

  //*******************calibration


  //*******************Multi-Step Cascade
  hCd114 = (TH3D*)f1->Get("En_Ecl_Mcl_ESum_Gated_0");
  for(Int_t i = 0; i < hCd114->GetNbinsX(); i++){
    //EsumvsEn114.push_back((TH2D*)hCd114->Project3D(Form("EsumvsEn114_%d",i));
    EsumvsEn114.push_back(hCd114_Esum_En = (TH2D*)hCd114->Project3D("zy"));
  }

  hCd113 = (TH3D*)f2->Get("En_Ecl_Mcl_ESum_Gated_1");

  hCd112 = (TH3D*)f2->Get("En_Ecl_Mcl_ESum_Gated_2");

  hCd111 = (TH3D*)f2->Get("En_Ecl_Mcl_ESum_Gated_3");

  hCd110 = (TH3D*)f2->Get("En_Ecl_Mcl_ESum_Gated_4");


 
  


  fout->cd();
 
  hGammaCalib->Write();
  for(Int_t i = 0; i < detectors.size(); i++){
    detectors[i]->Write();
  }
  hCd114->Write();
  for(Int_t i = 0; i < EsumvsEn114.size(); i++){
    EsumvsEn114[i]->Write();
  }
  hCd113->Write();
  hCd112->Write();
  hCd111->Write();
  hCd110->Write();








  
  fout->Write();
 }
