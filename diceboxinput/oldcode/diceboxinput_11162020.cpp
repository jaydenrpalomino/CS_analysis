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
  
  TH3D *hEn_Etot_Mcl,*hCd114,*hCd113,*hCd112,*hCd111,*hCd110;
  TH2D *hGammaCalib,*hEsum_En,*hGammaCalib2,*hCd114_Esum_En,*hCd113_Esum_En;
  TH1D *hdetthreshold,*hdetthreshold2;
  TH1D *hEn;
  TH1D *hCd114_143eV;

  TCanvas *c1 = new TCanvas("hGammaCalib");
  TCanvas *c2 = new TCanvas();

  //x-axis range 
  Double_t lowEsum = 0.0,UpEsum = 0.25,bincontentt = 0.0; 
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
  Double_t bincenter,hardware_threshold;
  for(Int_t i = 0; i < hGammaCalib2->GetNbinsY(); i++){
    hdetthreshold2 = hGammaCalib2->ProjectionX(Form("threshold_%d",i),i,i);
    for(Int_t j = 1; j <= hdetthreshold2->GetNbinsX(); j++){
      bincontentt = hdetthreshold2->GetBinContent(j);
      bincenter = hdetthreshold2->GetBinCenter(j);
      if(bincontentt >= 10){
	//cout << "threshold of detector " << i << " at bin " << j << " is " << bincenter << "MeV" << endl;
	hardware_threshold = bincenter;
	break;
      }
    }
  }
  cout << endl << "Lowest hardware threshold = " << hardware_threshold << "MeV" << endl;

  //*******************resolution
  

  //*******************calibration


  //*******************Multi-Step Cascade
  Double_t lowesumcut = 6.0, upesumcut = 9.5, lowCd114_143 = 142.54, upCd114_143 = 143.60;
  Int_t bin6MeV, bin9pt5MeV,binlow143,binup143;
  hEn_Etot_Mcl = (TH3D*)f1->Get("En_Etot_Mcl");
  hEn_Etot_Mcl->GetZaxis()->SetRangeUser(3,20);
  hEsum_En = (TH2D*)hEn_Etot_Mcl->Project3D("yx");
  
  TAxis *neutroneaxis =  hEn_Etot_Mcl->GetXaxis();
  TAxis *esumaxis =  hEn_Etot_Mcl->GetYaxis();
  binlow143 = neutroneaxis->FindBin(lowCd114_143);
  binup143 = neutroneaxis->FindBin(binup143);

  bin6MeV = esumaxis->FindBin(lowesumcut);
  bin9pt5MeV = esumaxis->FindBin(upesumcut);
  hEn = hEn_Etot_Mcl->ProjectionX("hEn",bin6MeV,bin9pt5MeV);

  //get 143eV peak
  hCd114 = (TH3D*)f1->Get("En_Ecl_Mcl_ESum_Gated_0");
  //hCd114->GetZaxis()->SetRangeUser(2,2);
  hCd114_Esum_En = (TH2D*)hCd114->Project3D("yx");
  hCd114_143eV = hEn_Etot_Mcl->ProjectionY("hCd114_143eV",binlow143,binup143);
  

  hCd113 = (TH3D*)f1->Get("En_Ecl_Mcl_ESum_Gated_1");
  hCd113_Esum_En = (TH2D*)hCd113->Project3D("yx");

  hCd112 = (TH3D*)f1->Get("En_Ecl_Mcl_ESum_Gated_2");

  hCd111 = (TH3D*)f1->Get("En_Ecl_Mcl_ESum_Gated_3");

  hCd110 = (TH3D*)f1->Get("En_Ecl_Mcl_ESum_Gated_4");



 
  


  fout->cd();
 
  hGammaCalib->Write();
  /*for(Int_t i = 0; i < detectors.size(); i++){
    detectors[i]->Write();
    }*/
  hEn_Etot_Mcl->Write();
  hEsum_En->Write();
  hEn->Write();

  hCd114->Write();
  hCd114_Esum_En->Write();
  hCd114_143eV->Write();
 
  hCd113->Write();
  hCd113_Esum_En->Write();

  hCd112->Write();
  hCd111->Write();
  hCd110->Write();








  
  fout->Write();
 }
