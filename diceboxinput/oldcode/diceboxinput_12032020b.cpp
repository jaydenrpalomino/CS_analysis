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
  
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  //TCanvas *c2 = new TCanvas();
  TCanvas *c3 = new TCanvas("hGammaCalib_Cd114");
  TCanvas *c4 = new TCanvas("hGammaCalib_PuBe");
  vector<TCanvas*> detectors;

  TH3D *hEn_Ecl_M,*hEn_Ecl_M2,*hEn_Ecl_M3,*hEn_Ecl_M420;
  TH2D *hGammaCalib_Na22,*hGammaCalib2_Na22,*hGammaCalib_Cd114,*hGammaCalib2_Cd114,*hGammaCalib_PuBe;
  TH2D *hEcl_En,*hEcl_En2,*hEcl_En3,*hEcl_En420;
  TH1D *hdetthreshold_Na22,*hdetthreshold2_Na22,hdetthreshold_Cd114,*hdetthreshold2_Cd114;
  //vector<TH3D*> En_Ecl_Mcl,En_Ecl_Mult2,En_Ecl_Mult3,En_Ecl_Mult420; 
  //vector<TH2D*> Ecl_En,Ecl_En2,Ecl_En3,Ecl_En420;
  //vector<TH1D*> Cd114_ng,Cd113_ng,Cd112_ng;
  vector<TH3D*> Cd114_En_Ecl_Mcl,Cd114_En_Ecl_Mult2,Cd114_En_Ecl_Mult3,Cd114_En_Ecl_Mult420; 
  vector<TH2D*> Cd114_Ecl_En,Cd114_Ecl_En2,Cd114_Ecl_En3,Cd114_Ecl_En420;
  vector<TH1D*> Cd114_ng,Cd113_ng,Cd112_ng;

  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Int_t firstdetector,lastdetector;
  vector<Double_t> Cd114lowbound = {55.89,118.89,225.67,388.70};
  vector<Double_t> Cd114upbound = {56.91,121.06,227.69,395.01};
  vector<Double_t> Cd113lowbound = {63.06,107.73,142.36,157.91,192.06,214.41,260.31,268.59};
  vector<Double_t> Cd113upbound = {64.29,108.89,143.69,159.45,193.55,215.93,261.76,270.04};
  vector<Double_t> Cd112lowbound = {66.21,82.03,225.04};
  vector<Double_t> Cd112upbound = {67.17,83,78,227.47};
  vector<Int_t> Cd114histEn = {56,120,226,391};
  vector<Int_t> Cd113histEn = {63,108,143,158,192,215,261,269};
  vector<Int_t> Cd112histEn = {66,83,226};
  vector<Int_t> Cd114lowbins, Cd114upbins,Cd113lowbins,Cd113upbins,Cd112lowbins, Cd112upbins; 

  //output file
  TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/dicebox.root ","RECREATE");

  //Na22 input file with both Energy_Threshold and HAVE_Threshold set to zero
  TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Na22_107980_107982__108563_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Cd114 input file with both Energy_Threshold and HAVE_Threshold set to zero 
  TFile *f2 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Cd114_108038_108048_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //PuBe input file with Energy_Threshold = 0.15 and HAVE_Threshold
  TFile *f3 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_PuBe_107973_107975_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Cd114 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  TFile *f4 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Cd114_108588_108598_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //******************for detector threshold, get hGammaCalib histogram for Na22
  hGammaCalib_Na22 = (TH2D*)f1->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Na22->SetTitle("hGammaCalib_Na22");
  c1->cd();
  hGammaCalib_Na22->Draw("colz");
  hGammaCalib2_Na22 = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  
  /*//project detectors to show the threshold of each
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    c2 = new TCanvas(Form("detectornum_%d",i));
    detectors.push_back(c2);
  }    
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    detectors[i]->cd();
    //gPad->SetLogy();
    hdetthreshold_Na22 = hGammaCalib2->ProjectionX(Form("detectornum_%d",i),i,i); 
    hdetthreshold_Na22->GetXaxis()->SetRangeUser(lowEsum,UpEsum);
    hdetthreshold_Na22->Draw();
    }*/
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    hdetthreshold2_Na22 = hGammaCalib2_Na22->ProjectionX(Form("Na_threshold_%d",i),i,i);
    for(Int_t j = 1; j <= hdetthreshold2_Na22->GetNbinsX(); j++){
      bincontentt = hdetthreshold2_Na22->GetBinContent(j);
      bincenter = hdetthreshold2_Na22->GetBinCenter(j);
      binlowedge = hdetthreshold2_Na22->GetBinLowEdge(j);
      if(bincontentt >= 10){
	//cout << "threshold of detector " << i << " at bin " << j << " is " << binlowedge << "MeV" << endl;
	hardware_threshold = binlowedge;
	break;
      }
    }
  }

  hGammaCalib_Cd114 = (TH2D*)f2->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Cd114->SetTitle("hGammaCalib_Cd114");
  c3->cd();
  hGammaCalib_Cd114->Draw("colz");
  hGammaCalib2_Cd114 = (TH2D*)hGammaCalib_Cd114->Clone("hGammaCalib2_Cd114");

  for(Int_t i = 0; i < hGammaCalib2_Cd114->GetNbinsY(); i++){
    hdetthreshold2_Cd114 = hGammaCalib2_Cd114->ProjectionX(Form("Cd_threshold_%d",i),i,i);
    for(Int_t j = 1; j <= hdetthreshold2_Cd114->GetNbinsX(); j++){
      bincontentt2 = hdetthreshold2_Cd114->GetBinContent(j);
      bincenter2 = hdetthreshold2_Cd114->GetBinCenter(j);
      binlowedge2 = hdetthreshold2_Cd114->GetBinLowEdge(j);
      if(bincontentt2 >= 10){
	//cout << "threshold of detector " << i << " at bin " << j << " is " << binlowedge << "MeV" << endl;
	hardware_threshold2 = binlowedge2;
	break;
      }
    }
  }


  //*******************resolution
  

  //*******************calibration
  hGammaCalib_PuBe = (TH2D*)f3->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_PuBe->SetTitle("hGammaCalib_PuBe");
  c4->cd();
  hGammaCalib_PuBe->Draw("colz");
  //hGammaCalib2_PuBe = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  

  //*******************Multi-Step Cascade 
  //get the esum-gated 3D histograms, place multiplicity cuts and project into 2D histograms 
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));     //all multiplicities
    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D("yx");
    Cd114_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd114_Ecl_En.push_back(hEcl_En);

    hEn_Ecl_M2 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRangeUser(2,2);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D("yx");
    Cd114_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd114_Ecl_En2.push_back(hEcl_En2);

    hEn_Ecl_M3 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRangeUser(3,3);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D("yx");
    Cd114_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd114_Ecl_En3.push_back(hEcl_En3);
    
    hEn_Ecl_M420 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRangeUser(4,20);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D("yx");
    Cd114_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd114_Ecl_En420.push_back(hEcl_En420);
  }


  TAxis *neutronE_axis = Cd114_Ecl_En[1]->GetXaxis();

  //get the bin numbers corresponding to boundaries of resonances in Cd114(n,g) reaction
  for(Int_t i = 0; i < Cd114lowbound.size(); i++){
    Cd114lowbins.push_back(neutronE_axis->FindBin(Cd114lowbound[i]));
    Cd114upbins.push_back(neutronE_axis->FindBin(Cd114upbound[i]));
  }
  //make projections
  for(Int_t i = 0; i < Cd114lowbins.size(); i ++){
    Cd114_ng.push_back(Cd114_Ecl_En2[1]->ProjectionY(Form("hCd114ng_%deV",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 2
  }
  
  //get the bin numbers corresponding to boundaries of resonances in Cd113(n,g) reaction
  for(Int_t i = 0; i < Cd113lowbound.size(); i++){
    Cd113lowbins.push_back(neutronE_axis->FindBin(Cd113lowbound[i]));
    Cd113upbins.push_back(neutronE_axis->FindBin(Cd113upbound[i]));
  }
  /*//make projections
  for(Int_t i = 0; i < Cd113lowbins.size(); i ++){
    Cd113_ng.push_back(Ecl_En2[3]->ProjectionY(Form("hCd113ng_%deV",Cd113histEn[i]),Cd113lowbins[i],Cd113upbins[i]));
    }*/
  
  //get the bin numbers corresponding to boundaries of resonances in Cd112(n,g) reaction
  for(Int_t i = 0; i < Cd112lowbound.size(); i++){
    Cd112lowbins.push_back(neutronE_axis->FindBin(Cd112lowbound[i]));
    Cd112upbins.push_back(neutronE_axis->FindBin(Cd112upbound[i]));
  }
  /* //make projections
  for(Int_t i = 0; i < Cd112lowbins.size(); i ++){
    Cd112_ng.push_back(Ecl_En2[5]->ProjectionY(Form("hCd112ng_%deV",Cd112histEn[i]),Cd112lowbins[i],Cd112upbins[i])); 
    }*/
  








  fout->cd();
 
  hGammaCalib_Na22->Write("ESlow_ID_gammaNoPU_Na22");
  /*for(Int_t i = 0; i < detectors.size(); i++){
    detectors[i]->Write();
    }*/
  hGammaCalib_Cd114->Write("ESlow_ID_gammaNoPU_Cd114");
  hGammaCalib_PuBe->Write("ESlow_ID_gammaNoPU_PuBe");

  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd114_En_Ecl_Mcl[i]->Write("En_Ecl_All_Mcl");
    Cd114_Ecl_En[i]->Write("Ecl_En_All_Mcl");
    Cd114_En_Ecl_Mult2[i]->Write("En_Ecl_M2");
    Cd114_Ecl_En2[i]->Write("Ecl_En_M2");
    Cd114_En_Ecl_Mult3[i]->Write("En_Ecl_M3");
    Cd114_Ecl_En3[i]->Write("Ecl_En_M3");
    Cd114_En_Ecl_Mult420[i]->Write("En_Ecl_M4_20");
    Cd114_Ecl_En420[i]->Write("Ecl_En_M4_20");
  }
  
  /*for(Int_t i = 0; i < Cd114_ng.size(); i++){
    Cd114_ng[i]->Write();
  }
  for(Int_t i = 0; i < Cd113_ng.size(); i++){
    Cd113_ng[i]->Write();
  }
  for(Int_t i = 0; i < Cd112_ng.size(); i++){
    Cd112_ng[i]->Write();
    }*/







  
  fout->Write();
 }
