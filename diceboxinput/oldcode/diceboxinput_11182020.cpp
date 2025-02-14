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
  
  TH3D *h3D,*hCd114,*hCd113,*hCd112,*hCd111,*hCd110;
  TH2D *hGammaCalib_Na22,*hGammaCalib2_Na22,*hGammaCalib_Cd114,*hGammaCalib2_Cd114;
  TH2D *hCd114_Esum_En,*hCd113_Esum_En,*hCd112_Esum_En,*hCd111_Esum_En,*hCd110_Esum_En;
  TH1D *hdetthreshold_Na22,*hdetthreshold2_Na22,hdetthreshold_Cd114,*hdetthreshold2_Cd114;
  TH1D *hCd113_En,*hCd114_63eV,*hCd114_108eV,*hCd114_143eV,*hCd114_158eV,*hCd114_192eV,*hCd114_215eV,*hCd114_261eV,*hCd114_269eV;
  TH1D *hCd112_99eV,*hCd112_138eV,*hCd112_478eV;

  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  //TCanvas *c2 = new TCanvas();
  TCanvas *c3 = new TCanvas("hGammaCalib_Cd114");

  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Int_t firstdetector,lastdetector;

  vector<TCanvas*> detectors;
  vector<TH2D*> EsumvsEn114;

  //output file
  TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/dicebox.root ","RECREATE");
  //Na22 input file 
  TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Stage1_Histograms_Run_107981_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //Cd114 input file
  TFile *f2 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Stage1_Histograms_Run_108258_10ns_CW_0ns_CBT_0ns_DEBT.root");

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


  //*******************Multi-Step Cascade 
  Double_t Cd113_qvlow = 8.0, Cd113_qvup = 9.5;
  Int_t Cd113_qvlowbin, Cd113_qvupbin;
  Double_t En63_low = 63.06,En63_up = 64.29,En108_low = 107.73,En108_up = 108.89,En143_low = 142.36,En143_up = 143.69,En158_low = 157.91,En158_up = 159.45,En192_low = 192.06,En192_up = 193.55,En215_low = 214.41,En215_up = 215.93,En261_low = 260.31,En261_up = 261.76,En269_low = 268.59,En269_up = 270.04;
  Int_t En63_lowbin, En63_upbin,En108_lowbin,En108_upbin,En143_lowbin,En143_upbin,En158_lowbin,En158_upbin,En192_lowbin,En192_upbin,En215_lowbin,En215_upbin,En261_lowbin,En261_upbin,En269_lowbin,En269_upbin;

  Double_t En138_low = 137.50,En138_up = 138.79,En478_low = 477.10,En478_up = 479.06,En99_low = 98.71,En99_up = 99.96;
  Int_t En138_lowbin,En138_upbin,En478_lowbin,En478_upbin,En99_lowbin,En99_upbin;
  
  h3D = (TH3D*)f2->Get("En_Ecl_Mcl_esum0");
  TAxis *neutron_axis = h3D->GetXaxis();
  TAxis *esum_axis = h3D->GetYaxis();
  
  Cd113_qvlowbin = esum_axis->FindBin(Cd113_qvlow);
  Cd113_qvupbin = esum_axis->FindBin(Cd113_qvup);
  
  En63_lowbin = neutron_axis->FindBin(En63_low);
  En63_upbin = neutron_axis->FindBin(En63_up);
  En108_lowbin = neutron_axis->FindBin(En108_low);
  En108_upbin = neutron_axis->FindBin(En108_up);
  En143_lowbin = neutron_axis->FindBin(En143_low);
  En143_upbin = neutron_axis->FindBin(En143_up);
  En158_lowbin = neutron_axis->FindBin(En158_up);
  En158_upbin = neutron_axis->FindBin(En158_low);
  En192_lowbin = neutron_axis->FindBin(En192_up);
  En192_upbin = neutron_axis->FindBin(En192_low);
  En215_lowbin = neutron_axis->FindBin(En215_low);
  En215_upbin = neutron_axis->FindBin(En215_up);
  En261_lowbin = neutron_axis->FindBin(En261_low);
  En261_upbin = neutron_axis->FindBin(En261_up);
  En269_lowbin = neutron_axis->FindBin(En269_low);
  En269_upbin = neutron_axis->FindBin(En269_up);

  En138_lowbin = neutron_axis->FindBin(En138_up);
  En138_upbin = neutron_axis->FindBin(En138_low);
  En478_lowbin = neutron_axis->FindBin(En478_up);
  En478_upbin = neutron_axis->FindBin(En478_low);
  En99_lowbin = neutron_axis->FindBin(En99_up);
  En99_upbin = neutron_axis->FindBin(En99_low);

  hCd114 = (TH3D*)f2->Get("En_Ecl_Mcl_esum0");
  hCd114_Esum_En = (TH2D*)hCd114->Project3D("yx");

  hCd113 = (TH3D*)f2->Get("En_Ecl_Mcl_esum1");
  hCd113_Esum_En = (TH2D*)hCd113->Project3D("yx");
  hCd113_En = hCd113_Esum_En->ProjectionX("hCd113_En",Cd113_qvlowbin,Cd113_qvupbin);
  hCd114_63eV = hCd113_Esum_En->ProjectionY("hCd114_63eV",En63_lowbin,En63_upbin); 
  hCd114_108eV = hCd113_Esum_En->ProjectionY("hCd114_108eV",En108_lowbin,En108_upbin); 
  hCd114_143eV = hCd113_Esum_En->ProjectionY("hCd114_143eV",En143_lowbin,En143_upbin);
  hCd114_158eV = hCd113_Esum_En->ProjectionY("hCd114_158eV",En158_lowbin,En158_upbin);
  hCd114_192eV = hCd113_Esum_En->ProjectionY("hCd114_192eV",En192_lowbin,En192_upbin);
  hCd114_215eV = hCd113_Esum_En->ProjectionY("hCd114_215eV",En215_lowbin,En215_upbin);
  hCd114_261eV = hCd113_Esum_En->ProjectionY("hCd114_261eV",En261_lowbin,En261_upbin);
  hCd114_269eV = hCd113_Esum_En->ProjectionY("hCd114_269eV",En269_lowbin,En269_upbin);

  hCd112 = (TH3D*)f2->Get("En_Ecl_Mcl_esum2");
  hCd112_Esum_En = (TH2D*)hCd112->Project3D("yx");

  hCd111 = (TH3D*)f2->Get("En_Ecl_Mcl_esum3");
  hCd111_Esum_En = (TH2D*)hCd111->Project3D("yx");
  hCd112_99eV = hCd111_Esum_En->ProjectionY("hCd112_99eV",En99_lowbin,En99_upbin);
  hCd112_138eV = hCd111_Esum_En->ProjectionY("hCd112_138eV",En138_lowbin,En138_upbin);
  hCd112_478eV = hCd111_Esum_En->ProjectionY("hCd112_478eV",En478_lowbin,En478_upbin);
  

  hCd110 = (TH3D*)f2->Get("En_Ecl_Mcl_esum4");
  hCd110_Esum_En = (TH2D*)hCd110->Project3D("yx");


 
  


  fout->cd();
 
  hGammaCalib_Na22->Write("ESlow_ID_gammaNoPU_Na22");
  /*for(Int_t i = 0; i < detectors.size(); i++){
    detectors[i]->Write();
    }*/
  hGammaCalib_Cd114->Write("ESlow_ID_gammaNoPU_Cd114");

  hCd114->Write("Cd114_3D");
  hCd114_Esum_En->Write("Cd114_2D");
  //hCd114_143eV->Write();
 
  hCd113->Write("Cd113_3D");
  hCd113_Esum_En->Write("Cd113_2D");
  hCd113_En->Write();
  hCd114_63eV->Write();
  hCd114_108eV->Write();
  hCd114_143eV->Write();
  hCd114_158eV->Write();
  hCd114_192eV->Write();
  hCd114_215eV->Write();
  hCd114_261eV->Write();
  hCd114_269eV->Write();

  hCd112->Write("Cd112_3D");
  hCd112_Esum_En->Write("Cd112_2D");

  hCd111->Write("Cd111_3D");
  hCd111_Esum_En->Write("Cd111_2D");
  hCd112_99eV->Write();
  hCd112_138eV->Write();
  hCd112_478eV->Write();

  hCd110->Write("Cd110_3D");
  hCd110_Esum_En->Write("Cd110_2D");







  
  fout->Write();
 }
