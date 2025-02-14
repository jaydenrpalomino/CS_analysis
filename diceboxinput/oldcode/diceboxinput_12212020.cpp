#include <iostream>
#include "diceboxinput.h"
using namespace std;


//linear background function
Double_t linearbkgnd(Double_t *x, Double_t *par) {
  return par[0] + par[1]*x[0];
}

//quadratic background function
Double_t quadraticbkgnd(Double_t *x, Double_t *par) {
  return par[0] + par[1]*x[0] + par[2]*x[0]*x[0];
}

//gaussian Peak function
Double_t gaussianpeak(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*((x[0]-par[1])/par[2])*((x[0]-par[1])/par[2]));
}

/*//Sum of background and peak function
  Double_t fitFunction(Double_t *x, Double_t *par) {
  return quadraticbkgnd(x,par) + gaussianpeak(x,&par[3]);
  }*/

//Sum of background and peak function
Double_t fitFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3] + par[4]*x[0];
}

//2 gaussian peaks and a linear background
Double_t fitFunctionfull(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3] + par[4]*x[0] + par[5]*exp(-0.5*pow(((x[0]-par[6])/par[7]),2));
}




//void diceboxinput(TH2D* &hGammaCalib,vector<Double_t> fitrangelow,vector<Double_t>fitrangehigh,Int_t source){
void diceboxinput(){
  
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  TCanvas *c2 = new TCanvas("hGammaCalib_Cd114");
  TCanvas *c3 = new TCanvas("hGammaCalib_PuBe");
  TCanvas *c4 = new TCanvas();
  TCanvas *c5 = new TCanvas();
  TCanvas *c6 = new TCanvas("resolutions_at_def_energies","resolutions_at different_energies",200,10,700,500);
  TCanvas *c7 = new TCanvas();
  TCanvas *c8 = new TCanvas();

  TCanvas *c10000 = new TCanvas();
  
  TGraph *detectorresol_Na22_511keV = new TGraph();
  TGraph *detectorresol_Na22_1274keV = new TGraph();
  TGraph *detectorresol_Y88_898keV = new TGraph();
  TGraph *detectorresol_Y88_1836keV = new TGraph();

  vector<TCanvas*> detectors;

  TH3D *hEn_Ecl_M,*hEn_Ecl_M2,*hEn_Ecl_M3,*hEn_Ecl_M420;
  TH2D *hGammaCalib_Na22,*hGammaCalib2_Na22,*hGammaCalib_Cd114,*hGammaCalib2_Cd114,*hGammaCalib_PuBe,*hGammaCalib_Ba133,*hGammaCalib_Y88;
  TH2D *hEcl_En,*hEcl_En2,*hEcl_En3,*hEcl_En420;
  TH1D *hdetthreshold_Na22,*hdetthreshold2_Na22,hdetthreshold_Cd114,*hdetthreshold2_Cd114;

  vector<TH3D*> Cd114_En_Ecl_Mcl,Cd114_En_Ecl_Mult2,Cd114_En_Ecl_Mult3,Cd114_En_Ecl_Mult420; 
  vector<TH2D*> Cd114_Ecl_En,Cd114_Ecl_En2,Cd114_Ecl_En3,Cd114_Ecl_En420;
  vector<TH3D*> Cd113_En_Ecl_Mcl,Cd113_En_Ecl_Mult2,Cd113_En_Ecl_Mult3,Cd113_En_Ecl_Mult420; 
  vector<TH2D*> Cd113_Ecl_En,Cd113_Ecl_En2,Cd113_Ecl_En3,Cd113_Ecl_En420;
  vector<TH3D*> Cd112_En_Ecl_Mcl,Cd112_En_Ecl_Mult2,Cd112_En_Ecl_Mult3,Cd112_En_Ecl_Mult420; 
  vector<TH2D*> Cd112_Ecl_En,Cd112_Ecl_En2,Cd112_Ecl_En3,Cd112_Ecl_En420;
  vector<TH1D*> Cd114_ng,Cd114_ng_mult3,Cd113_ng,Cd112_ng;

  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Int_t firstdetector,lastdetector;
  vector<Double_t> Cd114lowbound = {55.89,113.459,210.075,388.70};
  vector<Double_t> Cd114upbound = {56.91,122.681,236.605,395.01};
  vector<Double_t> Cd113lowbound = {62.2858,104.339,142.36,157.91,192.06,214.41,260.31,268.59};
  vector<Double_t> Cd113upbound = {64.8002,111.936,143.69,159.45,193.55,215.93,261.76,270.04};
  vector<Double_t> Cd112lowbound = {59.1296,77.063,225.04};
  vector<Double_t> Cd112upbound = {75.2358,91.6039,78,227.47};
  vector<Int_t> Cd114histEn = {56,120,226,391};
  vector<Int_t> Cd113histEn = {63,108,143,158,192,215,261,269};
  vector<Int_t> Cd112histEn = {66,83,226};
  vector<Int_t> Cd114lowbins, Cd114upbins,Cd113lowbins,Cd113upbins,Cd112lowbins, Cd112upbins; 

  //output file
  TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/dicebox.root ","RECREATE");

  //Na22 input file with both Energy_Threshold and HAVE_Threshold set to zero and gamma gate set at 0.01MeV
  TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Na22_107980_107982__108563_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Cd114 input file with both Energy_Threshold and HAVE_Threshold set to zero 
  TFile *f2 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Cd114_108038_108048_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //PuBe input file with Energy_Threshold = 0.15 and HAVE_Threshold
  TFile *f3 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_PuBe_107973_107975_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Cd114 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  TFile *f4 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Cd114_108588_108598_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Cd113 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  TFile *f5 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Cd113_108123_108127_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Cd112 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  TFile *f6 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Cd112_108180_108184_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Ba133
  TFile *f7 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Ba133_107976_107979_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //Y88
  TFile *f8 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Y88_107969_107972_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //******************for detector threshold, get hGammaCalib histogram for Na22
  hGammaCalib_Na22 = (TH2D*)f1->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Na22->SetTitle("hGammaCalib_Na22");
  c1->cd();
  hGammaCalib_Na22->Draw("colz");
  hGammaCalib2_Na22 = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  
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
  c2->cd();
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

  hGammaCalib_Ba133 = (TH2D*)f7->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Ba133->SetTitle("hGammaCalib_Ba133"); 

  hGammaCalib_Y88 = (TH2D*)f8->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Y88->SetTitle("hGammaCalib_Y88");

  //*******************resolution
  /*TH1D *hResolution_511keV,*hResolution_1274keV,*hResolution_898keV,*hResolution_1836keV;
    Double_t centroid_Na22_511,sigma_Na22_511,FWHM_Na22_511,resolution_Na22_511,centroid_Na22_1274,sigma_Na22_1274,FWHM_Na22_1274, resolution_Na22_1274;
    Double_t centroid_Y88_898,sigma_Y88_898,FWHM_Y88_898,resolution_Y88_898,centroid_Y88_1836,sigma_Y88_1836,FWHM_Y88_1836,resolution_Y88_1836;
    Double_t mean_511, mean_1274;
    //Int_t binmax; 
    vector<Double_t> resolutions_Na22_511keV,resolutions_Na22_1274keV,resolutions_Y88_898keV,resolutions_Y88_1836keV;
    vector<TCanvas*> Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits,Y88_1836keVfits;

    TF1 *resofitNa22_511keV = new TF1("resofitNa22_511keV","gaus", 0.44,0.57);
    resofitNa22_511keV->SetParameters(22200.1,0.511,0.04892);

    TF1 *resofitNa22_1274keV = new TF1("resofitNa22_1274keV","gaus", 1.2,1.35);
    resofitNa22_1274keV->SetParameters(6610.66,1.274,0.0703165);

    TF1 *resofitY88_898keV = new TF1("resofitY88_898keV","gaus", 0.82,0.96);
    resofitY88_898keV->SetParameters(7064,0.898,0.0639627);

    TF1 *resofitY88_1836keV = new TF1("resofitY88_1836keV","gaus",1.7,1.94);
    resofitY88_1836keV->SetParameters(2758,1.81509,0.08974);

    //combined fit function

    //TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,6);*/

  vector<TCanvas*> Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits,Y88_1836keVfits;
  TH2D *hGammaCalib3_Na22 = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib3_Na22");
  for(Int_t i = 0; i < hGammaCalib3_Na22->GetNbinsY(); i++){
    c4 = new TCanvas(Form("Na22_511keV_%d",i));
    c5 = new TCanvas(Form("Na22_1274keV_%d",i));
    c7 = new TCanvas(Form("Y88_898keV_%d",i));
    c8 = new TCanvas(Form("Y88_1836keV_%d",i));
    Na22_511keVfits.push_back(c4);
    Na22_1274keVfits.push_back(c5);
    Y88_898keVfits.push_back(c7);
    Y88_1836keVfits.push_back(c8);
  }
  
  TH1D *hResolution;

  for(Int_t i = 0; i < hGammaCalib3_Na22->GetNbinsY(); i++){
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin;
    //prompt user for fit ranges
    fitrangelow = 0.3; 
    fitrangehigh = 0.7;

    Na22_511keVfits[i]->cd();
    hResolution = hGammaCalib3_Na22->ProjectionX(Form("detector_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib3_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   //0.3
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); //0.7
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    Double_t pk2lowoffset = 0.3;
    Double_t pk2highoffset = 0.1;

    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    
    //TF1 *gaussianpk = new TF1("gaussianpk",gaussianpeak,binmaxcenter-pk2lowoffset,binmaxcenter-pk2highoffset,3);
    //gaussianpk->SetParameters(10342.9,0.271979,0.180453);
    //hResolution->Fit(gaussianpk,"MRQ");

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    //TF1 *fitFunc = new TF1("fitFunc",fitFunctionfull,fitrangelow,fitrangehigh,8);
   
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));

    //fitFunc->SetParameter(5,gaussianpk->GetParameter(0));
    //fitFunc->SetParameter(6,gaussianpk->GetParameter(1));
    //fitFunc->SetParameter(7,gaussianpk->GetParameter(2));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");

    /*centroid_Na22_511 = resofitNa22_511keV->GetParameter(1);
      sigma_Na22_511 = resofitNa22_511keV->GetParameter(2);
      FWHM_Na22_511 = sigma_Na22_511 * 2.35;
      resolution_Na22_511 = FWHM_Na22_511/centroid_Na22_511;
      resolutions_Na22_511keV.push_back(resolution_Na22_511);*/
  }

  /*for(Int_t i = 0; i < hGammaCalib_Y88->GetNbinsY(); i++){
    Y88_898keVfits[i]->cd();
    hResolution_898keV = hGammaCalib_Y88->ProjectionX(Form("detector_%d_898keV",i));
    hResolution_898keV->Fit("resofitY88_898keV","MQR");
    hResolution_898keV->GetXaxis()->SetRangeUser(0.75,1.05);
    hResolution_898keV->Draw();

    centroid_Y88_898 = resofitY88_898keV->GetParameter(1);
    sigma_Y88_898 = resofitY88_898keV->GetParameter(2);
    FWHM_Y88_898 = sigma_Y88_898 * 2.35;
    resolution_Y88_898 = FWHM_Y88_898/centroid_Y88_898;
    resolutions_Y88_898keV.push_back(resolution_Y88_898);

    Y88_1836keVfits[i]->cd();
    hResolution_1836keV = hGammaCalib_Y88->ProjectionX(Form("detector_%d_1836keV",i));
    hResolution_1836keV->Fit("resofitY88_1836keV","MQR");
    hResolution_1836keV->GetXaxis()->SetRangeUser(1.65,2.0);
    hResolution_1836keV->Draw();

    centroid_Y88_1836 = resofitY88_1836keV->GetParameter(1);
    sigma_Y88_1836 = resofitY88_1836keV->GetParameter(2);
    FWHM_Y88_1836 = sigma_Y88_1836 * 2.35;
    resolution_Y88_1836 = FWHM_Y88_1836/centroid_Y88_1836;
    resolutions_Y88_1836keV.push_back(resolution_Y88_1836);
    }

  
 
    c10000->cd();

    for(Int_t i = 1; i < resolutions_Na22_511keV.size(); i++){
    detectorresol_Na22_511keV->SetPoint(detectorresol_Na22_511keV->GetN(),i,resolutions_Na22_511keV.at(i));
    detectorresol_Na22_1274keV->SetPoint(detectorresol_Na22_1274keV->GetN(),i,resolutions_Na22_1274keV.at(i));
    detectorresol_Y88_898keV->SetPoint(detectorresol_Y88_898keV->GetN(),i,resolutions_Y88_898keV.at(i));
    detectorresol_Y88_1836keV->SetPoint(detectorresol_Y88_1836keV->GetN(),i,resolutions_Y88_1836keV.at(i));
    }
    detectorresol_Na22_511keV->SetLineColor(kRed);
    detectorresol_Na22_511keV->GetXaxis()->SetTitle("detector number");
    detectorresol_Na22_511keV->GetXaxis()->CenterTitle();
    detectorresol_Na22_511keV->GetYaxis()->SetTitle("resolution");
    detectorresol_Na22_511keV->GetYaxis()->CenterTitle();
    detectorresol_Na22_1274keV->SetLineColor(kBlue);
    detectorresol_Y88_898keV->SetLineColor(kBlack);
    detectorresol_Y88_898keV->SetLineColor(kGreen);
    c6->cd();

    TPad *Na22_511 = new TPad("Na22_511","",0,0,1,1);
    TPad *Na22_1274 = new TPad("Na22_1274","",0,0,1,1);
    Na22_1274->SetFillStyle(4000);
  
    Na22_511->Draw();
    Na22_511->cd();
    detectorresol_Na22_511keV->Draw("ALP*");
    gPad->Update();

    Double_t xmin = Na22_511->GetUxmin();
    Double_t xmax = Na22_511->GetUxmax();
    Double_t dx = (xmax - xmin) / 0.8; // 10 percent margins left and right
    Double_t ymin = detectorresol_Na22_1274keV->GetHistogram()->GetMinimum();
    Double_t ymax = detectorresol_Na22_1274keV->GetHistogram()->GetMaximum();
    Double_t dy = (ymax - ymin) / 0.8; // 10 percent margins top and bottom
    Na22_1274->Range(xmin-0.1*dx, ymin-0.1*dy, xmax+0.1*dx, ymax+0.1*dy);

    Na22_1274->Draw();
    Na22_1274->cd();
    detectorresol_Na22_1274keV->Draw("LP*");
    gPad->Update();
 
    TLegend *leg = new TLegend(0.76, 0.45, 0.86, 0.55);
    leg->SetFillColor(0);
    leg->SetTextSize(0.036);
    leg->AddEntry(detectorresol_Na22_511keV, "resolution_Na22_511keV", "L");
    leg->AddEntry(detectorresol_Na22_1274keV, "resolution_Na22_1274keV", "L");
    leg->Draw();
    gPad->Update();

    c6->cd();*/
  
  // detectorresol_Na22_511keV->Draw("AC*");
  //detectorresol_Na22_1274keV->Draw("AC* SAME");
  //c6->Update();


  
  



  //*******************calibration
  hGammaCalib_PuBe = (TH2D*)f3->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_PuBe->SetTitle("hGammaCalib_PuBe");
  c3->cd();
  hGammaCalib_PuBe->Draw("colz");
  //hGammaCalib2_PuBe = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  
  
  //*******************Multi-Step Cascade 
  //get the esum-gated 3D histograms for Cd114 target, place multiplicity cuts and project into 2D histograms 
  /*for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));     //all multiplicities
    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D(Form("yx%d_%d",i,120));
    Cd114_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd114_Ecl_En.push_back(hEcl_En);

    hEn_Ecl_M2 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRangeUser(2,2);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D(Form("yx%d_%d",i,2));
    Cd114_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd114_Ecl_En2.push_back(hEcl_En2);

    hEn_Ecl_M3 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRangeUser(3,3);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D(Form("yx%d_%d",i,3));
    Cd114_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd114_Ecl_En3.push_back(hEcl_En3);
    
    hEn_Ecl_M420 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRangeUser(4,20);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D(Form("yx%d_%d",i,420));
    Cd114_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd114_Ecl_En420.push_back(hEcl_En420);
    }*/

  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));     //all multiplicities
    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D(Form("yx%d_%d",i,120));
    Cd114_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd114_Ecl_En.push_back(hEcl_En);
  }
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M2 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRangeUser(2,2);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D(Form("yx%d_%d",i,2));
    Cd114_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd114_Ecl_En2.push_back(hEcl_En2);
  }
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M3 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRangeUser(3,3);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D(Form("yx%d_%d",i,3));
    Cd114_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd114_Ecl_En3.push_back(hEcl_En3);  
  }
  for(Int_t i = 0; i < 10; i++){   
    hEn_Ecl_M420 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRangeUser(4,20);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D(Form("yx%d_%d",i,420));
    Cd114_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd114_Ecl_En420.push_back(hEcl_En420);
  }

  //get the esum-gated 3D histograms for Cd113 target, place multiplicity cuts and project into 2D histograms 
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));     //all multiplicities
    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D("yx");
    Cd113_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd113_Ecl_En.push_back(hEcl_En);

    hEn_Ecl_M2 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRangeUser(2,2);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D("yx");
    Cd113_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd113_Ecl_En2.push_back(hEcl_En2);

    hEn_Ecl_M3 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRangeUser(3,3);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D("yx");
    Cd113_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd113_Ecl_En3.push_back(hEcl_En3);
    
    hEn_Ecl_M420 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRangeUser(4,20);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D("yx");
    Cd113_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd113_Ecl_En420.push_back(hEcl_En420);
  }
  //get the esum-gated 3D histograms for Cd112 target, place multiplicity cuts and project into 2D histograms 
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));     //all multiplicities
    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D("yx");
    Cd112_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd112_Ecl_En.push_back(hEcl_En);

    hEn_Ecl_M2 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRangeUser(2,2);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D("yx");
    Cd112_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd112_Ecl_En2.push_back(hEcl_En2);

    hEn_Ecl_M3 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRangeUser(3,3);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D("yx");
    Cd112_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd112_Ecl_En3.push_back(hEcl_En3);
    
    hEn_Ecl_M420 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRangeUser(4,20);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D("yx");
    Cd112_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd112_Ecl_En420.push_back(hEcl_En420);
  }
  TAxis *neutronE_axis = Cd114_Ecl_En[1]->GetXaxis();

  //vector<Double_t> Cd114lowbound = {55.89,118.89,225.67,388.70};
  //vector<Double_t> Cd114upbound = {56.91,121.06,227.69,395.01};

  //get the bin numbers corresponding to boundaries of resonances in Cd114(n,g) reaction
  for(Int_t i = 0; i < Cd114lowbound.size(); i++){
    Cd114lowbins.push_back(neutronE_axis->FindBin(Cd114lowbound[i]));
    Cd114upbins.push_back(neutronE_axis->FindBin(Cd114upbound[i]));
  }
  //make projections
  for(Int_t i = 0; i < Cd114lowbins.size(); i ++){
    Cd114_ng.push_back(Cd114_Ecl_En2[0]->ProjectionY(Form("hCd114ng_%deV",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 2
    Cd114_ng_mult3.push_back(Cd114_Ecl_En3[0]->ProjectionY(Form("hCd114ng_%deV_mult3",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 3
  }
  
  //get the bin numbers corresponding to boundaries of resonances in Cd113(n,g) reaction
  for(Int_t i = 0; i < Cd113lowbound.size(); i++){
    Cd113lowbins.push_back(neutronE_axis->FindBin(Cd113lowbound[i]));
    Cd113upbins.push_back(neutronE_axis->FindBin(Cd113upbound[i]));
  }
  //make projections
  for(Int_t i = 0; i < Cd113lowbins.size(); i ++){
    Cd113_ng.push_back(Cd113_Ecl_En2[2]->ProjectionY(Form("hCd113ng_%deV",Cd113histEn[i]),Cd113lowbins[i],Cd113upbins[i])); //esum gated on 8.5 to 9.5, mult 2
  }
  
  //get the bin numbers corresponding to boundaries of resonances in Cd112(n,g) reaction
  for(Int_t i = 0; i < Cd112lowbound.size(); i++){
    Cd112lowbins.push_back(neutronE_axis->FindBin(Cd112lowbound[i]));
    Cd112upbins.push_back(neutronE_axis->FindBin(Cd112upbound[i]));
  }
  //make projections
  for(Int_t i = 0; i < Cd112lowbins.size(); i ++){
    Cd112_ng.push_back(Cd112_Ecl_En2[4]->ProjectionY(Form("hCd112ng_%deV",Cd112histEn[i]),Cd112lowbins[i],Cd112upbins[i])); //esum gated on 6.1 to 7.0, mult 2
  }
  








  fout->cd();
 
  hGammaCalib_Na22->Write("ESlow_ID_gammaNoPU_Na22");
  hGammaCalib_Cd114->Write("ESlow_ID_gammaNoPU_Cd114");
  hGammaCalib_PuBe->Write("ESlow_ID_gammaNoPU_PuBe");
  hGammaCalib_Ba133->Write("ESlow_ID_gammaNoPU_Ba133");
  hGammaCalib_Y88->Write("ESlow_ID_gammaNoPU_Y88");

  for(Int_t i =0; i < Na22_511keVfits.size(); i++){
    Na22_511keVfits[i]->Write();
    //Na22_1274keVfits[i]->Write();
  }
  /*c6->Write();
    detectorresol_Na22_511keV->Write();
    detectorresol_Na22_1274keV->Write();
  
    for(Int_t i =0; i < Y88_898keVfits.size(); i++){
    Y88_898keVfits[i]->Write();
    Y88_1836keVfits[i]->Write();
    }
    detectorresol_Y88_898keV->Write();
    detectorresol_Y88_1836keV->Write();*/

  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd114_En_Ecl_Mcl[i]->Write("Cd114_En_Ecl_All_Mcl");
    Cd114_Ecl_En[i]->Write("Cd114_Ecl_En_All_Mcl");
    Cd114_En_Ecl_Mult2[i]->Write("Cd114_En_Ecl_M2");
    Cd114_Ecl_En2[i]->Write("Cd114_Ecl_En_M2");
    Cd114_En_Ecl_Mult3[i]->Write("Cd114_En_Ecl_M3");
    Cd114_Ecl_En3[i]->Write("Cd114_Ecl_En_M3");
    Cd114_En_Ecl_Mult420[i]->Write("Cd114_En_Ecl_M4_20");
    Cd114_Ecl_En420[i]->Write("Cd114_Ecl_En_M4_20");
  }

  for(Int_t i = 0; i < Cd114_ng.size(); i++){
    Cd114_ng[i]->Write();
    Cd114_ng_mult3[i]->Write();
  }

  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd113_En_Ecl_Mcl[i]->Write("Cd113_En_Ecl_All_Mcl");
    Cd113_Ecl_En[i]->Write("Cd113_Ecl_En_All_Mcl");
    Cd113_En_Ecl_Mult2[i]->Write("Cd113_En_Ecl_M2");
    Cd113_Ecl_En2[i]->Write("Cd113_Ecl_En_M2");
    Cd113_En_Ecl_Mult3[i]->Write("Cd113_En_Ecl_M3");
    Cd113_Ecl_En3[i]->Write("Cd114_Ecl_En_M3");
    Cd113_En_Ecl_Mult420[i]->Write("Cd113_En_Ecl_M4_20");
    Cd113_Ecl_En420[i]->Write("Cd113_Ecl_En_M4_20");
  }

  for(Int_t i = 0; i < Cd113_ng.size(); i++){
    Cd113_ng[i]->Write();
  }
  
  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd112_En_Ecl_Mcl[i]->Write("Cd112_En_Ecl_All_Mcl");
    Cd112_Ecl_En[i]->Write("Cd112_Ecl_En_All_Mcl");
    Cd112_En_Ecl_Mult2[i]->Write("Cd112_En_Ecl_M2");
    Cd112_Ecl_En2[i]->Write("Cd112_Ecl_En_M2");
    Cd112_En_Ecl_Mult3[i]->Write("Cd112_En_Ecl_M3");
    Cd112_Ecl_En3[i]->Write("Cd112_Ecl_En_M3");
    Cd112_En_Ecl_Mult420[i]->Write("Cd112_En_Ecl_M4_20");
    Cd112_Ecl_En420[i]->Write("Cd112_Ecl_En_M4_20");
  }

  for(Int_t i = 0; i < Cd112_ng.size(); i++){
    Cd112_ng[i]->Write();
  }







  
  fout->Write();
}
