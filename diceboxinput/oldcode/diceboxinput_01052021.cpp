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

Double_t TwoGFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3]*exp(-0.5*pow(((x[0]-par[4])/par[5]),2));
}

/*//2 gaussian peaks and a linear background
  Double_t fitFunctionfull(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3] + par[4]*x[0] + par[5]*exp(-0.5*pow(((x[0]-par[6])/par[7]),2));
  }*/

//compton_edge
Double_t comptonE(Double_t E){  
  return (2 * E * E)/(2 * E + 0.511);
} 


//void diceboxinput(TH2D* &hGammaCalib,vector<Double_t> fitrangelow,vector<Double_t>fitrangehigh,Int_t source){
void diceboxinput(){

  gStyle->SetOptTitle(kFALSE);
  gStyle->SetPalette(kSolar);
  
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  TCanvas *c1a = new TCanvas();
  TCanvas *c2 = new TCanvas("hGammaCalib_Cd114");
  TCanvas *c3 = new TCanvas("hGammaCalib_PuBe");
  TCanvas *c4 = new TCanvas();
  TCanvas *c5 = new TCanvas();
  TCanvas *c6 = new TCanvas("resolutions_at_def_energies","resolutions_at different_energies",200,10,700,500);
  //TCanvas *c6 = new TCanvas("resolutions_at_def_energies",);
  TCanvas *c7 = new TCanvas();
  TCanvas *c8 = new TCanvas();
  TCanvas *c10 = new TCanvas("resolutions");
  //auto c10 = new TCanvas("resolution");
  TCanvas *c12 = new TCanvas();
  TCanvas *c15 = new TCanvas();

  TCanvas *c10000 = new TCanvas();
  
  TGraph *detectorresol_Na22_511keV = new TGraph();  //detectorresol_Na22_511keV->SetTitle("Resolution at 511keV of Na22");
  TGraph *detectorresol_Na22_1274keV = new TGraph(); //detectorresol_Na22_1274keV->SetTitle("Resolution at 1274keV of Na22");
  TGraph *detectorresol_Y88_898keV = new TGraph();   //detectorresol_Y88_898keV->SetTitle("Resolution at 898keV of Y88");
  TGraph *detectorresol_Y88_1836keV = new TGraph();  //detectorresol_Y88_1836keV->SetTitle("Resolution at 1836keV of Y88");
  /*// auto mg = new TMultiGraph();
    TGraph *ctroid511 = new TGraph();
    TGraph *ctroid511err = new TGraphErrors(); 
    TGraph *ctroid1274 = new TGraph();
    TGraph *ctroid1274err = new TGraphErrors();
    TGraph *ctroid898 = new TGraph();
    TGraph *ctroid898err = new TGraphErrors();
    TGraph *ctroid1836 = new TGraph();
    TGraph *ctroid1836err = new TGraphErrors();
    TGraph *ctroid3900 = new TGraph();
    TGraph *ctroid3900err = new TGraphErrors();
    TGraph *ctroid4400 = new TGraph();
    TGraph *ctroid4400err = new TGraphErrors();*/
  //TGraph *detcalibs = new TGraph();
  TGraph *detectorcalibs = new TGraph[162];
  TGraph *TotalCalibration = new TGraph();

  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Int_t firstdetector,lastdetector;
  Double_t centroid,sigma,FWHM,resolution,maxheight,halfheight,halfhcenter,centroid1,centroid2; 
  vector<Double_t> resolutions_Na22_511keV,resolutions_Na22_1274keV,resolutions_Y88_898keV,resolutions_Y88_1836keV;
  TH1D *hResolution;
  vector<TCanvas*> detthresholdfits,Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits, Y88_1836keVfits, PuBe_fits,calibvector;
  //vector<TGraph*> detcalibrations;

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
  vector<TH1D*> Cd114_ng_all,Cd114_ng_mult2,Cd114_ng_mult3,Cd114_ng_mult420,Cd113_ng,Cd112_ng;

  vector<Double_t> Cd114lowbound = {54.80,113.459,210.075,388.70}; //55.89
  vector<Double_t> Cd114upbound = {57.41,122.681,236.605,395.01}; //56.91
  vector<Double_t> Cd113lowbound = {62.2858,104.339,142.36,157.91,192.06,214.41,260.31,268.59};
  vector<Double_t> Cd113upbound = {64.8002,111.936,143.69,159.45,193.55,215.93,261.76,270.04};
  vector<Double_t> Cd112lowbound = {59.1296,77.063,225.04};
  vector<Double_t> Cd112upbound = {75.2358,91.6039,78,227.47};
  vector<Int_t> Cd114histEn = {56,120,226,391};
  vector<Int_t> Cd113histEn = {63,108,143,158,192,215,261,269};
  vector<Int_t> Cd112histEn = {66,83,226};
  vector<Int_t> Cd114lowbins, Cd114upbins,Cd113lowbins,Cd113upbins,Cd112lowbins, Cd112upbins; 

  /*/compton
  //TH1D *comp_edge;//
  TH1D *comp_edge = new TH1D("comp_edge","",2400,0,24);
  Double_t compbincont,compbincent,cal_comp;*/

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
  //vector<Double_t> centroid_511,centerr_511,centroid_1274,centerr_1274,centroid_898,centerr_898,centroid_1836,centerr_1836,centroid_3900,centerr_3900,centroid_4400,centerr_4400;
  Double_t centerr511,centerr1274,centerr898,centerr1836,centerr3900,centerr4400;
  vector<Int_t> centroid_511,centerr_511,centroid_1274,centerr_1274,centroid_898,centerr_898,centroid_1836,centerr_1836,centroid_3900,centerr_3900,centroid_4400,centerr_4400;
  //vector<Int_t> numofdet;
  hGammaCalib_Na22 = (TH2D*)f1->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Na22->SetTitle("hGammaCalib_Na22");
  c1->cd();
  hGammaCalib_Na22->Draw("colz");
  hGammaCalib2_Na22 = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    c1a = new TCanvas(Form("HW_Thresholdfits_%d,",i));
    c4 = new TCanvas(Form("Na22_511keV_%d",i));
    c5 = new TCanvas(Form("Na22_1274keV_%d",i));
    c7 = new TCanvas(Form("Y88_898keV_%d",i));
    c8 = new TCanvas(Form("Y88_1836keV_%d",i));
    c12 = new TCanvas(Form("PuBe_%d",i));
    c15 = new TCanvas(Form("dcalibs_%d",i));
    //detcalibs = new TGraph(Form("detcalib_%d",i));
    detthresholdfits.push_back(c1a);
    Na22_511keVfits.push_back(c4);
    Na22_1274keVfits.push_back(c5);
    Y88_898keVfits.push_back(c7);
    Y88_1836keVfits.push_back(c8);
    PuBe_fits.push_back(c12);
    calibvector.push_back(c15);
    //detcalibrations.push_back(detcalibs);
  }
  
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    detthresholdfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin;
    //prompt user for fit ranges
    fitrangelow = 0.0; 
    fitrangehigh = 0.31;
    hdetthreshold2_Na22 = hGammaCalib2_Na22->ProjectionX(Form("threshold_%d",i),i,i);
    TAxis *EsumAxis = hGammaCalib2_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 

    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hdetthreshold2_Na22->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hdetthreshold2_Na22->GetXaxis()->GetBinCenter(binmax);
      }
    }

    //compton
    /*comp_edge->Reset();
      for(Int_t k = 0; k < hdetthreshold2_Na22->GetNbinsX(); k++){
      compbincont = hdetthreshold2_Na22->GetBinContent(k);
      compbincent = hdetthreshold2_Na22->GetXaxis()->GetBinCenter(k);
      cal_comp = comptonE(compbincont);   //
      comp_edge->SetBinContent(k,cal_comp);
      }*/
    Double_t cal_comp = comptonE(0.511);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,11000);

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,0.388,0.409,2);  //linear fit for bkgrnd //.75 .90
    //linfit->SetParameters(3887.03,-1747.65);
    hdetthreshold2_Na22->Fit(linfit,"MRQ");
    Double_t bkgdcal = linfit->Eval(binmaxcenter);
    
    TF1 *quadfit = new TF1("quadfit",quadraticbkgnd,0.08,0.4,3);
    quadfit->SetParameters(-8329.75,116031,-183989);
    hdetthreshold2_Na22->Fit(quadfit,"MRQ");

    //TF1 *hwthreshfit = new TF1("hwthreshfit","gaus",0.02,binmaxcenter);
    TF1 *hwthreshfit = new TF1("hwthreshfit","gaus",0.08,0.40); // from 0.02 to 0.32, 0.40
    hwthreshfit->SetParameters(maxbincontent-bkgdcal,binmaxcenter,0.124326); //amp 9060, mean  0.2999 or 0.17, sigma 0.124326
    hdetthreshold2_Na22->Fit(hwthreshfit,"MRQ");
    
    hdetthreshold2_Na22->GetXaxis()->SetRangeUser(0,0.90);
    hdetthreshold2_Na22->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");
    quadfit->SetLineColor(kGreen);
    quadfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");
    
    maxheight = hwthreshfit->GetParameter(0);
    centroid = hwthreshfit->GetParameter(1);
    sigma = hwthreshfit->GetParameter(2);
    
    halfheight = maxheight/2;
    halfhcenter = hdetthreshold2_Na22->GetXaxis()->GetBinCenter(halfheight);
    //halfhcenter = hwthreshfit->GetXaxis()->GetBinCenter(halfheight);
    //cout << "maxheight = " << maxheight << ", halfheight = " << halfheight << ", Hardware Threshold = " << halfhcenter << endl;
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
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    Na22_511keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 0.3; 
    fitrangehigh = 0.7;

    hResolution = hGammaCalib2_Na22->ProjectionX(Form("detector_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib2_Na22->GetXaxis();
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

    //compton
    /*comp_edge->Reset();
      for(Int_t k = 0; k < hResolution->GetNbinsX(); k++){
      compbincont = hResolution->GetBinContent(k);
      compbincent = hResolution->GetXaxis()->GetBinCenter(k);
      cal_comp = comptonE(compbincont);   //
      comp_edge->SetBinContent(k,cal_comp);
      }*/
    Double_t cal_comp = comptonE(0.511);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,11000);

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");
    //comp_edge->SetLineColor(kBlack);
    //comp_edge->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");

    //calculating resolution
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 511keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){
      centroid = 0.511; //just to avoid a blow up at 0, 77 and 87
    }
    resolution = FWHM/centroid;
    resolutions_Na22_511keV.push_back(resolution);
    centerr511 = fitFunc->GetParError(1);
    //centroid_511.push_back(centroid);
    //centerr_511.push_back(centerr511 = fitFunc->GetParError(1));
    //numofdet.push_back(i);
    centroid_511.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_511.push_back(centroiderrbin = EsumAxis->FindBin(centerr511));
  }

  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    Na22_1274keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 1.08; 
    fitrangehigh = 1.5;

    hResolution = hGammaCalib2_Na22->ProjectionX(Form("detector_%d_1274keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib2_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    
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

    //compton
    Double_t cal_comp = comptonE(1.27454);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,3500);
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.0703165);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 1274keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = 1.27454;
    }
    resolution = FWHM/centroid;
    resolutions_Na22_1274keV.push_back(resolution);
    centerr1274 = fitFunc->GetParError(1);
    //centroid_1274.push_back(centroid);
    //centerr_1274.push_back(centerr1274 = fitFunc->GetParError(1));
    centroid_1274.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1274.push_back(centroiderrbin = EsumAxis->FindBin(centerr1274));
  }

  //Y88
  for(Int_t i = 0; i < hGammaCalib_Y88->GetNbinsY(); i++){
    Y88_898keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 0.69; 
    fitrangehigh = 1.09;

    hResolution = hGammaCalib_Y88->ProjectionX(Form("detector_%d_898keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib_Y88->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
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

    //compton
    Double_t cal_comp = comptonE(0.89804);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,3500);
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.0639627); 
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 898keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = 0.89804;
    }
    resolution = FWHM/centroid;
    resolutions_Y88_898keV.push_back(resolution);
    centerr898 = fitFunc->GetParError(1);
    //centroid_898.push_back(centroid);
    //centerr_898.push_back(centerr898 = fitFunc->GetParError(1));
    centroid_898.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_898.push_back(centroiderrbin = EsumAxis->FindBin(centerr898));
  }

  for(Int_t i = 0; i < hGammaCalib_Y88->GetNbinsY(); i++){
    Y88_1836keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 1.60; 
    fitrangehigh = 2.20;

    hResolution = hGammaCalib_Y88->ProjectionX(Form("detector_%d_1836keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib_Y88->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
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

    //compton
    Double_t cal_comp = comptonE(1.836);   
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,2000);
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.089740); 
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 1836keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = 1.8360;
    }
    resolution = FWHM/centroid;
    resolutions_Y88_1836keV.push_back(resolution);
    centerr1836 = fitFunc->GetParError(1);
    //centroid_1836.push_back(centroid);
    //centerr_1836.push_back(centerr1836 = fitFunc->GetParError(1));
    centroid_1836.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1836.push_back(centroiderrbin = EsumAxis->FindBin(centerr1836));
  }
  
  c10000->cd();
 
  for(Int_t i = 0; i < resolutions_Na22_511keV.size(); i++){  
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
  detectorresol_Y88_1836keV->SetLineColor(kGreen);
  c6->cd();

  TPad *Na22_511 = new TPad("Na22_511","",0,0,1,1);
  TPad *Na22_1274 = new TPad("Na22_1274","",0,0,1,1);
  TPad *Y88_898 = new TPad("Y88_898","",0,0,1,1);
  TPad *Y88_1836 = new TPad("Y88_1836","",0,0,1,1);
  Na22_1274->SetFillStyle(4000);
  Y88_898->SetFillStyle(4000);
  Y88_1836->SetFillStyle(4000);
  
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

  Double_t ymin2 = detectorresol_Y88_898keV->GetHistogram()->GetMinimum();
  Double_t ymax2 = detectorresol_Y88_898keV->GetHistogram()->GetMaximum();
  Double_t dy2 = (ymax2 - ymin2) / 0.8;
  Y88_898->Range(xmin-0.1*dx, ymin2-0.1*dy2, xmax+0.1*dx, ymax2+0.1*dy2);
  //Y88_898->Range(xmin-0.1*dx, ymin-0.1*dy, xmax+0.1*dx, ymax+0.1*dy);

  Double_t ymin3 = detectorresol_Y88_1836keV->GetHistogram()->GetMinimum();
  Double_t ymax3 = detectorresol_Y88_1836keV->GetHistogram()->GetMaximum();
  Double_t dy3 = (ymax3 - ymin3) / 0.8;
  Y88_1836->Range(xmin-0.1*dx, ymin3-0.1*dy3, xmax+0.1*dx, ymax3+0.1*dy3);

  Na22_1274->Draw();
  Na22_1274->cd();
  detectorresol_Na22_1274keV->Draw("LP*");
  detectorresol_Y88_898keV->Draw("LP*");
  detectorresol_Y88_1836keV->Draw("LP*");
  gPad->Update();
 
  TLegend *leg = new TLegend(0.76, 0.45, 0.86, 0.55);
  leg->SetFillColor(0);
  leg->SetTextSize(0.036);
  leg->AddEntry(detectorresol_Na22_511keV, "Resolution-511keV of Na22", "L");
  leg->AddEntry(detectorresol_Na22_1274keV, "Resolution-1274keV of Na22", "L");
  leg->AddEntry(detectorresol_Y88_898keV, "Resolution-898keV of Y88", "L");
  leg->AddEntry(detectorresol_Y88_1836keV, "Resolution-1836keV of Y88", "L");
  leg->Draw();
  gPad->Update();
  c6->cd();

  /*c10->cd();
    detectorresol_Na22_511keV->Draw("ALP*");
    detectorresol_Na22_1274keV->Draw("LP* SAME");
    detectorresol_Y88_898keV->Draw("LP* SAME");
    gPad->Update();
    c10->cd();*/

  /*c10->cd();
    detectorresol_Na22_511keV->Draw("ALP* PLC PFC");
    detectorresol_Na22_1274keV->Draw("LP* PLC PFC");
    detectorresol_Y88_898keV->Draw("LP* PLC PFC");
    detectorresol_Y88_1836keV->Draw("LP* PLC PFC");
    gPad->Update();
    gPad->BuildLegend();

    c10->cd();
    mg->Add( detectorresol_Na22_511keV );
    mg->Add( detectorresol_Na22_1274keV );
    mg->Add( detectorresol_Y88_1836keV );

    detectorresol_Y88_898keV->Draw("ALP*");
    mg->Draw("LP*");
    c10->BuildLegend();*/

  //*******************calibration
  hGammaCalib_PuBe = (TH2D*)f3->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_PuBe->SetTitle("hGammaCalib_PuBe");
  c3->cd();
  hGammaCalib_PuBe->Draw("colz");
  //hGammaCalib2_PuBe = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  
  for(Int_t i = 0; i < hGammaCalib_PuBe->GetNbinsY(); i++){
    PuBe_fits[i]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
    //prompt user for fit ranges
    fitrangelow = 3.60; 
    fitrangehigh = 4.10;
    fitrangelow2 = 4.20;
    fitrangehigh2 = 4.82;
    
    hResolution = hGammaCalib_PuBe->ProjectionX(Form("detector_%d_3940keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib_PuBe->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    fitrangelowbin2 = EsumAxis->FindBin(fitrangelow2); 
    fitrangehighbin2 = EsumAxis->FindBin(fitrangehigh2);
    
    Int_t binmax = 0,binmax2 = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    for(Int_t j = fitrangelowbin2; j <= fitrangehighbin2; j++){
      Int_t temp2 = hResolution->GetBinContent(j);
      if(temp2 > maxbincontent2){
	maxbincontent2 = temp2;
	binmax2 = j;
	binmaxcenter2 = hResolution->GetXaxis()->GetBinCenter(binmax2);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    /*TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;*/
    
    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,fitrangelow,fitrangehigh2,6);
    //fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(0,maxbincontent);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.219512); 
    //fitFunc->SetParameter(3,maxbincontent2-bkgdVal);
    fitFunc->SetParameter(3,maxbincontent2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,0.151507);
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh2 + 0.2);
    hResolution->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");
    centroid1 = fitFunc->GetParameter(1); 
    centroid2 = fitFunc->GetParameter(4);
    centerr3900 = fitFunc->GetParError(1);
    centerr4400 = fitFunc->GetParError(4);
    //centroid_3900.push_back(centroid = fitFunc->GetParameter(1));
    //centroid_4400.push_back(centroid = fitFunc->GetParameter(4));
    //centerr_3900.push_back(centerr3900 = fitFunc->GetParError(1));
    //centerr_4400.push_back(centerr4400 = fitFunc->GetParError(4));
    centroid_3900.push_back(centroidbin = EsumAxis->FindBin(centroid1));
    centroid_4400.push_back(centroidbin2 = EsumAxis->FindBin(centroid2));
    centerr_3900.push_back(centroiderrbin = EsumAxis->FindBin(centerr3900));
    centerr_4400.push_back(centroiderrbin2 = EsumAxis->FindBin(centerr4400));
  }
  
  //vector of literature energies
  //vector<Int_t> LitEnergies = {511,1274,898,1836,3900,4400};
  vector<Double_t> LitEnergies = {511,1274,898,1836,3900,4400};
  vector<vector<Int_t>> channels{centroid_511,centroid_1274,centroid_898,centroid_1836,centroid_3900,centroid_4400};
  /*for(Int_t i = 0; i < ){
    for(Int_t i = 0; i < LitEnergies.size(); i++){
    //calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_511.at(j));
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_511.at(j));
    }
    }*/
  for(int i = 0; i < centroid_511.size(); i++){
    cout << "For detector " << i << ", c511 = " << centroid_511[i] << ", c1274 = " << centroid_1274[i]  << ", c898 = " << centroid_898[i] << ", c1836 = " << centroid_1836[i] << ", c3900 = " << centroid_3900[i] << ", c4400 = " << centroid_4400[i] << endl;
  }
  
  for(int i = 0; i < centroid_511.size(); i++){ 
    calibvector[i]->cd();
    //cout << "i = " << i << endl;
    for(int j = 0; j < LitEnergies.size(); j++){
      //cout << "j = " << j << endl;
      if(j == 0){
	detectorcalibs[i].SetPoint(i, centroid_511.at(i), LitEnergies.at(j));
      }
      if(j == 1){
	detectorcalibs[i].SetPoint(i, centroid_1274.at(i), LitEnergies.at(j));
      }
      if(j == 2){
	detectorcalibs[i].SetPoint(i, centroid_898.at(i), LitEnergies.at(j));
      }
      if(j == 3){
	detectorcalibs[i].SetPoint(i, centroid_1836.at(i), LitEnergies.at(j));
      }
      if(j == 4){
	detectorcalibs[i].SetPoint(i, centroid_3900.at(i), LitEnergies.at(j));
      }
      if(j == 5){
	detectorcalibs[i].SetPoint(i, centroid_4400.at(i), LitEnergies.at(j));
      }
    }
    //detectorcalibs[i].SetMarkerStyle(20);
    detectorcalibs[i].Draw("AP*");
  }

  /*for(Int_t i = 0; i < centroid_511.size(); i++){
    for(int j = 0; j < LitEnergies.size(); j++){
    //TotalCalibration->SetPoint(i, centroid_511.at(i), LitEnergies.at(j));
    TotalCalibration->SetPoint(i, centroid_511.at(i), LitEnergies.at(j));
    }
    }*/

  /*for(int i = 0; i < detcalibrations.size(); i++){
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    TotalCalibration->SetPoint(i, centroid_511.at(i), LitEnergies.at(j));
    }
    if(j == 1){
    TotalCalibration->SetPoint(i, centroid_1274.at(i), LitEnergies.at(j));
    }
    if(j == 2){
    TotalCalibration->SetPoint(i, centroid_898.at(i), LitEnergies.at(j));
    }
    if(j == 3){
    TotalCalibration->SetPoint(i, centroid_1836.at(i), LitEnergies.at(j));
    }
    if(j == 4){
    TotalCalibration->SetPoint(i, centroid_3900.at(i), LitEnergies.at(j));
    }
    if(j == 5){
    TotalCalibration->SetPoint(i, centroid_4400.at(i), LitEnergies.at(j));
    }
    }
    }*/

  /*for(Int_t i = 0; i < LitEnergies.size(); i++){
    for(Int_t j = 0; j < centroid_3900.size(); j++){
    if(i == 0){
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_511.at(j));
    }
    if(i == 1){
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_1274.at(j));
    }
    if(i== 2){
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_898.at(j));
    }
    if(i == 3){
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_1836.at(j));
    }
    if(i == 4){
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_3900.at(j));
    }
    if(i== 5){
    calibrations[j]->SetPoint(calibrations[j]->GetN(),LitEnergies.at(i),centroid_4400.at(j));
    }
    }
    }*/
  cout << "we're here **************" << endl;

  /*for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    c1a = new TCanvas(Form("HW_Thresholdfits_%d,",i));
    c4 = new TCanvas(Form("Na22_511keV_%d",i));
    c5 = new TCanvas(Form("Na22_1274keV_%d",i));
    c7 = new TCanvas(Form("Y88_898keV_%d",i));
    c8 = new TCanvas(Form("Y88_1836keV_%d",i));
    c12 = new TCanvas(Form("PuBe_%d",i));
    detthresholdfits.push_back(c1a);
    Na22_511keVfits.push_back(c4);
    Na22_1274keVfits.push_back(c5);
    Y88_898keVfits.push_back(c7);
    Y88_1836keVfits.push_back(c8);
    PuBe_fits.push_back(c12);
    }*/
  
  /*vector<Double_t> vectorofzeros;
    TGraph *calib = new TGraphErrors();
    //Concatenating centroid vectors and their errors   //TGraph *calibration = new TGraph();
    vector<Double_t> centroid_vector,centroiderr_vector,vectorofzeros;
    //centroid_vector.insert(centroid_vector.end(),centroid_511.begin(), centroid_511.end(), centroid_1274.begin(), centroid_1274.end());
    centroid_vector.insert(centroid_vector.end(), centroid_511.begin(), centroid_511.end());
    centroid_vector.insert(centroid_vector.end(), centroid_1274.begin(), centroid_1274.end());
    centroid_vector.insert(centroid_vector.end(), centroid_898.begin(), centroid_898.end());
    centroid_vector.insert(centroid_vector.end(), centroid_1836.begin(), centroid_1836.end());
    centroid_vector.insert(centroid_vector.end(), centroid_3900.begin(), centroid_3900.end());
    centroid_vector.insert(centroid_vector.end(), centroid_4400.begin(), centroid_4400.end());
  
    centroiderr_vector.insert(centroiderr_vector.end(), centerr_511.begin(), centerr_511.end());
    centroiderr_vector.insert(centroiderr_vector.end(), centerr_1274.begin(), centerr_1274.end());
    centroiderr_vector.insert(centroiderr_vector.end(), centerr_898.begin(), centerr_898.end());
    centroiderr_vector.insert(centroiderr_vector.end(), centerr_1836.begin(), centerr_1836.end());
    centroiderr_vector.insert(centroiderr_vector.end(), centerr_3900.begin(), centerr_3900.end());
    centroiderr_vector.insert(centroiderr_vector.end(), centerr_4400.begin(), centerr_4400.end());

    cout << "size of centroid vector = " << centroid_vector.size() << ", size of error vector = " << centroiderr_vector.size() << endl;
  
    for(Int_t i = 0; i < centroid_511.size(); i++){
    //auto calib = new TGraphErrors(centroid_511.size(),&numofdet[i],&centroid_511[i],&vectorofzeros[i],&centerr_511[i]);
    //auto calib = new TGraphErrors(centroid_511.size(),&numofdet.at(i),&centroid_511.at(i),&vectorofzeros.at(i),&centerr_511.at(i));
    //auto calib = new TGraph(centroid_511.size(),&numofdet.at(i),&centroid_511.at(i),&vectorofzeros.at(i),&centerr_511.at(i));
    //auto calib->SetPoint(centroid_511.size(),&numofdet.at(i),&centroid_511.at(i),&vectorofzeros.at(i),&centerr_511.at(i)); 
    }
 
    for(Int_t i = 0; i < centroid_511.size(); i++){
    auto calib = new TGraphErrors(centroid_511.size(),numofdet.at(i),centroid_511.at(i));
    //auto calib = new TGraphErrors(centroid_vector.size(),i,&centroid_511[0],vectorofzeros,centerr_511);
    }

    for(Int_t i = 0; i < centroid_511.size(); i++){
    //auto calib = new TGraphErrors(162,i,centroid_511[i],0,centerr_511[i]);
    //auto calib = new TGraphErrors(162,i,centroid_511.at(i),0,centerr_511.at(i));
    //auto calib = new TGraphErrors(162,i,centroid_511[i],vectorofzeros[i],centerr_511[i]);
    //auto calib = new TGraphErrors(162,i,centroid_511.at(i),vectorofzeros.at(i),centerr_511.at(i));
    auto calib = new TGraphErrors(centroid_vector.size(),i,centroid_511,vectorofzeros,centerr_511);
    }

    for(Int_t i = 0; i < centroid_vector.size(); i++){
    calibration->SetPoint(calibration->GetN(),i,centroid_vector.at(i));
    }

    for(Int_t i = 0; i < centroid_511.size(); i++){  
    ctroid511->SetPoint(ctroid511->GetN(),i,centroid_511.at(i));
    ctroid511err->SetPoint(ctroid511err->GetN(),i,centerr_511.at(i));
    //ctroid511err->SetPoint(ctroid511err->GetN(),i,&(centerr_511[i]),0,&(centerr_511[i]));   ////
    //ctroid511err->SetPoint(ctroid511err->GetN(),i,centroid_511.at(i),0,centerr_511.at(i));
    ctroid1274->SetPoint(ctroid1274->GetN(),i,centroid_1274.at(i));
    ctroid1274err->SetPoint(ctroid1274err->GetN(),i,centerr_1274.at(i));
    ctroid898->SetPoint(ctroid898->GetN(),i,centroid_898.at(i));
    ctroid898err->SetPoint(ctroid898err->GetN(),i,centerr_898.at(i));
    ctroid1836->SetPoint(ctroid1836->GetN(),i,centroid_1836.at(i));
    ctroid1836err->SetPoint(ctroid1836err->GetN(),i,centerr_1836.at(i));
    ctroid3900->SetPoint(ctroid3900->GetN(),i,centroid_3900.at(i));
    ctroid3900err->SetPoint(ctroid3900err->GetN(),i,centerr_3900.at(i));
    ctroid4400->SetPoint(ctroid4400->GetN(),i,centroid_4400.at(i));
    ctroid4400err->SetPoint(ctroid4400err->GetN(),i,centerr_4400.at(i));
    }*/



  //*******************Multi-Step Cascade 
  //get the esum-gated 3D histograms for Cd114 target, place multiplicity cuts and project into 2D histograms 
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));     
    hEn_Ecl_M2 = (TH3D*)hEn_Ecl_M->Clone("Cd114_hEn_Ecl_M2");
    hEn_Ecl_M3 = (TH3D*)hEn_Ecl_M->Clone("Cd114_hEn_Ecl_M3");
    hEn_Ecl_M420 = (TH3D*)hEn_Ecl_M->Clone("Cd114_hEn_Ecl_M420");

    Int_t mlt2bin = hEn_Ecl_M->GetZaxis()->FindBin(2);
    Int_t mlt3bin = hEn_Ecl_M->GetZaxis()->FindBin(3);
    Int_t mlt4bin = hEn_Ecl_M->GetZaxis()->FindBin(4);
    Int_t mlt20bin = hEn_Ecl_M->GetZaxis()->FindBin(20);

    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D(Form("yx%d_%d",i,120));  //all multiplicities
    Cd114_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd114_Ecl_En.push_back(hEcl_En);

    //hEn_Ecl_M2 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRange(mlt2bin,mlt2bin);
    //hEn_Ecl_M2->GetZaxis()->SetRangeUser(2,2);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D(Form("yx%d_%d",i,2));
    Cd114_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd114_Ecl_En2.push_back(hEcl_En2);

    //hEn_Ecl_M3 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRange(mlt3bin,mlt3bin);
    //hEn_Ecl_M3->GetZaxis()->SetRangeUser(3,3);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D(Form("yx%d_%d",i,3));
    Cd114_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd114_Ecl_En3.push_back(hEcl_En3);
    
    //hEn_Ecl_M420 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRange(mlt4bin,mlt20bin);
    //hEn_Ecl_M420->GetZaxis()->SetRangeUser(4,20);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D(Form("yx%d_%d",i,420));
    Cd114_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd114_Ecl_En420.push_back(hEcl_En420);
  }

  //get the esum-gated 3D histograms for Cd113 target, place multiplicity cuts and project into 2D histograms 
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));     
    hEn_Ecl_M2 = (TH3D*)hEn_Ecl_M->Clone("Cd113_hEn_Ecl_M2");
    hEn_Ecl_M3 = (TH3D*)hEn_Ecl_M->Clone("Cd113_hEn_Ecl_M3");
    hEn_Ecl_M420 = (TH3D*)hEn_Ecl_M->Clone("Cd113_hEn_Ecl_M420");

    Int_t mlt2bin = hEn_Ecl_M->GetZaxis()->FindBin(2);
    Int_t mlt3bin = hEn_Ecl_M->GetZaxis()->FindBin(3);
    Int_t mlt4bin = hEn_Ecl_M->GetZaxis()->FindBin(4);
    Int_t mlt20bin = hEn_Ecl_M->GetZaxis()->FindBin(20);

    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D("yx");   //all multiplicities
    Cd113_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd113_Ecl_En.push_back(hEcl_En);

    //hEn_Ecl_M2 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRange(mlt2bin,mlt2bin);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D("yx");
    Cd113_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd113_Ecl_En2.push_back(hEcl_En2);

    //hEn_Ecl_M3 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRange(mlt3bin,mlt3bin);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D("yx");
    Cd113_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd113_Ecl_En3.push_back(hEcl_En3);
    
    //hEn_Ecl_M420 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRange(mlt4bin,mlt20bin);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D("yx");
    Cd113_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd113_Ecl_En420.push_back(hEcl_En420);
  }
  //get the esum-gated 3D histograms for Cd112 target, place multiplicity cuts and project into 2D histograms 
  for(Int_t i = 0; i < 10; i++){
    hEn_Ecl_M = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));     //all multiplicities    
    hEn_Ecl_M2 = (TH3D*)hEn_Ecl_M->Clone("Cd112_hEn_Ecl_M2");
    hEn_Ecl_M3 = (TH3D*)hEn_Ecl_M->Clone("Cd112_hEn_Ecl_M3");
    hEn_Ecl_M420 = (TH3D*)hEn_Ecl_M->Clone("Cd112_hEn_Ecl_M420");

    Int_t mlt2bin = hEn_Ecl_M->GetZaxis()->FindBin(2);
    Int_t mlt3bin = hEn_Ecl_M->GetZaxis()->FindBin(3);
    Int_t mlt4bin = hEn_Ecl_M->GetZaxis()->FindBin(4);
    Int_t mlt20bin = hEn_Ecl_M->GetZaxis()->FindBin(20);

    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D("yx");
    Cd112_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd112_Ecl_En.push_back(hEcl_En);

    //hEn_Ecl_M2 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 2
    hEn_Ecl_M2->GetZaxis()->SetRange(mlt2bin,mlt2bin);
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D("yx");
    Cd112_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd112_Ecl_En2.push_back(hEcl_En2);

    //hEn_Ecl_M3 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));    //multiplicity 3
    hEn_Ecl_M3->GetZaxis()->SetRange(mlt3bin,mlt3bin);
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D("yx");
    Cd112_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd112_Ecl_En3.push_back(hEcl_En3);
    
    //hEn_Ecl_M420 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));  //multiplicities 4 to 20
    hEn_Ecl_M420->GetZaxis()->SetRange(mlt4bin,mlt20bin);
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D("yx");
    Cd112_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd112_Ecl_En420.push_back(hEcl_En420);
  }
  TAxis *neutronE_axis = Cd114_Ecl_En[1]->GetXaxis();

  //get the bin numbers corresponding to boundaries of resonances in Cd114(n,g) reaction
  for(Int_t i = 0; i < Cd114lowbound.size(); i++){
    Cd114lowbins.push_back(neutronE_axis->FindBin(Cd114lowbound[i]));
    Cd114upbins.push_back(neutronE_axis->FindBin(Cd114upbound[i]));
  }
  //make projections
  for(Int_t i = 0; i < Cd114lowbins.size(); i ++){
    Cd114_ng_all.push_back(Cd114_Ecl_En[0]->ProjectionY(Form("hCd114ng_%deV_allmult",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i]));//esum gated on 5.8 to 6.4, all mult
    Cd114_ng_mult2.push_back(Cd114_Ecl_En2[0]->ProjectionY(Form("hCd114ng_%deV_mult2",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 2
    Cd114_ng_mult3.push_back(Cd114_Ecl_En3[0]->ProjectionY(Form("hCd114ng_%deV_mult3",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 3
    Cd114_ng_mult420.push_back(Cd114_Ecl_En420[0]->ProjectionY(Form("hCd114_%deV_mult420",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i]));//esum gated on 5.8 to 6.4, mult 4 to 20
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

  for(Int_t i = 0; i < detthresholdfits.size(); i++){
    detthresholdfits[i]->Write();
  }

  for(Int_t i = 0; i < Na22_511keVfits.size(); i++){
    Na22_511keVfits[i]->Write();
    Na22_1274keVfits[i]->Write();
  }
  
  for(Int_t i = 0; i <  Y88_898keVfits.size(); i++){
    Y88_898keVfits[i]->Write();
    Y88_1836keVfits[i]->Write();
  }
  c6->Write();
  c10->Write();
  detectorresol_Na22_511keV->Write();
  detectorresol_Na22_1274keV->Write();
  detectorresol_Y88_898keV->Write();
  for(Int_t i = 0; i < PuBe_fits.size(); i++){
    PuBe_fits[i]->Write();
  }
  
  for(Int_t i = 0; i < centroid_511.size(); i++){
    //detectorcalibs[i].Write("detectorxx");
    calibvector[i]->Write();
  }
  TotalCalibration->Write("calibrations");

  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd114_En_Ecl_Mcl[i]->Write("Cd114_En_Ecl_All_Mcl_3D");
    Cd114_Ecl_En[i]->Write("Cd114_Ecl_En_All_Mcl");
    Cd114_En_Ecl_Mult2[i]->Write("Cd114_En_Ecl_M2_3D");
    Cd114_Ecl_En2[i]->Write("Cd114_Ecl_En_M2");
    Cd114_En_Ecl_Mult3[i]->Write("Cd114_En_Ecl_M3_3D");
    Cd114_Ecl_En3[i]->Write("Cd114_Ecl_En_M3");
    Cd114_En_Ecl_Mult420[i]->Write("Cd114_En_Ecl_M4_20_3D");
    Cd114_Ecl_En420[i]->Write("Cd114_Ecl_En_M4_20");
  }
  for(Int_t i = 0; i < Cd114_ng_mult2.size(); i++){
    Cd114_ng_mult2[i]->Write();
    Cd114_ng_mult3[i]->Write();
    Cd114_ng_mult420[i]->Write();
    Cd114_ng_all[i]->Write();
  }

  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd113_En_Ecl_Mcl[i]->Write("Cd113_En_Ecl_All_Mcl_3D");
    Cd113_Ecl_En[i]->Write("Cd113_Ecl_En_All_Mcl");
    Cd113_En_Ecl_Mult2[i]->Write("Cd113_En_Ecl_M2_3D");
    Cd113_Ecl_En2[i]->Write("Cd113_Ecl_En_M2");
    Cd113_En_Ecl_Mult3[i]->Write("Cd113_En_Ecl_M3_3D");
    Cd113_Ecl_En3[i]->Write("Cd114_Ecl_En_M3");
    Cd113_En_Ecl_Mult420[i]->Write("Cd113_En_Ecl_M4_20_3D");
    Cd113_Ecl_En420[i]->Write("Cd113_Ecl_En_M4_20");
  }
  for(Int_t i = 0; i < Cd113_ng.size(); i++){
    Cd113_ng[i]->Write();
  }
  
  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    Cd112_En_Ecl_Mcl[i]->Write("Cd112_En_Ecl_All_Mcl_3D");
    Cd112_Ecl_En[i]->Write("Cd112_Ecl_En_All_Mcl");
    Cd112_En_Ecl_Mult2[i]->Write("Cd112_En_Ecl_M2_3D");
    Cd112_Ecl_En2[i]->Write("Cd112_Ecl_En_M2");
    Cd112_En_Ecl_Mult3[i]->Write("Cd112_En_Ecl_M3_3D");
    Cd112_Ecl_En3[i]->Write("Cd112_Ecl_En_M3");
    Cd112_En_Ecl_Mult420[i]->Write("Cd112_En_Ecl_M4_20_3D");
    Cd112_Ecl_En420[i]->Write("Cd112_Ecl_En_M4_20");
  }
  for(Int_t i = 0; i < Cd112_ng.size(); i++){
    Cd112_ng[i]->Write();
  }







  
  fout->Write();
}
