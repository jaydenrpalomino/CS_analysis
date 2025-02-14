#include <stdint.h>
#include <stdlib.h>   
#include <string.h>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include "TH1.h"
#include "TF1.h"
#include "TH2.h"
#include "TF2.h"
#include "TH3.h"
#include "TTree.h"
#include "TPad.h"
#include "TGaxis.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TStyle.h"
#include <TSystem.h>
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
#include "TPave.h"
#include "TText.h"
#include "TPaveText.h"
#include "TPaveStats.h"
#include "diceboxinput.h"
#include "TMultiGraph.h"


using namespace std;

//Linear background function
Double_t linearbkgnd(Double_t *x, Double_t *par) {
  return par[0] + par[1]*x[0];
}

//Sum of background and peak function
Double_t fitFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3] + par[4]*x[0];
}

//gaussian Peak function
Double_t gaussianpeak(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*((x[0]-par[1])/par[2])*((x[0]-par[1])/par[2]));
}

//Two gaussian
Double_t TwoGFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3]*exp(-0.5*pow(((x[0]-par[4])/par[5]),2));
}

//compton_edge
Double_t comptonE(Double_t E){  
  return (2 * E * E)/(2 * E + 0.511);
} 



void quadcalib(){

  //output file
  TFile *fout = new TFile("/data/lansce/analysis/yields/dicebox_calibration.root","RECREATE");

  ofstream calibideal_tutu;
  calibideal_tutu.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/calibideal_tutu2020.txt",ofstream::out);

  //uncalibrated files
  //Na22 input file
  TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_22Na_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //PuBe input file 
  TFile *f3 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_PuBe_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //Y88 input file
  TFile *f8 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_88Y_10ns_CW_0ns_CBT_0ns_DEBT.root");

  //calibrated files
  TFile *Na22_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_Na22_10ns_CW_0ns_CBT_0ns_DEBT_Calibrated_new.root");
  TFile *Y88_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_88Y_10ns_CW_0ns_CBT_0ns_DEBT_Calibrated_new.root");
  TFile *PuBe_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_PuBe_10ns_CW_0ns_CBT_0ns_DEBT_Calibrated_new.root");

  //canvass
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  TCanvas *c1a = new TCanvas();
  TCanvas *c1b = new TCanvas("hGamma_Na22");
  TCanvas *c2 = new TCanvas("hGammaCalib_Cd114");
  TCanvas *c3 = new TCanvas("hGammaCalib_PuBe");
  TCanvas *c4 = new TCanvas();
  TCanvas *c4a = new TCanvas();
  TCanvas *c5 = new TCanvas();
  TCanvas *c5a = new TCanvas();
  TCanvas *c7 = new TCanvas();
  TCanvas *c7a = new TCanvas();
  TCanvas *c8 = new TCanvas();
  TCanvas *c8a = new TCanvas();
  TCanvas *c12 = new TCanvas();
  TCanvas *c12a = new TCanvas();
  TCanvas *c81 = new TCanvas();
  TCanvas *c90 = new TCanvas("hGammaCalibNa22_quadcalib");//for calibration checks
  TCanvas *c91 = new TCanvas("hGammaCalibY88_quadcalib");
  TCanvas *c92 = new TCanvas("hGammaCalibPuBe_quadcalib");
  TCanvas *c93 = new TCanvas();
  TCanvas *c94 = new TCanvas();
  TCanvas *c95 = new TCanvas();
  TCanvas *c96 = new TCanvas();
  TCanvas *c97 = new TCanvas();
  TCanvas *c100 = new TCanvas("Centroids_before_and_after_calibration");
  TCanvas *c10000 = new TCanvas();

  //TGraphs
  TGraphErrors *channellinck = new TGraphErrors[162];
  TGraphErrors *channelquadck = new TGraphErrors[162];
  TGraph *quadcalib_before = new TGraph();
  TGraph *quadcalib_before511 = new TGraph();
  TGraph *quadcalib_before1274 = new TGraph();
  TGraph *quadcalib_before898 = new TGraph();
  TGraph *quadcalib_before1836 = new TGraph();
  TGraph *quadcalib_before4400 = new TGraph();
  TGraph *quadcalib_before511clone = new TGraph(); 
  TGraph *quadcalib_before1274clone = new TGraph();
  TGraph *quadcalib_before898clone = new TGraph(); 
  TGraph *quadcalib_before1836clone = new TGraph();
  TGraph *quadcalib_before4400clone = new TGraph();

  TGraph *quadcalib_after = new TGraph();
  TGraph *quadcalib_after511 = new TGraph();
  TGraph *quadcalib_after1274 = new TGraph();
  TGraph *quadcalib_after898 = new TGraph();
  TGraph *quadcalib_after1836 = new TGraph();
  TGraph *quadcalib_after4400 = new TGraph();


  //vector of canvasses
  vector<TCanvas*> detthresholdfits,Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits, Y88_1836keVfits, PuBe_fits;
  vector<TCanvas*> Na22_511keV_channels,Na22_1274keV_channels,Y88_898keV_channels,Y88_1836keV_channels,PuBe_channels,calibchannelhighE;
  vector<TCanvas*> Na22_511quadcalib, Na22_1274quadcalib,Y88_898quadcalib,Y88_1836quadcalib,PuBequadcalib;

  //hists
  TH2D *hGammaCalib_Na22,*hGammaCalib2_Na22,*hGammaCalib_Cd114,*hGammaCalib2_Cd114,*hGammaCalib_PuBe,*hGammaCalib_Ba133,*hGammaCalib_Y88;
  TH2D *hGammaCalib_Na22_calibrated,*hGammaCalib_Y88_calibrated,*hGammaCalib_PuBe_calibrated;
  TH2D *hGamma_Na22,*hGamma_Y88,*hGamma_PuBe;
  TH2D *hGammaCalibNa22_quadcalib,*hGammaCalibY88_quadcalib,*hGammaCalibPuBe_quadcalib; //check quad calib
  TH1D *hResolution;
  
  //vectors and all
  Double_t centroid,centroid1,centroid2,centerr511,centerr1274,centerr898,centerr1836,centerr3900,centerr4400,sigmaerr,sigmaerr39,sigmaerr44,sigma1,sigma2;
  vector<Int_t> centroid_511,centerr_511,centroid_1274,centerr_1274,centroid_898,centerr_898,centroid_1836,centerr_1836,centroid_3900,centerr_3900,centroid_4400,centerr_4400;
  vector<Double_t> centroid_511channel,centroid_511channelerr,centroid_1274channel,centroid_1274channelerr,centroid_898channel,centroid_898channelerr,centroid_1836channel,centroid_1836channelerr,centroid_3900channel,centroid_3900channelerr,centroid_4400channel,centroid_4400channelerr;
  vector<Double_t> channelcntroids,channnelcentroider,channelp0,channelp1,channelp2;
  vector<Double_t> centroid511bfquad,centroid1274bfquad,centroid898bfquad,centroid1836bfquad,centroid3900bfquad,centroid4400bfquad;
  vector<Double_t> centroid511quad,centroid511quader,centroid1274quad,centroid1274quader,centroid898quad,centroid898quader,centroid1836quad,centroid1836quader,centroid3900quad,centroid3900quader,centroid4400quad,centroid4400quader;
  vector<Double_t> centroid4400bfquadr,centroid4400afquadr;
  Int_t dd = 0;

  vector<Double_t> LitEnergies = {511.0,1274.537,898.036,1836.052,3928.82,4439.82}; //{511.006,1274.537,898.036,1836.052,3900,4400};
  vector<Double_t> LitEnergiesErr = {0.0,0.003,0.004,0.013,0.0,0.21};              // 3900 keV uncertainty is assumed

  //hists before calibration
  hGammaCalib_Na22 = (TH2D*)f1->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Na22->SetTitle("hGammaCalib_Na22");
  c1->cd();
  hGammaCalib_Na22->Draw("colz");
  hGammaCalib2_Na22 = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  hGamma_Na22 = (TH2D*)f1->Get("ISlow_ID_gamma");
  c1b->cd();
  hGamma_Na22->Draw("colz");

  hGammaCalib_Y88 = (TH2D*)f8->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Y88->SetTitle("hGammaCalib_Y88");
  hGamma_Y88 = (TH2D*)f8->Get("ISlow_ID_gamma");

  hGammaCalib_PuBe = (TH2D*)f3->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_PuBe->SetTitle("hGammaCalib_PuBe");
  c3->cd();
  hGammaCalib_PuBe->Draw("colz");
  hGamma_PuBe = (TH2D*)f3->Get("ISlow_ID_gamma");

  //hists after calibration
  hGammaCalibNa22_quadcalib = (TH2D*)Na22_calibrated->Get("ESlow_ID_gammaNoPU");
  c90->cd();
  hGammaCalibNa22_quadcalib->Draw("colz");

  hGammaCalibY88_quadcalib = (TH2D*)Y88_calibrated->Get("ESlow_ID_gammaNoPU");
  c91->cd();
  hGammaCalibY88_quadcalib->Draw("colz");

  hGammaCalibPuBe_quadcalib = (TH2D*)PuBe_calibrated->Get("ESlow_ID_gammaNoPU");
  c92->cd();
  hGammaCalibPuBe_quadcalib->Draw("colz");


  //vector of canvasses 
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    c4 = new TCanvas(Form("Na22_511keV_%d",i));
    c4a = new TCanvas(Form("Na22_511keV_channel_%d",i));
    c5 = new TCanvas(Form("Na22_1274keV_%d",i));
    c5a = new TCanvas(Form("Na22_1274keV_channel_%d",i));
    c7 = new TCanvas(Form("Y88_898keV_%d",i));
    c7a = new TCanvas(Form("Y88_898keV_channel_%d",i));
    c8 = new TCanvas(Form("Y88_1836keV_%d",i));
    c8a = new TCanvas(Form("Y88_1836keV_channel_%d",i));
    c12 = new TCanvas(Form("PuBe_%d",i));
    c12a = new TCanvas(Form("PuBe_channel_%d",i));
    c81 = new TCanvas(Form("channelcalib_%d",i));
    c93 = new TCanvas(Form("Na22_511keV_calibrated_%d",i));
    c94 = new TCanvas(Form("Na22_1274keV_calibrated_%d",i));
    c95 = new TCanvas(Form("Y88_898keV_calibrated_%d",i));
    c96 = new TCanvas(Form("Y88_1836keV_calibrated_%d",i));
    c97 = new TCanvas(Form("PuBe_calibrated_%d",i));
    
    Na22_511keVfits.push_back(c4);
    Na22_511keV_channels.push_back(c4a);
    Na22_1274keVfits.push_back(c5);
    Na22_1274keV_channels.push_back(c5a);
    Y88_898keVfits.push_back(c7);
    Y88_898keV_channels.push_back(c7a);
    Y88_1836keVfits.push_back(c8);
    Y88_1836keV_channels.push_back(c8a);
    PuBe_fits.push_back(c12);
    PuBe_channels.push_back(c12a);
    calibchannelhighE.push_back(c81);
    Na22_511quadcalib.push_back(c93);
    Na22_1274quadcalib.push_back(c94);
    Y88_898quadcalib.push_back(c95);
    Y88_1836quadcalib.push_back(c96);
    PuBequadcalib.push_back(c97);
  }

  //********First fit and get the centroids and errors for the individual lines of each source***************************
  //Na22 511keV (in channel numbers)
  for(Int_t i = 0; i < hGamma_Na22->GetNbinsY(); i++){
    Na22_511keV_channels[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 1200; 
    fitrangehigh = 2200;

    hResolution = hGamma_Na22->ProjectionX(Form("detchannel_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGamma_Na22->GetXaxis();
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
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr511 = fitFunc->GetParError(1);
    if(centroid == 0){
      centroid = -1801.37; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_511channel.push_back(centroid);
    centroid_511channelerr.push_back(centerr511);
  }

  //Na22 1274keV (in channel numbers)
  for(Int_t i = 0; i < hGamma_Na22->GetNbinsY(); i++){
    Na22_1274keV_channels[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 4000; 
    fitrangehigh = 5000;

    hResolution = hGamma_Na22->ProjectionX(Form("detchannel_%d_1274keV",i),i,i);
    TAxis *EsumAxis = hGamma_Na22->GetXaxis();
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
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);   

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr1274 = fitFunc->GetParError(1);
    if(centroid == 0){
      centroid = -4489.64; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_1274channel.push_back(centroid);
    centroid_1274channelerr.push_back(centerr1274);
  }

  //Y88 898keV (in channel numbers)
  for(Int_t i = 0; i < hGamma_Y88->GetNbinsY(); i++){
    Y88_898keV_channels[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 2605; 
    fitrangehigh = 3600;

    hResolution = hGamma_Y88->ProjectionX(Form("detchannel_%d_898keV",i),i,i);
    TAxis *EsumAxis = hGamma_Y88->GetXaxis();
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
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);   

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr898 = fitFunc->GetParError(1);
    if(centroid == 0){
      centroid = -3258.9; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_898channel.push_back(centroid);
    centroid_898channelerr.push_back(centerr898);
  }

  //Y88 1836keV (in channel numbers)
  for(Int_t i = 0; i < hGamma_Y88->GetNbinsY(); i++){
    Y88_1836keV_channels[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 6100; 
    fitrangehigh = 7500;

    hResolution = hGamma_Y88->ProjectionX(Form("detchannel_%d_1836keV",i),i,i);
    TAxis *EsumAxis = hGamma_Y88->GetXaxis();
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
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr1836 = fitFunc->GetParError(1);
    if(centroid == 0){
      centroid = -6710.99; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_1836channel.push_back(centroid);
    centroid_1836channelerr.push_back(centerr1836);
  }

  //PuBe 4.4 MeV peak fit (in channel numbers)
  for(Int_t i = 0; i < hGamma_PuBe->GetNbinsY(); i++){
    PuBe_channels[i]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
    //prompt user for fit ranges
    fitrangelow = 13000;   
    fitrangehigh = 14700; 
    fitrangelow2 = 15300;  
    fitrangehigh2 = 17000;
    
    hResolution = hGamma_PuBe->ProjectionX(Form("detect_%d_PuBe",i),i,i);
    TAxis *EsumAxis = hGamma_PuBe->GetXaxis();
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
    //linear fit for background
    TF1 *linfit = new TF1("linfit",linearbkgnd,10500,11500,2);  //linear fit for bkgrnd
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    Double_t bkgdVal2 = linfit->Eval(binmaxcenter2);    
    //linear fit for 4.4 MeV background
    TF1 *linfit4MeV = new TF1("linfit4MeV",linearbkgnd,19000,21000,2);
    hResolution->Fit(linfit4MeV,"MQR");
    linfit4MeV->SetLineColor(kGreen);
    Double_t bkgndvalue = linfit4MeV->Eval(binmaxcenter2);

    //3.9 MeV and 4.4 MeV peaks fitted together
    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,fitrangelow,fitrangehigh2,6);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,800);    //0.219512
    fitFunc->SetParameter(3,maxbincontent2-bkgdVal2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,450);    //0.151507
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh2 + 708.0);
    hResolution->Draw();
    fitFunc->Draw("same");
    //linfit4MeV->Draw("same");

    centroid1 = fitFunc->GetParameter(1); 
    centerr3900 = fitFunc->GetParError(1);
    centroid2 = fitFunc->GetParameter(4);
    centerr4400 = fitFunc->GetParError(4);
    Double_t width4MeV = fitFunc->GetParameter(5);

    //fit of 4.4 MeV peak alone
    TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,centroid2-450,centroid2+700,3);
    fitfunc4MeV->SetParameter(0,maxbincontent2-bkgndvalue);
    fitfunc4MeV->SetParameter(1,centroid2);
    fitfunc4MeV->SetParameter(2,width4MeV);
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetLineColor(kBlack);
    fitfunc4MeV->Draw("same");
    Double_t channelcent = fitfunc4MeV->GetParameter(1);
    Double_t channelcenterr = fitfunc4MeV->GetParError(1);

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -14190.0;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -15990.0;
      channelcent = -15990.0;
    }
    if(centerr3900 < 0){
      centerr3900 = fabs(centerr3900);
    }
    if(centerr4400 < 0){
      centerr4400 = fabs(centerr4400);
      channelcenterr = fabs(channelcenterr);
    }
    centroid_3900channel.push_back(centroid1);
    centroid_3900channelerr.push_back(centerr3900);
    centroid_4400channel.push_back(centroid2);
    centroid_4400channelerr.push_back(centerr4400);
    
    channelcntroids.push_back(channelcent);
    channnelcentroider.push_back(channelcenterr);
  }

  //**********Next, make Tgraphs for each detector, fit them and write fit parameters to file to be use for new calib_ideal file*********************
  //make a TGraph of centroids for each detector and do a linear and quadratic fit   
  for(Int_t i = 0; i < centroid_1836channel.size(); i++){
    dd = 0;
    calibchannelhighE[i]->cd();
    for(Int_t j = 0; j < LitEnergies.size(); j++){
      if(j == 0){
	channellinck[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
	channellinck[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
	channelquadck[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
	channelquadck[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
      }
      if(j == 1){
	channellinck[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
	channellinck[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
	channelquadck[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
	channelquadck[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
      }
      if(j == 2){
	channellinck[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
	channellinck[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
	channelquadck[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
	channelquadck[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
      }
      if(j == 3){
	channellinck[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
	channellinck[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));
	channelquadck[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
	channelquadck[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));	
      }
      if(j == 5){
	channellinck[i].SetPoint(dd, channelcntroids.at(i), LitEnergies.at(j));
	channellinck[i].SetPointError(dd,channnelcentroider.at(i), LitEnergiesErr.at(j));
	channelquadck[i].SetPoint(dd, channelcntroids.at(i), LitEnergies.at(j));
	channelquadck[i].SetPointError(dd,channnelcentroider.at(i), LitEnergiesErr.at(j));
      }
      dd++;
    }
    channellinck[i].SetMarkerStyle(20);
    channellinck[i].GetXaxis()->SetLimits(200.0,19000.0); 
    channellinck[i].GetHistogram()->SetMinimum(200.0);
    channellinck[i].GetHistogram()->SetMaximum(5200.0);
    channellinck[i].GetXaxis()->SetTitle("Channel Number");
    channellinck[i].GetXaxis()->CenterTitle();
    channellinck[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    channellinck[i].GetYaxis()->CenterTitle();
    channellinck[i].SetTitle(Form("Detectornumber_%d",i));

    TF1 *tglneafit = new TF1("tglneafit","pol1",1500,18000); //linear fit
    tglneafit->SetParameter(0,5.56835);
    tglneafit->SetParameter(1,0.274934);
    channellinck[i].Fit(tglneafit,"MQR");
    tglneafit->SetParameter(tglneafit->GetParameter(0),tglneafit->GetParameter(1));
    channellinck[i].Fit(tglneafit,"MQR");
    channellinck[i].Fit(tglneafit,"MQR");
    channellinck[i].Fit(tglneafit,"MQR");
    tglneafit->SetLineColor(kRed);
    channellinck[i].Draw("AP");
    gPad->Modified();
    gPad->Update();

    TPaveText *st = (TPaveText*)channellinck[i].FindObject("stats"); 
    TF1 *tqdratfit = new TF1("tqdratfit","pol2",1500,18000); //quadratic fit
    tqdratfit->SetParameters(15.67,0.2754,3.595e-7);
    tqdratfit->SetLineColor(kBlue);
    channelquadck[i].Fit(tqdratfit,"MRQ");
    channelquadck[i].Fit(tqdratfit,"MRQ");
    channelquadck[i].Fit(tqdratfit,"MRQ");
    channelquadck[i].Draw("*");

    channelp0.push_back(tqdratfit->GetParameter(0));
    channelp1.push_back(tqdratfit->GetParameter(1));
    channelp2.push_back(tqdratfit->GetParameter(2));
    //cout << "params for det " << i << "  " << tqdratfit->GetParameter(0) << "  " << tqdratfit->GetParameter(1) << "  " << tqdratfit->GetParameter(2) << endl;
  } 
 
  //read and edit calib_ideal 
  vector<Double_t> calibslowoffsetvec,calibslowlinvec,caliboffsetvec,calibfastvec;
  ifstream calibidealfile("/home/kta38/lansce/CJP/DANCE_Analysis_2020/calib_ideal_2018_origcopy.dat");
  string calibline;
  while (getline(calibidealfile,calibline)){
    istringstream ss(calibline);
    string calibslowoffset;
    string calibslowlin;  
    string calibfastoffset;  
    string calibfastlin;
    ss >> calibslowoffset;
    ss >> calibslowoffset;
    ss >> calibslowlin;
    ss >> calibfastoffset;
    ss >> calibfastoffset;
    ss >> calibfastlin;
    calibslowoffsetvec.push_back(atof(calibslowoffset.c_str()));
    calibslowlinvec.push_back(atof(calibslowlin.c_str()));
    caliboffsetvec.push_back(atof(calibfastoffset.c_str()));
    calibfastvec.push_back(atof(calibfastlin.c_str()));
    //cout << "calib_ideal " << calibslowoffset << " " << calibslowlin << " " << calibfastoffset << " " << calibfastlin << endl;
  }
  //add quadratic term from fits above to calib ideal and save to file
  for(Int_t i = 0; i < caliboffsetvec.size(); i++){ //************************************************************************ quadratic parameter************
    if(i == 0 || i == 77 || i == 87 || i >= 162){
      channelp0[i] = 0.;
      channelp1[i] = 0.;
      channelp2[i] = 0.;
    }
    cout << i << " " << calibslowoffsetvec[i] << " " << calibslowlinvec[i] << " " << channelp2[i] << " " << caliboffsetvec[i] << " " << calibfastvec[i] << endl;
    calibideal_tutu << i << " " <<calibslowoffsetvec[i]<< " " <<calibslowlinvec[i]<< " " <<channelp2[i]<< " " <<caliboffsetvec[i]<< " " <<calibfastvec[i]<< endl;
  }  
 
  c10000->cd();

  //**************With the content of calibideal_tutu, I make a new calib_ideal file and rerun the source files in other to "calibrate" them. ******************
  //Next, from the uncalibrated and calibrated histograms I fit the the lines in the ESlow_ID_gammaNoPU/hGammaCalib in order to check impact of calibration

  //*****************************before calibration
  //Na22 511keV
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    Na22_511keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);   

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

    centroid = fitFunc->GetParameter(1);
    centerr511 = fitFunc->GetParError(1);
    if(centroid == 0){
      centroid = -0.511; //just to avoid a blow up at 0, 77 and 87
    }
    centroid511bfquad.push_back(centroid);
  
    centroid_511.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_511.push_back(centroiderrbin = EsumAxis->FindBin(centerr511));
  }

  //Na22 1274keV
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
    
    centroid = fitFunc->GetParameter(1);
    centerr1274 = fitFunc->GetParError(1);
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.27454;
    }
    centroid1274bfquad.push_back(centroid);

    centroid_1274.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1274.push_back(centroiderrbin = EsumAxis->FindBin(centerr1274));
  }

  //Y88 898keV
  for(Int_t i = 0; i < hGammaCalib_Y88->GetNbinsY(); i++){
    Y88_898keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);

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
    
    centroid = fitFunc->GetParameter(1);
    centerr898 = fitFunc->GetParError(1);
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -0.89804;
    }
    centroid898bfquad.push_back(centroid);
   
    centroid_898.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_898.push_back(centroiderrbin = EsumAxis->FindBin(centerr898));
  }

  //Y88 1836 keV
  for(Int_t i = 0; i < hGammaCalib_Y88->GetNbinsY(); i++){
    Y88_1836keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
 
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);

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
    
    centroid = fitFunc->GetParameter(1);
    centerr1836 = fitFunc->GetParError(1);
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.8360;
    }
    centroid1836bfquad.push_back(centroid);
  
    centroid_1836.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1836.push_back(centroiderrbin = EsumAxis->FindBin(centerr1836));
  }

  //PuBe 4.4 MeV peak fit  
  for(Int_t i = 0; i < hGammaCalib_PuBe->GetNbinsY(); i++){
    PuBe_fits[i]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
   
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    //calculating compton edges
    Double_t comp3pt9 = comptonE(3.9);   
    Double_t comp4pt4 = comptonE(4.4);
    
    TF1 *linfit4MeV = new TF1("linfit4MeV",linearbkgnd,5.0,5.5,2);
    hResolution->Fit(linfit4MeV,"MQR");
    linfit4MeV->SetLineColor(kGreen);
    Double_t bkgndvalue = linfit4MeV->Eval(binmaxcenter2);

    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,comp3pt9,fitrangehigh2,6); //fitrangelow,fitrangehigh2
    fitFunc->SetParameter(0,maxbincontent);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.219512); 
    fitFunc->SetParameter(3,maxbincontent2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,0.151507);
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh2 + 0.2);
    hResolution->Draw();
    fitFunc->Draw("same");

    centroid1 = fitFunc->GetParameter(1); 
    centerr3900 = fitFunc->GetParError(1);
    centroid2 = fitFunc->GetParameter(4);
    centerr4400 = fitFunc->GetParError(4);
    sigma1 = fitFunc->GetParameter(2);
    sigma2 = fitFunc->GetParameter(5);

    //fit of 4.4 MeV peak
    TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,centroid2-0.1,centroid2+0.3,3);  //centroid2-0.2,centroid2+0.3
    fitfunc4MeV->SetParameter(0,maxbincontent2-bkgndvalue);
    fitfunc4MeV->SetParameter(1,centroid2);
    fitfunc4MeV->SetParameter(2,sigma2);
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetLineColor(kBlack);
    fitfunc4MeV->Draw("same");
    Double_t cntrd44 = fitfunc4MeV->GetParameter(1);

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -3.900;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -4.400;
    }
    if(centerr3900 < 0){
      centerr3900 = fabs(centerr3900);
    }
    if(centerr4400 < 0){
      centerr4400 = fabs(centerr4400);
    }
    centroid_3900.push_back(centroidbin = EsumAxis->FindBin(centroid1));
    centroid_4400.push_back(centroidbin2 = EsumAxis->FindBin(centroid2));
    centerr_3900.push_back(centroiderrbin = EsumAxis->FindBin(centerr3900));
    centerr_4400.push_back(centroiderrbin2 = EsumAxis->FindBin(centerr4400));	

    centroid3900bfquad.push_back(centroid1);
    centroid4400bfquad.push_back(centroid2);
    centroid4400bfquadr.push_back(cntrd44); //single 4.4 MeV fit
  }

  //**********************************after quadratic calibration
  //511
  for(Int_t i = 0; i < hGammaCalibNa22_quadcalib->GetNbinsY(); i++){
    Na22_511quadcalib[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    
    fitrangelow = 0.3; 
    fitrangehigh = 0.7;

    hResolution = hGammaCalibNa22_quadcalib->ProjectionX(Form("det_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibNa22_quadcalib->GetXaxis();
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);  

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
   
    centroid = fitFunc->GetParameter(1);
    centerr511 = fitFunc->GetParError(1);
    if(centroid == 0){
      //centroid = -0.511; //just to avoid a blow up at 0, 77 and 87
      centroid = 0;
    }
    centroid511quad.push_back(centroid);
    centroid511quader.push_back(centerr511);
  }

  //1274  
  for(Int_t i = 0; i < hGammaCalibNa22_quadcalib->GetNbinsY(); i++){
    Na22_1274quadcalib[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    
    fitrangelow = 1.08; 
    fitrangehigh = 1.5;

    hResolution = hGammaCalibNa22_quadcalib->ProjectionX(Form("det_%d_1274keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibNa22_quadcalib->GetXaxis();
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);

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
    
    centroid = fitFunc->GetParameter(1);
    centerr1274 = fitFunc->GetParError(1);

    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.27454;
    }
    centroid1274quad.push_back(centroid);
    centroid1274quader.push_back(centerr1274);
  }

  //898
  for(Int_t i = 0; i < hGammaCalibY88_quadcalib->GetNbinsY(); i++){
    Y88_898quadcalib[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    
    fitrangelow = 0.69; 
    fitrangehigh = 1.09;

    hResolution = hGammaCalibY88_quadcalib->ProjectionX(Form("det_%d_898keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibY88_quadcalib->GetXaxis();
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);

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
    
    centroid = fitFunc->GetParameter(1);
    centerr898 = fitFunc->GetParError(1);
 
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -0.89804;
    }
    centroid898quad.push_back(centroid);
    centroid898quader.push_back(centerr898);
  }

  //1836
  for(Int_t i = 0; i < hGammaCalibY88_quadcalib->GetNbinsY(); i++){
    Y88_1836quadcalib[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
  
    fitrangelow = 1.60; 
    fitrangehigh = 2.20;

    hResolution = hGammaCalibY88_quadcalib->ProjectionX(Form("detector_%d_1836keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibY88_quadcalib->GetXaxis();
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);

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
    
    centroid = fitFunc->GetParameter(1);
    centerr1836 = fitFunc->GetParError(2);

    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.8360;
    }
    centroid1836quad.push_back(centroid);
    centroid1836quader.push_back(centerr1836);
  }

  //PuBe 4.4 MeV fit  
  for(Int_t i = 0; i < hGammaCalibPuBe_quadcalib->GetNbinsY(); i++){
    PuBequadcalib[i]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
    
    fitrangelow = 3.60; 
    fitrangehigh = 4.10;
    fitrangelow2 = 4.20;
    fitrangehigh2 = 4.82;
    
    hResolution = hGammaCalibPuBe_quadcalib->ProjectionX(Form("det_%d_3940keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibPuBe_quadcalib->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    fitrangelowbin2 = EsumAxis->FindBin(fitrangelow2); 
    fitrangehighbin2 = EsumAxis->FindBin(fitrangehigh2);
    
    Int_t binmax = 0, binmax2 = 0;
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
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    //calculating compton edges
    Double_t comp3pt9 = comptonE(3.9);

    TF1 *linfit4MeV = new TF1("linfit4MeV",linearbkgnd,5.0,5.5,2);
    hResolution->Fit(linfit4MeV,"MQR");
    linfit4MeV->SetLineColor(kGreen);
    Double_t bkgndvalue = linfit4MeV->Eval(binmaxcenter2);

    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,comp3pt9,fitrangehigh2,6); //fitrangelow,fitrangehigh2
    fitFunc->SetParameter(0,maxbincontent);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.219512); 
    fitFunc->SetParameter(3,maxbincontent2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,0.151507);
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh2 + 0.2);
    hResolution->Draw();
    fitFunc->Draw("same");

    centroid1 = fitFunc->GetParameter(1); 
    centerr3900 = fitFunc->GetParError(1);
    centroid2 = fitFunc->GetParameter(4);
    centerr4400 = fitFunc->GetParError(4);

    //fit of 4.4 MeV peak
    TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,centroid2-0.10,centroid2+0.3,3);
    fitfunc4MeV->SetParameter(0,maxbincontent2-bkgndvalue);
    fitfunc4MeV->SetParameter(1,centroid2);
    fitfunc4MeV->SetParameter(2,sigma2);
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetLineColor(kBlack);
    fitfunc4MeV->Draw("same");
    Double_t cntrd44 = fitfunc4MeV->GetParameter(1);

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -3.900;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -4.400;
    }
    if(centerr3900 < 0){
      centerr3900 = fabs(centerr3900);
    }
    if(centerr4400 < 0){
      centerr4400 = fabs(centerr4400);
    }
    centroid3900quad.push_back(centroid1);
    centroid3900quader.push_back(centerr3900);
    centroid4400quad.push_back(centroid2);
    centroid4400quader.push_back(centerr4400);
    centroid4400afquadr.push_back(cntrd44);  //single fit
  }

  //**************Now that we have the centroids from the calibarted and uncalibrated files, we'll plot them on a TGraph to check the effectiveness of our calibration
  //**************Tgraph of centroids before calibartion, which is the linear calibartion
  for(Int_t i = 0; i < centroid511bfquad.size(); i++){
    if(i != 0){
      if(i != 77){
	if(i != 87){
	  quadcalib_before511->SetPoint(quadcalib_before511->GetN(), 1000*centroid511bfquad.at(i), i);
	  quadcalib_before1274->SetPoint(quadcalib_before1274->GetN(), 1000*centroid1274bfquad.at(i), i);
	  quadcalib_before898->SetPoint(quadcalib_before898->GetN(), 1000*centroid898bfquad.at(i), i);
	  quadcalib_before1836->SetPoint(quadcalib_before1836->GetN(), 1000*centroid1836bfquad.at(i), i);
	  quadcalib_before4400->SetPoint(quadcalib_before4400->GetN(), 1000*centroid4400bfquadr.at(i), i);
	}
      }
    }
  }
  quadcalib_before511->SetMarkerStyle(20);
  quadcalib_before1274->SetMarkerStyle(20);
  quadcalib_before898->SetMarkerStyle(20);
  quadcalib_before1836->SetMarkerStyle(20);
  quadcalib_before4400->SetMarkerStyle(20);

  //***************TGraph of centroids after calibration, that is the quadratic calibration
  for(Int_t i = 0; i < centroid511quad.size(); i++){
    if(i != 0){
      if(i != 77){
	if(i != 87){
	  quadcalib_after511->SetPoint(quadcalib_after511->GetN(), 1000*centroid511quad.at(i), i);
	  quadcalib_after1274->SetPoint(quadcalib_after1274->GetN(), 1000*centroid1274quad.at(i), i);
	  quadcalib_after898->SetPoint(quadcalib_after898->GetN(), 1000*centroid898quad.at(i), i);
	  quadcalib_after1836->SetPoint(quadcalib_after1836->GetN(), 1000*centroid1836quad.at(i), i);
	  quadcalib_after4400->SetPoint(quadcalib_after4400->GetN(), 1000*centroid4400afquadr.at(i), i);
	}
      }
    }
  }
  quadcalib_after511->SetMarkerStyle(20);
  quadcalib_after1274->SetMarkerStyle(20);
  quadcalib_after898->SetMarkerStyle(20);
  quadcalib_after1836->SetMarkerStyle(20);
  quadcalib_after4400->SetMarkerStyle(20);

  //Add TGraphs to TMultiGraph
  c100->cd();
  TMultiGraph  *mh  = new TMultiGraph();
  quadcalib_before511clone = (TGraph*)quadcalib_before511->Clone(); quadcalib_before511clone->SetMarkerColor(kRed);
  quadcalib_before1274clone = (TGraph*)quadcalib_before1274->Clone(); quadcalib_before1274clone->SetMarkerColor(kRed);
  quadcalib_before898clone = (TGraph*)quadcalib_before898->Clone(); quadcalib_before898clone->SetMarkerColor(kRed);
  quadcalib_before1836clone = (TGraph*)quadcalib_before1836->Clone(); quadcalib_before1836clone->SetMarkerColor(kRed);
  quadcalib_before4400clone = (TGraph*)quadcalib_before4400->Clone(); quadcalib_before4400clone->SetMarkerColor(kRed);

  mh->Add(quadcalib_before511clone);
  mh->Add(quadcalib_before1274clone);
  mh->Add(quadcalib_before898clone);
  mh->Add(quadcalib_before1836clone);
  mh->Add(quadcalib_before4400clone);

  mh->Add(quadcalib_after511);
  mh->Add(quadcalib_after1274);
  mh->Add(quadcalib_after898);
  mh->Add(quadcalib_after1836);
  mh->Add(quadcalib_after4400);

  mh->SetTitle("Linear (Red) and Quadratic (Black) Calibrations");
  mh->GetXaxis()->SetTitle("Centroids");
  mh->GetXaxis()->CenterTitle();
  mh->GetYaxis()->SetTitle("Detector Number");
  mh->GetYaxis()->CenterTitle();
  mh->GetXaxis()->SetLimits(200,5000); 
  mh->GetHistogram()->SetMinimum(0);
  mh->GetHistogram()->SetMaximum(165);
  mh->Draw("AP");









  fout->cd();

  hGammaCalib_Na22->Write("ESlow_ID_gammaNoPU_Na22");
  hGamma_Na22->Write("ISlow_ID_gamma_Na22");
  hGammaCalib_Y88->Write("ESlow_ID_gammaNoPU_Y88");
  hGamma_Y88->Write("ISlow_ID_gamma_Y88");
  hGammaCalib_PuBe->Write("ESlow_ID_gammaNoPU_PuBe");
  hGamma_PuBe->Write("ISlow_ID_gamma_PuBe");


  for(Int_t i = 0; i < Na22_511keVfits.size(); i++){
    Na22_511keVfits[i]->Write();
    Na22_511keV_channels[i]->Write();
    Na22_511quadcalib[i]->Write();
    Na22_1274keVfits[i]->Write();
    Na22_1274keV_channels[i]->Write();
    Na22_1274quadcalib[i]->Write();
  }
  
  for(Int_t i = 0; i <  Y88_898keVfits.size(); i++){
    Y88_898keVfits[i]->Write();
    Y88_898keV_channels[i]->Write();
    Y88_898quadcalib[i]->Write();
    Y88_1836keVfits[i]->Write();
    Y88_1836keV_channels[i]->Write();
    Y88_1836quadcalib[i]->Write();
  }
  
  for(Int_t i = 0; i < PuBe_fits.size(); i++){
    PuBe_fits[i]->Write();
    PuBe_channels[i]->Write();
    PuBequadcalib[i]->Write();
  }

  for(Int_t i = 0; i < centroid_511.size(); i++){
    //detectorcalibs[i].Write("detectorxx");
    //calibvector[i]->Write();
    //calibvectorclone[i]->Write();
    //calibcentroidv[i]->Write();
    //calibcentroidchannel[i]->Write();
    calibchannelhighE[i]->Write();
  }
 


  
  fout->Write();
}
