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

//inverse gaussian fit function where maxheight = par[0], centroid = par[1], sigma = par[2] 
/*Double_t inverseguass(TF1 *hwthreshfit, Double_t maxheight, Double_t centroid,Double_t sigma){
  return centroid + sigma*pow(((log(halfheight/maxheight))/(-0.5)),0.5);
  }*/

Double_t inverseguass(Double_t halfheight, Double_t maxheight, Double_t centroid,Double_t sigma){
  return centroid + sigma*pow(((log(halfheight/maxheight))/(-0.5)),0.5);
}

/*Double_t inverseguass(Double_t halfheight, Double_t maxheight, Double_t centroid,Double_t sigma){
  return centroid + sigma*pow(((log(halfheight/maxheight))/(-0.5)),0.5);
  }*/


//compton_edge
Double_t comptonE(Double_t E){  
  return (2 * E * E)/(2 * E + 0.511);
} 


//void diceboxinput(TH2D* &hGammaCalib,vector<Double_t> fitrangelow,vector<Double_t>fitrangehigh,Int_t source){
void diceboxinput(){

  gStyle->SetOptTitle(kFALSE);
  gStyle->SetPalette(kSolar);
  //gStyle->SetOptFit(1);
  gStyle->SetOptFit(11111);
  
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  TCanvas *c1a = new TCanvas();
  TCanvas *c2 = new TCanvas("hGammaCalib_Cd114");
  TCanvas *c3 = new TCanvas("hGammaCalib_PuBe");
  TCanvas *c4 = new TCanvas();
  TCanvas *c5 = new TCanvas();
  //TCanvas *c6 = new TCanvas("resolutions_at_def_energies","resolutions_at different_energies",200,10,700,500);
  //TCanvas *c6 = new TCanvas("resolutions_at_def_energies",);
  TCanvas *c7 = new TCanvas();
  TCanvas *c8 = new TCanvas();
  TCanvas *c10 = new TCanvas("detector_resolution");
  TCanvas *c11 = new TCanvas("detector_resolution_vs_energy");
  //auto c10 = new TCanvas("resolution");
  TCanvas *c12 = new TCanvas();
  TCanvas *c15 = new TCanvas();
  TCanvas *c20 = new TCanvas("detetctor_calibration");
  TCanvas *c21 = new TCanvas("detetctor_calibration2");

  TCanvas *c10000 = new TCanvas();
  
  TGraph *detectorresol_Na22_511keV = new TGraph();  detectorresol_Na22_511keV->SetTitle("Resolution at 511keV of Na22");
  TGraph *detectorresol_Na22_1274keV = new TGraph(); detectorresol_Na22_1274keV->SetTitle("Resolution at 1274keV of Na22");
  TGraph *detectorresol_Y88_898keV = new TGraph();   detectorresol_Y88_898keV->SetTitle("Resolution at 898keV of Y88");
  TGraph *detectorresol_Y88_1836keV = new TGraph();  detectorresol_Y88_1836keV->SetTitle("Resolution at 1836keV of Y88");
  TGraph *detectorresol_PuBe_3900keV = new TGraph();  detectorresol_PuBe_3900keV->SetTitle("Resolution at 3900keV of PuBe");
  TGraph *detectorresol_PuBe_4400keV = new TGraph();  detectorresol_PuBe_4400keV->SetTitle("Resolution at 4400keV of PuBe");
  TGraph *detector_resolution = new TGraph();  detector_resolution->SetTitle("Resolution vs Energy");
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
  TGraph *TotalCalibrationclone = new TGraph();

  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold = 0.0, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Int_t firstdetector,lastdetector;
  Double_t centroid,centroid1,centroid2,sigma,sigma1,sigma2,FWHM,FWHM1,FWHM2,resolution,resolution39,resolution44,maxheight,halfheight,halfhcenter; 
  vector<Double_t> resolutions_Na22_511keV,resolutions_Na22_1274keV,resolutions_Y88_898keV,resolutions_Y88_1836keV,resolutions_PuBe_3900keV,resolutions_PuBe_4400keV;
  TH1D *hResolution;
  vector<TCanvas*> detthresholdfits,Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits, Y88_1836keVfits, PuBe_fits,calibvector;
  //vector<TGraph*> detcalibrations;
  vector<Double_t> LitEnergies = {511.0,1274.537,898.04,1836.10,3900,4400};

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
    
    /*TF1 *quadfit = new TF1("quadfit",quadraticbkgnd,0.08,0.4,3);
    quadfit->SetParameters(-8329.75,116031,-183989);
    hdetthreshold2_Na22->Fit(quadfit,"MRQ");*/

    //TF1 *hwthreshfit = new TF1("hwthreshfit","gaus",0.02,binmaxcenter);
    TF1 *hwthreshfit = new TF1("hwthreshfit","gaus",0.08,0.20); // from 0.02 to 0.32, 0.40
    hwthreshfit->SetParameters(maxbincontent-bkgdcal,binmaxcenter,0.124326); //amp 9060, mean  0.2999 or 0.17, sigma 0.124326
    hdetthreshold2_Na22->Fit(hwthreshfit,"MRQ");
    
    hdetthreshold2_Na22->GetXaxis()->SetRangeUser(0,0.90);
    hdetthreshold2_Na22->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");
    //quadfit->SetLineColor(kGreen);
    //quadfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");
    
    maxheight = hwthreshfit->GetParameter(0);
    centroid = hwthreshfit->GetParameter(1);
    sigma = hwthreshfit->GetParameter(2); 
    halfheight = maxheight/2;
   
    hardware_threshold = inverseguass(halfheight,maxheight,centroid,sigma);
    cout << "For detector " << i << ", maxheight = " << maxheight << ", halfheight = " << halfheight << ", Hardware Threshold = " << hardware_threshold  << endl;
    
    TLine *lyn2 = new TLine(hardware_threshold,0.0,hardware_threshold,11000);
    lyn2->SetLineColor(kGreen);
    lyn2->SetLineWidth(2);
    lyn2->Draw("same");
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



  //*******************resolution  and calibration **********************************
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
    //lyn1->SetLineColor(kBlack);
    //lyn1->SetLineWidth(2);
    //lyn1->Draw("same");

    //calculating resolution
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 511keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){
      centroid = -0.511; //just to avoid a blow up at 0, 77 and 87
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
    /*linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");*/
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 1274keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.27454;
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
    /*linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");*/
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 898keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -0.89804;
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
    /*linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    lyn1->SetLineColor(kBlack);
    lyn1->SetLineWidth(2);
    lyn1->Draw("same");*/
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    FWHM = sigma * 2.35;
    //cout << "At 1836keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.8360;
    }
    resolution = FWHM/centroid;
    resolutions_Y88_1836keV.push_back(resolution);
    centerr1836 = fitFunc->GetParError(1);
    //centroid_1836.push_back(centroid);
    //centerr_1836.push_back(centerr1836 = fitFunc->GetParError(1));
    centroid_1836.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1836.push_back(centroiderrbin = EsumAxis->FindBin(centerr1836));
  }

  //PuBe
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
    sigma1 = fitFunc->GetParameter(2);
    sigma2 = fitFunc->GetParameter(5);
    centerr3900 = fitFunc->GetParError(1);
    centerr4400 = fitFunc->GetParError(4);
    //cout << "detector num " << i << ", c1 = " << centroid1 << ", c2 = " << centroid2 << endl;
    //centroid_3900.push_back(centroid = fitFunc->GetParameter(1));
    //centroid_4400.push_back(centroid = fitFunc->GetParameter(4));
    //centerr_3900.push_back(centerr3900 = fitFunc->GetParError(1));
    //centerr_4400.push_back(centerr4400 = fitFunc->GetParError(4));
    FWHM1 = sigma1 * 2.35;
    FWHM2 = sigma2 * 2.35;

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -3.900;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -4.400;
    }
    resolution39 = FWHM1/centroid1;
    resolution44 = FWHM2/centroid2;
    resolutions_PuBe_3900keV.push_back(resolution39);
    resolutions_PuBe_4400keV.push_back(resolution44);

    //cout << "detector num " << i << ", c1 = " << centroid1 << ", c2 = " << centroid2 << endl;
    centroid_3900.push_back(centroidbin = EsumAxis->FindBin(centroid1));
    centroid_4400.push_back(centroidbin2 = EsumAxis->FindBin(centroid2));
    centerr_3900.push_back(centroiderrbin = EsumAxis->FindBin(centerr3900));
    centerr_4400.push_back(centroiderrbin2 = EsumAxis->FindBin(centerr4400));
  }
  
  //*****************************filling resolution TGraphs
  for(Int_t i = 0; i < resolutions_Na22_511keV.size(); i++){  
    detectorresol_Na22_511keV->SetPoint(detectorresol_Na22_511keV->GetN(),i,resolutions_Na22_511keV.at(i));
    detectorresol_Na22_1274keV->SetPoint(detectorresol_Na22_1274keV->GetN(),i,resolutions_Na22_1274keV.at(i));
    detectorresol_Y88_898keV->SetPoint(detectorresol_Y88_898keV->GetN(),i,resolutions_Y88_898keV.at(i));
    detectorresol_Y88_1836keV->SetPoint(detectorresol_Y88_1836keV->GetN(),i,resolutions_Y88_1836keV.at(i));
    detectorresol_PuBe_3900keV->SetPoint(detectorresol_PuBe_3900keV->GetN(),i,resolutions_PuBe_3900keV.at(i));
    detectorresol_PuBe_4400keV->SetPoint(detectorresol_PuBe_4400keV->GetN(),i,resolutions_PuBe_4400keV.at(i));
    
    if(i == 0 || i == 77 || i == 87){
      detectorresol_Na22_511keV->RemovePoint(i);
      detectorresol_Na22_1274keV->RemovePoint(i);
      detectorresol_Y88_898keV->RemovePoint(i);
      detectorresol_Y88_1836keV->RemovePoint(i);
      detectorresol_PuBe_3900keV->RemovePoint(i);
      detectorresol_PuBe_4400keV->RemovePoint(i);
    }
  }
  c10->cd();
  detectorresol_Na22_511keV->SetMarkerStyle(21);
  detectorresol_Na22_511keV->SetMarkerColor(2);
  detectorresol_Na22_511keV->Draw("AP");
  detectorresol_Na22_1274keV->SetMarkerStyle(47);
  detectorresol_Na22_1274keV->SetMarkerColor(44);
  detectorresol_Na22_1274keV->Draw("P");
  detectorresol_Y88_898keV->SetMarkerStyle(22);
  detectorresol_Y88_898keV->SetMarkerColor(12);
  detectorresol_Y88_898keV->SetMarkerStyle(29);
  detectorresol_Y88_898keV->SetMarkerColor(5);
  detectorresol_Y88_898keV->Draw("P");
  detectorresol_Y88_1836keV->SetMarkerStyle(8);
  detectorresol_Y88_1836keV->SetMarkerColor(6);
  detectorresol_Y88_1836keV->Draw("P");
  detectorresol_PuBe_3900keV->SetMarkerStyle(34);
  detectorresol_PuBe_3900keV->SetMarkerColor(8);
  detectorresol_PuBe_3900keV->Draw("P");
  detectorresol_PuBe_4400keV->SetMarkerStyle(33);
  detectorresol_PuBe_4400keV->SetMarkerColor(4);
  detectorresol_PuBe_4400keV->Draw("P");
  detectorresol_Na22_511keV->GetXaxis()->SetTitle("detector number");
  detectorresol_Na22_511keV->GetXaxis()->CenterTitle();
  detectorresol_Na22_511keV->GetYaxis()->SetTitle("resolution");
  detectorresol_Na22_511keV->GetYaxis()->CenterTitle();
  gPad->Update();
  gPad->Modified();
  detectorresol_Na22_511keV->GetXaxis()->SetLimits(0.0,165.0);
  detectorresol_Na22_511keV->SetMinimum(0.03);
  detectorresol_Na22_511keV->SetMaximum(0.32);
  gPad->BuildLegend();
  
  Int_t a = 0,h = 0, k = 0, l = 0;
  c11->cd();
  for(int i = 0; i < centroid_511.size(); i++){ 
    if(i != 0 || i != 77 || i != 87){
      for(int j = 0; j < LitEnergies.size(); j++){
	if(j == 0){
	  detector_resolution->SetPoint(a, LitEnergies.at(j),resolutions_Na22_511keV.at(i));
	}
	else if(j == 1){
	  detector_resolution->SetPoint(a, LitEnergies.at(j),resolutions_Na22_1274keV.at(i));
	}
	else if(j == 2){
	  detector_resolution->SetPoint(a, LitEnergies.at(j),resolutions_Y88_898keV.at(i));
	}
	else if(j == 3){
	  detector_resolution->SetPoint(a, LitEnergies.at(j), resolutions_Y88_1836keV.at(i));
	}
	else if(j == 4){
	  detector_resolution->SetPoint(a, LitEnergies.at(j), resolutions_PuBe_3900keV.at(i));
	}
	else if(j == 5){
	  detector_resolution->SetPoint(a, LitEnergies.at(j), resolutions_PuBe_4400keV.at(i));
	}
	a = a + 1;
      }
    }
    /*if(i == 0 || i == 77 || i == 87){
      detector_resolution->RemovePoint(i);
      }*/
  }
  detector_resolution->Draw("AP*");
  detector_resolution->GetXaxis()->SetTitle("Literature Energy values (keV)");
  detector_resolution->GetXaxis()->CenterTitle();
  detector_resolution->GetYaxis()->SetTitle("Resolution");
  detector_resolution->GetYaxis()->CenterTitle();
  //vector of literature energies
  //vector<Double_t> LitEnergies = {511.0,1274.537,898.04,1836.10,3900,4400};
  //vector<vector<Int_t>> channels{centroid_511,centroid_1274,centroid_898,centroid_1836,centroid_3900,centroid_4400};
 
  /*for(int i = 0; i < centroid_511.size(); i++){
    cout << "For detector " << i << ", c511 = " << centroid_511[i] << ", c1274 = " << centroid_1274[i]  << ", c898 = " << centroid_898[i] << ", c1836 = " << centroid_1836[i] << ", c3900 = " << centroid_3900[i] << ", c4400 = " << centroid_4400[i] << endl;
    }*/
 
  //calibration
  TF1 *tgraphblinfit = new TF1("tgraphblinfit",linearbkgnd, 40,450,2); //linear fit
  TF1 * tgraphbqfit = new TF1("tgraphbqfit", quadraticbkgnd, 40,450,3); //quad fit
  for(int i = 0; i < centroid_511.size(); i++){ 
    calibvector[i]->cd();
    for(int j = 0; j < LitEnergies.size(); j++){
      if(j == 0){
	detectorcalibs[i].SetPoint(h, centroid_511.at(i), LitEnergies.at(j));
      }
      if(j == 1){
	detectorcalibs[i].SetPoint(h, centroid_1274.at(i), LitEnergies.at(j));
      }
      if(j == 2){
	detectorcalibs[i].SetPoint(h, centroid_898.at(i), LitEnergies.at(j));
      }
      if(j == 3){
	detectorcalibs[i].SetPoint(h, centroid_1836.at(i), LitEnergies.at(j));
      }
      if(j == 4){
	detectorcalibs[i].SetPoint(h, centroid_3900.at(i), LitEnergies.at(j));
      }
      if(j == 5){
	detectorcalibs[i].SetPoint(h, centroid_4400.at(i), LitEnergies.at(j));
      }
      h = h + 1;
    }
    detectorcalibs[i].SetMarkerStyle(20);
    detectorcalibs[i].Draw("AP");
    //detectorcalibs[i].GetYaxis()->SetLimits(400.0,5000.0);
    detectorcalibs[i].GetXaxis()->SetTitle("Channel Number");
    detectorcalibs[i].GetXaxis()->CenterTitle();
    detectorcalibs[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    detectorcalibs[i].GetYaxis()->CenterTitle();

    detectorcalibs[i].Fit(tgraphblinfit,"MRQ");
    detectorcalibs[i].Fit(tgraphbqfit,"MRQ");
    //tgraphbqfit->SetLineColor(kBlue);
    //tgraphbqfit->Draw("same");
    gPad->Update();
  }

  c20->cd();
  for(int i = 0; i < centroid_511.size(); i++){ 
    for(int j = 0; j < LitEnergies.size(); j++){
      if(j == 0){
	TotalCalibration->SetPoint(k, centroid_511.at(i), LitEnergies.at(j));
	//cout << " number of loops " << k << ", centroid = " << centroid_511[i] << endl;
      }
      else if(j == 1){
	TotalCalibration->SetPoint(k, centroid_1274.at(i), LitEnergies.at(j));
      }
      else if(j == 2){
	TotalCalibration->SetPoint(k, centroid_898.at(i), LitEnergies.at(j));
      }
      else if(j == 3){
	TotalCalibration->SetPoint(k, centroid_1836.at(i), LitEnergies.at(j));
      }
      else if(j == 4){
	TotalCalibration->SetPoint(k, centroid_3900.at(i), LitEnergies.at(j));
      }
      else if(j == 5){
	TotalCalibration->SetPoint(k, centroid_4400.at(i), LitEnergies.at(j));
      }
      k = k + 1;
    }
  }
  gPad->Modified();
  //TotalCalibration->GetXaxis()->SetLimits(400.0,5000.0);
  TotalCalibration->Draw("AP*");
  TotalCalibration->GetXaxis()->SetTitle("Channel Number");
  TotalCalibration->GetXaxis()->CenterTitle();
  TotalCalibration->GetYaxis()->SetTitle("Literature Energy values (keV)");
  TotalCalibration->GetYaxis()->CenterTitle();
  //fit TGraph linear
  TF1 *tgraphlinfit = new TF1("tgraphlinfit",linearbkgnd, 40,450,2); //linear fit
  TotalCalibration->Fit(tgraphlinfit,"MRQ");
  gPad->Update();

  c21->cd();
  for(int i = 0; i < centroid_511.size(); i++){ 
    for(int j = 0; j < LitEnergies.size(); j++){
      if(j == 0){
	TotalCalibrationclone->SetPoint(l, centroid_511.at(i), LitEnergies.at(j));
      }
      else if(j == 1){
	TotalCalibrationclone->SetPoint(l, centroid_1274.at(i), LitEnergies.at(j));
      }
      else if(j == 2){
	TotalCalibrationclone->SetPoint(l, centroid_898.at(i), LitEnergies.at(j));
      }
      else if(j == 3){
	TotalCalibrationclone->SetPoint(l, centroid_1836.at(i), LitEnergies.at(j));
      }
      else if(j == 4){
	TotalCalibrationclone->SetPoint(l, centroid_3900.at(i), LitEnergies.at(j));
      }
      else if(j == 5){
	TotalCalibrationclone->SetPoint(l, centroid_4400.at(i), LitEnergies.at(j));
      }
      l = l + 1;
    }
  }
  gPad->Modified();
  //TotalCalibrationclone->GetXaxis()->SetLimits(400.0,5000.0);
  TotalCalibrationclone->Draw("AP*");
  TotalCalibrationclone->GetXaxis()->SetTitle("Channel Number");
  TotalCalibrationclone->GetXaxis()->CenterTitle();
  TotalCalibrationclone->GetYaxis()->SetTitle("Literature Energy values (keV)");
  TotalCalibrationclone->GetYaxis()->CenterTitle();
  //fit TGraph quadratic
  TF1 * tgraphqfit = new TF1("tgraphqfit", quadraticbkgnd, 40,450,3); //quad fit
  TotalCalibrationclone->Fit(tgraphqfit,"MRQ");
  gPad->Update();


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
  
  for(Int_t i = 0; i < PuBe_fits.size(); i++){
    PuBe_fits[i]->Write();
  }

  //c6->Write();
  c10->Write();
  c11->Write();

  for(Int_t i = 0; i < centroid_511.size(); i++){
    //detectorcalibs[i].Write("detectorxx");
    calibvector[i]->Write();
  }
  TotalCalibration->Write("TotalCalibration");
  c20->Write();
  TotalCalibrationclone->Write("TotalCalibrationclone");
  c21->Write();

  /*for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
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
  }*/







  
  fout->Write();
}
