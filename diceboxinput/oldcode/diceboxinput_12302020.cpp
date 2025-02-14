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
  
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  TCanvas *c1a = new TCanvas();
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

  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Int_t firstdetector,lastdetector;
  Double_t centroid,sigma,FWHM,resolution,maxheight,halfheight,halfhcenter; 
  vector<Double_t> resolutions_Na22_511keV,resolutions_Na22_1274keV;
  TH1D *hResolution;
  vector<TCanvas*> detthresholdfits,Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits,Y88_1836keVfits;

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
    detthresholdfits.push_back(c1a);
    Na22_511keVfits.push_back(c4);
    Na22_1274keVfits.push_back(c5);
    Y88_898keVfits.push_back(c7);
    Y88_1836keVfits.push_back(c8);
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
    Int_t fitrangelowbin,fitrangehighbin;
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
      centroid = 0.495542; //just to avoid a blow up at 0, 77 and 87
    }
    resolution = FWHM/centroid;
    resolutions_Na22_511keV.push_back(resolution);
  }

  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    Na22_1274keVfits[i]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin;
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
      centroid = 1.26307;
    }
    resolution = FWHM/centroid;
    resolutions_Na22_1274keV.push_back(resolution);
  }
  
  c10000->cd();
 
  for(Int_t i = 0; i < resolutions_Na22_511keV.size(); i++){  //0 or 1??
    detectorresol_Na22_511keV->SetPoint(detectorresol_Na22_511keV->GetN(),i,resolutions_Na22_511keV.at(i));
    detectorresol_Na22_1274keV->SetPoint(detectorresol_Na22_1274keV->GetN(),i,resolutions_Na22_1274keV.at(i));
    //detectorresol_Y88_898keV->SetPoint(detectorresol_Y88_898keV->GetN(),i,resolutions_Y88_898keV.at(i));
    //detectorresol_Y88_1836keV->SetPoint(detectorresol_Y88_1836keV->GetN(),i,resolutions_Y88_1836keV.at(i));
  }
  
  detectorresol_Na22_511keV->SetLineColor(kRed);
  detectorresol_Na22_511keV->GetXaxis()->SetTitle("detector number");
  detectorresol_Na22_511keV->GetXaxis()->CenterTitle();
  detectorresol_Na22_511keV->GetYaxis()->SetTitle("resolution");
  detectorresol_Na22_511keV->GetYaxis()->CenterTitle();
  detectorresol_Na22_1274keV->SetLineColor(kBlue);
  //detectorresol_Y88_898keV->SetLineColor(kBlack);
  //detectorresol_Y88_898keV->SetLineColor(kGreen);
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
  c6->cd();

  //detectorresol_Na22_511keV->Draw("AC*");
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

  for(Int_t i = 0; i < detthresholdfits.size(); i++){
    detthresholdfits[i]->Write();
  }

  for(Int_t i = 0; i < Na22_511keVfits.size(); i++){
    Na22_511keVfits[i]->Write();
    Na22_1274keVfits[i]->Write();
  }
  c6->Write();
  detectorresol_Na22_511keV->Write();
  detectorresol_Na22_1274keV->Write();
  
  /*for(Int_t i =0; i < Y88_898keVfits.size(); i++){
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
