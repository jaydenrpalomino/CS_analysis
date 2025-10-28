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
#include "TFile.h"
#include "TH2.h"
#include "TF2.h"
#include "TROOT.h"
#include "TGraph.h"


using namespace std;


void scalerhist() {

  //output file path
  TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/checks.root","RECREATE");
  
  string pathtofile = "/data/lansce/7862-A/analysis/stage1_root/";
  std:: string infile;

  Double_t proton_scaler_count;
  int count_threshold = 40000000;
  vector<int> goodruns;

  Int_t startrun = 107964;
  //Int_t startrun = 107923;
  Int_t stoprun = 108922;   
  Int_t n = stoprun - startrun;      

  Double_t count[n];
  Double_t run_number[n];
  Double_t Integral_ADC_raw[n];
  Double_t Count_Li6[n];
  Double_t Count_U235[n];
  
  

  TCanvas *c1 = new TCanvas();
  TCanvas *c2 = new TCanvas();
  TCanvas *c3 = new TCanvas();
  TCanvas *c4 = new TCanvas();

  //**********************for TGraph for proton_scalers
  for(Int_t i = startrun; i < stoprun; i++){
    infile=pathtofile+"Stage1_Histograms_Run_"+i+"_10ns_CW_0ns_CBT_0ns_DEBT.root";
    TFile* rootfiles = TFile::Open(infile.c_str());
    TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
    proton_scaler_count = hScaler->GetBinContent(6);
    count[i-startrun] = proton_scaler_count;
    run_number[i-startrun] = i;

    if(proton_scaler_count < count_threshold && i >= 108637){
      goodruns.push_back(i);
    }
    std::ofstream output_file("/data/lansce/7862-A/analysis/yields/notgoodruns.txt");
    std::ostream_iterator<int> output_iterator(output_file, "\n");
    std::copy(goodruns.begin(), goodruns.end(), output_iterator);

    rootfiles->Close();
  } 
  TGraph *gscalers = new TGraph(n,run_number,count);
  c1->cd();
  gscalers->Draw("AC*");
  gscalers->GetXaxis()->CenterTitle();
  gscalers->GetYaxis()->CenterTitle();
  gscalers->SetTitle("proton scaler count vs runnum; runnm; proton scaler count");

  
  //*****************for TGraph for integral of ADC_raw 
  for(Int_t i = startrun; i < stoprun; i++){
    infile=pathtofile+"Stage1_Histograms_Run_"+i+"_10ns_CW_0ns_CBT_0ns_DEBT.root";
    TFile* rootfiles2 = TFile::Open(infile.c_str());
    TH2D* hADC_raw = (TH2D*)rootfiles2->Get("ADC_raw");
    
    TAxis *xaxis = hADC_raw->GetXaxis();
    Int_t binx1 = xaxis->FindBin(0.0);
    Int_t binx2 = xaxis->FindBin(70000);
    TAxis *yaxis = hADC_raw->GetYaxis();
    Int_t biny1 = yaxis->FindBin(0.0);
    Int_t biny2 = yaxis->FindBin(6000);

    Double_t ADC_raw_count =hADC_raw->Integral(binx1,binx2,biny1,biny2);
    Integral_ADC_raw[i-startrun] = ADC_raw_count;
    run_number[i-startrun] = i;
    
    rootfiles2->Close();
  } 
  TGraph *gADC = new TGraph(n,run_number,Integral_ADC_raw);
  c2->cd();
  gADC->Draw("AC*");
  gADC->GetXaxis()->CenterTitle();
  gADC->GetYaxis()->CenterTitle();
  gADC->SetTitle("ADC_raw count vs runnum; runnm; ADC_raw count");
  
   
//*****************for TGraph for beam monitors (6Li) count 
  for(Int_t i = startrun; i < stoprun; i++){
    infile=pathtofile+"Stage1_Histograms_Run_"+i+"_10ns_CW_0ns_CBT_0ns_DEBT.root";
    TFile* rootfiles3 = TFile::Open(infile.c_str());
    TH1D* hLi6_En_Corrected = (TH1D*)rootfiles3->Get("Li6_En_Corrected");
    
    TAxis *xaxis = hLi6_En_Corrected->GetXaxis();
    Int_t binx3 = xaxis->FindBin(0.01);
    Int_t binx4 = xaxis->FindBin(10000000);

    Double_t Li6_count =hLi6_En_Corrected->Integral(binx3,binx4);
    Count_Li6[i-startrun] = Li6_count;
    run_number[i-startrun] = i;
    
    rootfiles3->Close();
  } 
  TGraph *gLi6 = new TGraph(n,run_number,Count_Li6);
  c3->cd();
  gLi6->Draw("AC*");
  gLi6->GetXaxis()->CenterTitle();
  gLi6->GetYaxis()->CenterTitle();
  gLi6->SetTitle("Li6_En_corrected count vs runnum; runnm; Li6_En_Corrected count");

  
  //*****************for TGraph for beam monitors (235U) count 
  for(Int_t i = startrun; i < stoprun; i++){
    infile=pathtofile+"Stage1_Histograms_Run_"+i+"_10ns_CW_0ns_CBT_0ns_DEBT.root";
    TFile* rootfiles4 = TFile::Open(infile.c_str());
    TH1D* hU235_En_Corrected = (TH1D*)rootfiles4->Get("U235_En_Corrected");
    
    TAxis *xaxis = hU235_En_Corrected->GetXaxis();
    Int_t binx5 = xaxis->FindBin(0.01);
    Int_t binx6 = xaxis->FindBin(10000000);

    Double_t U235_count =hU235_En_Corrected->Integral(binx5,binx6);
    Count_U235[i-startrun] = U235_count;
    run_number[i-startrun] = i;
    
    rootfiles4->Close();
  } 
  TGraph *gU235 = new TGraph(n,run_number,Count_U235);
  c4->cd();
  gU235->Draw("AC*");
  gU235->GetXaxis()->CenterTitle();
  gU235->GetYaxis()->CenterTitle();
  gU235->SetTitle("U235_En_corrected count vs runnum; runnm; U235_En_Corrected count");


  fout->cd();

  

  gscalers->Write();
  gADC->Write();
  gLi6->Write();
  gU235->Write();

  


  fout->Write();
}
