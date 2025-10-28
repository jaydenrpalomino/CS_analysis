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



void checkthreshold(){
  //output
  TFile *fout = new TFile("/data/lansce/analysis/yields/thresholdcheck.root","RECREATE");

  //canvas
  vector<TCanvas*> vna22_1M_postSmear;
  //vcna22_1M_postSmear_0pt10,vcna22_1M_postSmear_0pt15,vcna22_1M_postSmear_0pt18,vcna22_1M_postSmear_0pt20;
  //TCanvas *c100 = new TCanvas();
  TCanvas *cna22_1M_postSmear = new TCanvas();
  TCanvas *cna22_1M_postSmear_0pt10 = new TCanvas();
  TCanvas *cna22_1M_postSmear_0pt15 = new TCanvas();
  TCanvas *cna22_1M_postSmear_0pt18 = new TCanvas();
  TCanvas *cna22_1M_postSmear_0pt20 = new TCanvas();

  for(Int_t i = 0; i < 162; i++){
    cna22_1M_postSmear = new TCanvas(Form("cna22_1M_postSmear_comparison_%d",i));
    /*cna22_1M_postSmear_0pt10 = new TCanvas(Form("cna22_1M_postSmear_0pt10_%d",i));
    cna22_1M_postSmear_0pt15 = new TCanvas(Form("cna22_1M_postSmear_0pt15_%d",i));
    cna22_1M_postSmear_0pt18 = new TCanvas(Form("cna22_1M_postSmear_0pt18_%d",i));
    cna22_1M_postSmear_0pt20 = new TCanvas(Form("cna22_1M_postSmear_0pt20_%d",i));*/

    vna22_1M_postSmear.push_back(cna22_1M_postSmear);
    /*vcna22_1M_postSmear_0pt10.push_back(cna22_1M_postSmear_0pt10);
    vcna22_1M_postSmear_0pt15.push_back(cna22_1M_postSmear_0pt15);
    vcna22_1M_postSmear_0pt18.push_back(cna22_1M_postSmear_0pt18);
    vcna22_1M_postSmear_0pt20.push_back(cna22_1M_postSmear_0pt20);*/
  }

  //input files
  //TFile *na22_1M_postSmear_0pt10 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt10.root");
  TFile *na22_1M_postSmear_0pt10 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt10_new.root");
  //TFile *na22_1M_postSmear_0pt15 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt15.root");
  TFile *na22_1M_postSmear_0pt15 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt15_new.root");
  //TFile *na22_1M_postSmear_0pt18 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt18.root");
  TFile *na22_1M_postSmear_0pt18 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt18_new.root");
  //TFile *na22_1M_postSmear_0pt20 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt20.root");
  TFile *na22_1M_postSmear_0pt20 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt20.root");

  //read txt file
  string line,line2;
  vector<Double_t> vdetnum_na22_1M_postSmear_0pt10,vthresh_na22_1M_postSmear_0pt10,vdetnum_na22_1M_postSmear_0pt15,vthresh_na22_1M_postSmear_0pt15,vdetnum_na22_1M_postSmear_0pt18,vthresh_na22_1M_postSmear_0pt18,vdetnum_na22_1M_postSmear_0pt20,vthresh_na22_1M_postSmear_0pt20,;
  ifstream postSmear_0pt10txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt10_new.txt");
  if(postSmear_0pt10txt.is_open()){
    int linecount = 0;
    while(getline(postSmear_0pt10txt,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount >= 0){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string detnumb;
	  string thresh;
	  iss >> detnumb;
	  iss >> thresh;
	  vdetnum_na22_1M_postSmear_0pt10.push_back(atof(detnumb.c_str()));
	  vthresh_na22_1M_postSmear_0pt10.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  ifstream postSmear_0pt15txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt15_new.txt");
  if(postSmear_0pt15txt.is_open()){
    int linecount = 0;
    while(getline(postSmear_0pt15txt,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount >= 0){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string detnumb;
	  string thresh;
	  iss >> detnumb;
	  iss >> thresh;
	  vdetnum_na22_1M_postSmear_0pt15.push_back(atof(detnumb.c_str()));
	  vthresh_na22_1M_postSmear_0pt15.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  
  ifstream postSmear_0pt18txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt18_new.txt");
  if(postSmear_0pt18txt.is_open()){
    int linecount = 0;
    while(getline(postSmear_0pt18txt,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount >= 0){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string detnumb;
	  string thresh;
	  iss >> detnumb;
	  iss >> thresh;
	  vdetnum_na22_1M_postSmear_0pt18.push_back(atof(detnumb.c_str()));
	  vthresh_na22_1M_postSmear_0pt18.push_back(atof(thresh.c_str()));
	}
      }
    }
  }
  //compare postsmears
  /*for(Int_t i = 0; i < 162; i++){
    vna22_1M_postSmear[i]->cd();
    cna22_1M_postSmear_0pt10 = (TCanvas*)na22_1M_postSmear_0pt10->Get(Form("HW_Thresholdfits_%d",i));
    cna22_1M_postSmear_0pt10->SetName(Form("cna22_1M_postSmear_0pt10_%d",i));
    cna22_1M_postSmear_0pt10->SetLineColor(kBlue);
    vcna22_1M_postSmear_0pt10[i] = (TCanvas*)na22_1M_postSmear_0pt10->Get(Form("HW_Thresholdfits_%d",i));
    vcna22_1M_postSmear_0pt10[i]->SetName(Form("cna22_1M_postSmear_0pt10_%d",i));
    vcna22_1M_postSmear_0pt10[i]->SetLineColor(kBlue);

    vcna22_1M_postSmear_0pt10[i]->Draw();
  }*/

  
  for(Int_t i = 0; i < 162; i++){
    vna22_1M_postSmear[i]->cd();
    TH1D *cna22_1M_postSmear_0pt10 = (TH1D*)na22_1M_postSmear_0pt10->Get(Form("threshold_%d",i));
    cna22_1M_postSmear_0pt10->SetName(Form("cna22_1M_postSmear_0pt10_%d",i));
    TF1 *checks = (TF1*)na22_1M_postSmear_0pt10->Get(Form("checksfit_%d",i));
    checks->SetName(Form("checksfit_cna22_1M_postSmear_0pt10_%d",i));
    checks->SetLineColor(kBlack);
    TLine *threshline = new TLine(vthresh_na22_1M_postSmear_0pt10[i],0.0,vthresh_na22_1M_postSmear_0pt10[i],480);
    threshline->SetLineColor(kGreen);
    threshline->SetLineWidth(2);

    TH1D *cna22_1M_postSmear_0pt15 = (TH1D*)na22_1M_postSmear_0pt10->Get(Form("threshold_%d",i));
    cna22_1M_postSmear_0pt15->SetName(Form("cna22_1M_postSmear_0pt15_%d",i));
    TF1 *checks2 = (TF1*)na22_1M_postSmear_0pt15->Get(Form("checksfit_%d",i));
    checks2->SetName(Form("checksfit_cna22_1M_postSmear_0pt15_%d",i));
    checks2->SetLineColor(kBlack);
    TLine *threshline2 = new TLine(vthresh_na22_1M_postSmear_0pt15[i],0.0,vthresh_na22_1M_postSmear_0pt15[i],480);
    threshline2->SetLineColor(kGreen);
    threshline2->SetLineWidth(2);

    TH1D *cna22_1M_postSmear_0pt18 = (TH1D*)na22_1M_postSmear_0pt10->Get(Form("threshold_%d",i));
    cna22_1M_postSmear_0pt18->SetName(Form("cna22_1M_postSmear_0pt18_%d",i));
    TF1 *checks3 = (TF1*)na22_1M_postSmear_0pt15->Get(Form("checksfit_%d",i));
    checks3->SetName(Form("checksfit_cna22_1M_postSmear_0pt18_%d",i));
    checks3->SetLineColor(kBlack);
    TLine *threshline3 = new TLine(vthresh_na22_1M_postSmear_0pt18[i],0.0,vthresh_na22_1M_postSmear_0pt18[i],480);
    threshline2->SetLineColor(kGreen);
    threshline2->SetLineWidth(2);
    

    cna22_1M_postSmear_0pt10->Draw();
    checks->Draw("same");
    threshline->Draw("same");

    cna22_1M_postSmear_0pt15->Draw("same");
    checks2->Draw("same");
    threshline2->Draw("same");
    
    cna22_1M_postSmear_0pt18->Draw("same");
    checks3->Draw("same");
    threshline3->Draw("same");
  }











  fout->cd();

  for(Int_t i = 0; i < vna22_1M_postSmear.size(); i++){
    vna22_1M_postSmear[i]->Write();
  }

  fout->Write();
}
