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
  vector<TCanvas*> vna22_1M_postSmear,vcna22_1M_tt,vna22_1M_t_gauss;  
  TCanvas *cna22_1M_postSmear = new TCanvas();
  TCanvas *cna22_1M_t = new TCanvas();
  TCanvas *cna22_1M_t_gauss = new TCanvas();

  TCanvas *c10000 = new TCanvas();

  for(Int_t i = 0; i < 162; i++){
    cna22_1M_postSmear = new TCanvas(Form("cna22_1M_postSmear_comparison_%d",i));
    cna22_1M_t = new TCanvas(Form("cna22_1M_t_comparison_%d",i));
    cna22_1M_t_gauss = new TCanvas(Form("cna22_1M_t_gauss_comparison_%d",i));

    vna22_1M_postSmear.push_back(cna22_1M_postSmear);
    vcna22_1M_tt.push_back(cna22_1M_t);
    vna22_1M_t_gauss.push_back(cna22_1M_t_gauss);
  }

  //input files
  //experiment
  //TFile *na22_experiment = new TFile("/data/lansce/analysis/yields/dicebox_neww2.root");
  TFile *na22_experiment = new TFile("/data/lansce/analysis/yields/expt_threshold_data.root");
  
  //simulated
  //TFile *na22_1M_postSmear_0pt10 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt10.root");
  TFile *na22_1M_postSmear_0pt10 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt10_new.root");
  //TFile *na22_1M_postSmear_0pt15 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt15.root");
  TFile *na22_1M_postSmear_0pt15 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt15_new.root");
  //TFile *na22_1M_postSmear_0pt18 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt18.root");
  TFile *na22_1M_postSmear_0pt18 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt18_new.root");
  //TFile *na22_1M_postSmear_0pt20 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt20.root");
  TFile *na22_1M_postSmear_0pt20 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt20_new.root");
  
  TFile *na22_1M_t_100 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_100_new.root");
  TFile *na22_1M_t_150 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_150_new.root");
  TFile *na22_1M_t_180 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_180_new.root");
  TFile *na22_1M_t_200 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_200_new.root");

  TFile *na22_1M_t_gauss_0pt10_0pt08 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt10_0pt08_new.root");
  TFile *na22_1M_t_gauss_0pt15_0pt08 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt15_0pt08_new.root");
  TFile *na22_1M_t_gauss_0pt18_0pt08 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt18_0pt08_new.root");
  TFile *na22_1M_t_gauss_0pt20_0pt08 = new TFile("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt20_0pt08_new.root");

  //read txt file
  string line;
  vector<Double_t> vdetnum_na22_expt,vthresh_na22_expt,vdetnum_na22_1M_postSmear_0pt10,vthresh_na22_1M_postSmear_0pt10,vdetnum_na22_1M_postSmear_0pt15,vthresh_na22_1M_postSmear_0pt15,vdetnum_na22_1M_postSmear_0pt18,vthresh_na22_1M_postSmear_0pt18,vdetnum_na22_1M_postSmear_0pt20,vthresh_na22_1M_postSmear_0pt20;
  vector<Double_t> vdetnum_t100,vthresh_t100,vdetnum_t150,vthresh_t150,vdetnum_t180,vthresh_t180,vdetnum_t200,vthresh_t200;
  vector<Double_t> vdetnum_t_gauss_0pt10,vthresh_t_gauss_0pt10,vdetnum_t_gauss_0pt15,vthresh_t_gauss_0pt15,vdetnum_t_gauss_0pt18,vthresh_t_gauss_0pt18,vdetnum_t_gauss_0pt20,vthresh_t_gauss_0pt20;

  //expt
  ifstream na22_expt("/data/lansce/analysis/yields/exp_detector_hardware_thresholds.txt");
  if(na22_expt.is_open()){
    int linecount = 0;
    while(getline(na22_expt,line)){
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
	  vdetnum_na22_expt.push_back(atof(detnumb.c_str()));
	  vthresh_na22_expt.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  //simulated postsmear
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
	  if(detnumb == 11){
	    cout << "************ detnum " << detnumb << ", thresh = " << thresh << endl;
	  }
	}
      }
    }
  }

  ifstream postSmear_0pt20txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_postSmear_0pt20_new.txt");
  if(postSmear_0pt20txt.is_open()){
    int linecount = 0;
    while(getline(postSmear_0pt20txt,line)){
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
	  vdetnum_na22_1M_postSmear_0pt20.push_back(atof(detnumb.c_str()));
	  vthresh_na22_1M_postSmear_0pt20.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  //simulated t
  ifstream t100txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_100_new.txt");
  if(t100txt.is_open()){
    int linecount = 0;
    while(getline(t100txt,line)){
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
	  vdetnum_t100.push_back(atof(detnumb.c_str()));  
	  vthresh_t100.push_back(atof(thresh.c_str()));
	}
      }
    }
  } 

  ifstream t150txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_150_new.txt");
  if(t150txt.is_open()){
    int linecount = 0;
    while(getline(t150txt,line)){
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
	  vdetnum_t150.push_back(atof(detnumb.c_str()));
	  vthresh_t150.push_back(atof(thresh.c_str()));
	}
      }
    }
  } 

  ifstream t180txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_180_new.txt");
  if(t180txt.is_open()){
    int linecount = 0;
    while(getline(t180txt,line)){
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
	  vdetnum_t180.push_back(atof(detnumb.c_str()));
	  vthresh_t180.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  ifstream t200txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_200_new.txt");
  if(t200txt.is_open()){
    int linecount = 0;
    while(getline(t200txt,line)){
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
	  vdetnum_t200.push_back(atof(detnumb.c_str()));
	  vthresh_t200.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  //simulated gaussian
  ifstream tgausst0pt10txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt10_0pt08_new.txt");
  if(tgausst0pt10txt.is_open()){
    int linecount = 0;
    while(getline(tgausst0pt10txt,line)){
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
	  vdetnum_t_gauss_0pt10.push_back(atof(detnumb.c_str()));
	  vthresh_t_gauss_0pt10.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  ifstream tgausst0pt15txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt15_0pt08_new.txt");
  if(tgausst0pt15txt.is_open()){
    int linecount = 0;
    while(getline(tgausst0pt15txt,line)){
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
	  vdetnum_t_gauss_0pt15.push_back(atof(detnumb.c_str()));
	  vthresh_t_gauss_0pt15.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  ifstream tgausst0pt18txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt18_0pt08_new.txt");
  if(tgausst0pt18txt.is_open()){
    int linecount = 0;
    while(getline(tgausst0pt18txt,line)){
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
	  vdetnum_t_gauss_0pt18.push_back(atof(detnumb.c_str()));
	  vthresh_t_gauss_0pt18.push_back(atof(thresh.c_str()));
	  //cout << " "
	}
      }
    }
  }

  ifstream tgausst0pt20txt("/data/lansce/analysis/yields/detector_hardware_thresholds_na22_1M_t_gauss_0pt20_0pt08_new.txt");
  if(tgausst0pt20txt.is_open()){
    int linecount = 0;
    while(getline(tgausst0pt20txt,line)){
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
	  vdetnum_t_gauss_0pt20.push_back(atof(detnumb.c_str()));
	  vthresh_t_gauss_0pt20.push_back(atof(thresh.c_str()));
	}
      }
    }
  }

  //post smear comparison
  for(Int_t i = 0; i < 162; i++){
    vna22_1M_postSmear[i]->cd();
    
    //experimental data
    TH1D *exptna22 = (TH1D*)na22_experiment->Get(Form("threshold_%d",i));
    exptna22->SetName(Form("exp_na22_%d_smear",i));
    exptna22->SetLineColor(kBlue);
    TLine *threshline4 = new TLine(vthresh_na22_expt[i],0.0,vthresh_na22_expt[i],20000);
    threshline4->SetLineColor(kBlue);
    threshline4->SetLineWidth(2);
    //exptna22->GetXaxis()->SetRangeUser(0.0,1.5);

    //simulated spectra
    TH1D *hna22_1M_postSmear_0pt10 = (TH1D*)na22_1M_postSmear_0pt10->Get(Form("threshold_%d",i));
    hna22_1M_postSmear_0pt10->SetName(Form("hna22_1M_postSmear_0pt10_%d",i));
    hna22_1M_postSmear_0pt10->SetLineColor(kGreen);
    //TF1 *checks = (TF1*)na22_1M_postSmear_0pt10->Get(Form("checksfit_%d",i));
    //checks->SetName(Form("checksfit_cna22_1M_postSmear_0pt10_%d",i));
    //checks->SetLineColor(kBlack);
    TLine *threshline = new TLine(vthresh_na22_1M_postSmear_0pt10[i],0.0,vthresh_na22_1M_postSmear_0pt10[i],20000);
    threshline->SetLineColor(kGreen);
    threshline->SetLineWidth(2);
    
    TH1D *hna22_1M_postSmear_0pt15 = (TH1D*)na22_1M_postSmear_0pt15->Get(Form("threshold_%d",i));
    hna22_1M_postSmear_0pt15->SetName(Form("hna22_1M_postSmear_0pt15_%d",i));
    hna22_1M_postSmear_0pt15->SetLineColor(kBlack);
    //TF1 *checks2 = (TF1*)na22_1M_postSmear_0pt15->Get(Form("checksfit_%d",i));
    //checks2->SetName(Form("checksfit_cna22_1M_postSmear_0pt15_%d",i));
    //checks2->SetLineColor(kBlack);
    TLine *threshline2 = new TLine(vthresh_na22_1M_postSmear_0pt15[i],0.0,vthresh_na22_1M_postSmear_0pt15[i],20000);
    threshline2->SetLineColor(kBlack);
    threshline2->SetLineWidth(2);
    
    TH1D *hna22_1M_postSmear_0pt18 = (TH1D*)na22_1M_postSmear_0pt18->Get(Form("threshold_%d",i));
    hna22_1M_postSmear_0pt18->SetName(Form("hna22_1M_postSmear_0pt18_%d",i));
    hna22_1M_postSmear_0pt18->SetLineColor(kCyan);
    //TF1 *checks3 = (TF1*)na22_1M_postSmear_0pt15->Get(Form("checksfit_%d",i));
    //checks3->SetName(Form("checksfit_cna22_1M_postSmear_0pt18_%d",i));
    //checks3->SetLineColor(kBlack);
    TLine *threshline3 = new TLine(vthresh_na22_1M_postSmear_0pt18[i],0.0,vthresh_na22_1M_postSmear_0pt18[i],20000);
    threshline3->SetLineColor(kCyan);
    threshline3->SetLineWidth(2);
    
    TH1D *hna22_1M_postSmear_0pt20 = (TH1D*)na22_1M_postSmear_0pt20->Get(Form("threshold_%d",i));
    hna22_1M_postSmear_0pt20->SetName(Form("hna22_1M_postSmear_0pt20_%d",i));
    hna22_1M_postSmear_0pt20->SetLineColor(kViolet);
    //TF1 *checks4 = (TF1*)na22_1M_postSmear_0pt20->Get(Form("checksfit_%d",i));
    //checks4->SetName(Form("checksfit_cna22_1M_postSmear_0pt20_%d",i));
    //checks4->SetLineColor(kBlack);
    TLine *threshline5 = new TLine(vthresh_na22_1M_postSmear_0pt20[i],0.0,vthresh_na22_1M_postSmear_0pt20[i],20000);
    threshline5->SetLineColor(kViolet);
    threshline5->SetLineWidth(2);
    
    if(i == 11){
      cout << "thresh value of " << i << "  " << vthresh_na22_1M_postSmear_0pt18[i] << endl;
    }  
    
    Double_t fitrangelow, fitrangehigh, maxbincontent = 0, maxbincontent10 = 0, maxbincontent15 = 0, maxbincontent18 = 0,maxbincontent20 = 0;
    Double_t scalefactor10 = 0, scalefactor15 = 0, scalefactor18 = 0, scalefactor20 = 0;
    Int_t fitrangelowbin,fitrangehighbin;
    //prompt user for fit ranges
    fitrangelow = 0.10; 
    fitrangehigh = 0.70;

    TAxis *EsumAxis = exptna22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = exptna22->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_postSmear_0pt10->GetBinContent(j);
      if(temp > maxbincontent10){
	maxbincontent10 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_postSmear_0pt15->GetBinContent(j);
      if(temp > maxbincontent15){
	maxbincontent15 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_postSmear_0pt18->GetBinContent(j);
      if(temp > maxbincontent18){
	maxbincontent18 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_postSmear_0pt20->GetBinContent(j);
      if(temp > maxbincontent20){
	maxbincontent20 = temp;
      }
    }
    scalefactor10 = maxbincontent/maxbincontent10;
    scalefactor15 = maxbincontent/maxbincontent15;
    scalefactor18 = maxbincontent/maxbincontent18;
    scalefactor20 = maxbincontent/maxbincontent20;  

    hna22_1M_postSmear_0pt10->Scale(scalefactor10);
    hna22_1M_postSmear_0pt15->Scale(scalefactor15);
    hna22_1M_postSmear_0pt18->Scale(scalefactor18);
    hna22_1M_postSmear_0pt20->Scale(scalefactor20);

    exptna22->Draw("hist");
    threshline4->Draw("same");

    hna22_1M_postSmear_0pt10->Draw("hist same");
    threshline->Draw("same");

    hna22_1M_postSmear_0pt15->Draw("hist same");
    threshline2->Draw("same");
    
    hna22_1M_postSmear_0pt18->Draw("hist same");
    threshline3->Draw("same");

    hna22_1M_postSmear_0pt20->Draw("hist same");
    threshline5->Draw("same");
  }

  c10000->cd();
  c10000->cd();

  //t comparison 
  for(Int_t i = 0; i < 162; i++){
    vcna22_1M_tt[i]->cd();
    
    //experimental data
    TH1D *exptna22 = (TH1D*)na22_experiment->Get(Form("threshold_%d",i));
    exptna22->SetName(Form("exp_na22_%d_t",i));
    exptna22->SetLineColor(kBlue);
    TLine *threshline = new TLine(vthresh_na22_expt[i],0.0,vthresh_na22_expt[i],20000);
    threshline->SetLineColor(kBlue);
    threshline->SetLineWidth(2);

    //simulated spectra
    TH1D *hna22_1M_t_100 = (TH1D*)na22_1M_t_100->Get(Form("threshold_%d",i));
    hna22_1M_t_100->SetName(Form("hna22_1M_t_100_%d",i));
    hna22_1M_t_100->SetLineColor(kGreen);
    TLine *threshline1 = new TLine(vthresh_t100[i],0.0,vthresh_t100[i],20000);
    threshline1->SetLineColor(kGreen);
    threshline1->SetLineWidth(2);

    TH1D *hna22_1M_t_150 = (TH1D*)na22_1M_t_150->Get(Form("threshold_%d",i));
    hna22_1M_t_150->SetName(Form("hna22_1M_t_150_%d",i));
    hna22_1M_t_150->SetLineColor(kBlack);
    TLine *threshline2 = new TLine(vthresh_t150[i],0.0,vthresh_t150[i],20000);
    threshline2->SetLineColor(kBlack);
    threshline2->SetLineWidth(2);

    TH1D *hna22_1M_t_180 = (TH1D*)na22_1M_t_180->Get(Form("threshold_%d",i));
    hna22_1M_t_180->SetName(Form("hna22_1M_t_180_%d",i));
    hna22_1M_t_180->SetLineColor(kCyan);
    TLine *threshline3 = new TLine(vthresh_t180[i],0.0,vthresh_t180[i],20000);
    threshline3->SetLineColor(kCyan);
    threshline3->SetLineWidth(2);

    TH1D *hna22_1M_t_200 = (TH1D*)na22_1M_t_180->Get(Form("threshold_%d",i));
    hna22_1M_t_200->SetName(Form("hna22_1M_t_200_%d",i));
    hna22_1M_t_200->SetLineColor(kViolet);
    TLine *threshline4 = new TLine(vthresh_t200[i],0.0,vthresh_t200[i],20000);
    threshline4->SetLineColor(kViolet);
    threshline4->SetLineWidth(2);

    Double_t fitrangelow, fitrangehigh, maxbincontent = 0, maxbincontent10 = 0, maxbincontent15 = 0, maxbincontent18 = 0,maxbincontent20 = 0;
    Double_t scalefactor10 = 0, scalefactor15 = 0, scalefactor18 = 0, scalefactor20 = 0;
    Int_t fitrangelowbin,fitrangehighbin;
    //prompt user for fit ranges
    fitrangelow = 0.10; 
    fitrangehigh = 0.70;

    TAxis *EsumAxis = exptna22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = exptna22->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_100->GetBinContent(j);
      if(temp > maxbincontent10){
	maxbincontent10 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_150->GetBinContent(j);
      if(temp > maxbincontent15){
	maxbincontent15 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_180->GetBinContent(j);
      if(temp > maxbincontent18){
	maxbincontent18 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_200->GetBinContent(j);
      if(temp > maxbincontent20){
	maxbincontent20 = temp;
      }
    }
    scalefactor10 = maxbincontent/maxbincontent10;
    scalefactor15 = maxbincontent/maxbincontent15;
    scalefactor18 = maxbincontent/maxbincontent18;
    scalefactor20 = maxbincontent/maxbincontent20;  

    hna22_1M_t_100->Scale(scalefactor10);
    hna22_1M_t_150->Scale(scalefactor15);
    hna22_1M_t_180->Scale(scalefactor18);
    hna22_1M_t_200->Scale(scalefactor20);

    exptna22->Draw("hist");
    threshline->Draw("same");

    hna22_1M_t_100->Draw("hist same");
    threshline1->Draw("same");

    hna22_1M_t_150->Draw("hist same");
    threshline2->Draw("same");

    hna22_1M_t_180->Draw("hist same");
    threshline3->Draw("same");

    hna22_1M_t_200->Draw("hist same");
    threshline4->Draw("same");
  }

  c10000->cd();

  for(Int_t i = 0; i < 162; i++){
    vna22_1M_t_gauss[i]->cd();

    //experimental data
    TH1D *exptna22 = (TH1D*)na22_experiment->Get(Form("threshold_%d",i));
    exptna22->SetName(Form("exp_na22_%d_gauss",i));
    exptna22->SetLineColor(kBlue);
    TLine *threshline = new TLine(vthresh_na22_expt[i],0.0,vthresh_na22_expt[i],20000);
    threshline->SetLineColor(kBlue);
    threshline->SetLineWidth(2);

    //simulated spectra
    TH1D *hna22_1M_t_gauss_0pt10_0pt08 = (TH1D*)na22_1M_t_gauss_0pt10_0pt08->Get(Form("threshold_%d",i));
    hna22_1M_t_gauss_0pt10_0pt08->SetName(Form("hna22_1M_t_gauss_0pt10_0pt08_%d",i));
    hna22_1M_t_gauss_0pt10_0pt08->SetLineColor(kGreen);
    TLine *threshline1 = new TLine(vthresh_t_gauss_0pt10[i],0.0,vthresh_t_gauss_0pt10[i],20000);
    threshline1->SetLineColor(kGreen);
    threshline1->SetLineWidth(2);

    TH1D *hna22_1M_t_gauss_0pt15_0pt08 = (TH1D*)na22_1M_t_gauss_0pt15_0pt08->Get(Form("threshold_%d",i));
    hna22_1M_t_gauss_0pt15_0pt08->SetName(Form("hna22_1M_t_gauss_0pt15_0pt08_%d",i));
    hna22_1M_t_gauss_0pt15_0pt08->SetLineColor(kBlack);
    TLine *threshline2 = new TLine(vthresh_t_gauss_0pt15[i],0.0,vthresh_t_gauss_0pt15[i],20000);
    threshline2->SetLineColor(kBlack);
    threshline2->SetLineWidth(2);

    TH1D *hna22_1M_t_gauss_0pt18_0pt08 = (TH1D*)na22_1M_t_gauss_0pt18_0pt08->Get(Form("threshold_%d",i));
    hna22_1M_t_gauss_0pt18_0pt08->SetName(Form("hna22_1M_t_gauss_0pt18_0pt08_%d",i));
    hna22_1M_t_gauss_0pt18_0pt08->SetLineColor(kCyan);
    TLine *threshline3 = new TLine(vthresh_t_gauss_0pt18[i],0.0,vthresh_t_gauss_0pt18[i],20000);
    threshline3->SetLineColor(kCyan);
    threshline3->SetLineWidth(2);

    TH1D *hna22_1M_t_gauss_0pt20_0pt08 = (TH1D*)na22_1M_t_gauss_0pt20_0pt08->Get(Form("threshold_%d",i));
    hna22_1M_t_gauss_0pt20_0pt08->SetName(Form("hna22_1M_t_gauss_0pt20_0pt08_%d",i));
    hna22_1M_t_gauss_0pt20_0pt08->SetLineColor(kViolet);
    TLine *threshline4 = new TLine(vthresh_t_gauss_0pt20[i],0.0,vthresh_t_gauss_0pt20[i],20000);
    threshline4->SetLineColor(kViolet);
    threshline4->SetLineWidth(2);

    Double_t fitrangelow, fitrangehigh, maxbincontent = 0, maxbincontent10 = 0, maxbincontent15 = 0, maxbincontent18 = 0,maxbincontent20 = 0;
    Double_t scalefactor10 = 0, scalefactor15 = 0, scalefactor18 = 0, scalefactor20 = 0;
    Int_t fitrangelowbin,fitrangehighbin;
    //prompt user for fit ranges
    fitrangelow = 0.10; 
    fitrangehigh = 0.70;

    TAxis *EsumAxis = exptna22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = exptna22->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_gauss_0pt10_0pt08->GetBinContent(j);
      if(temp > maxbincontent10){
	maxbincontent10 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_gauss_0pt15_0pt08->GetBinContent(j);
      if(temp > maxbincontent15){
	maxbincontent15 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_gauss_0pt18_0pt08->GetBinContent(j);
      if(temp > maxbincontent18){
	maxbincontent18 = temp;
      }
    }
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hna22_1M_t_gauss_0pt20_0pt08->GetBinContent(j);
      if(temp > maxbincontent20){
	maxbincontent20 = temp;
      }
    }
    scalefactor10 = maxbincontent/maxbincontent10;
    scalefactor15 = maxbincontent/maxbincontent15;
    scalefactor18 = maxbincontent/maxbincontent18;
    scalefactor20 = maxbincontent/maxbincontent20;  

    hna22_1M_t_gauss_0pt10_0pt08->Scale(scalefactor10);
    hna22_1M_t_gauss_0pt15_0pt08->Scale(scalefactor15);
    hna22_1M_t_gauss_0pt18_0pt08->Scale(scalefactor18);
    hna22_1M_t_gauss_0pt20_0pt08->Scale(scalefactor20);

    exptna22->Draw("hist");
    threshline->Draw("same");

    hna22_1M_t_gauss_0pt10_0pt08->Draw("hist same");
    threshline1->Draw("same");

    hna22_1M_t_gauss_0pt15_0pt08->Draw("hist same");
    threshline2->Draw("same");

    hna22_1M_t_gauss_0pt18_0pt08->Draw("hist same");
    threshline3->Draw("same");

    hna22_1M_t_gauss_0pt20_0pt08->Draw("hist same");
    threshline4->Draw("same");
  }


  c10000->cd();





  fout->cd();

  /*for(Int_t i = 0; i < vna22_1M_postSmear.size(); i++){
    vna22_1M_postSmear[i]->Write();
    vcna22_1M_tt[i]->Write();
    vna22_1M_t_gauss[i]->Write();
    }*/

  /*for(Int_t i = 0; i < vna22_1M_postSmear.size(); i++){
    vna22_1M_postSmear[i]->Write();
  }

  for(Int_t i = 0; i < vna22_1M_postSmear.size(); i++){
    vcna22_1M_tt[i]->Write();
    }*/

  for(Int_t i = 0; i < vna22_1M_postSmear.size(); i++){
    vna22_1M_t_gauss[i]->Write();
  }

  fout->Write();
}
