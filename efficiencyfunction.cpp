#include "efficiencyfunction.h"
#include "subtractpb.h"
#include "main.h"


using namespace std;




void efficiencyfunction(Double_t &efficiency,  Double_t &effuncertaintylow,  Double_t &effuncertaintyhigh){

  cout << endl << endl << "********************EFFICIENCY CALCULATION********************************************" << endl;

  //output file
  TFile *fout = new TFile("/data/lansce/analysis/yields/efficiencyfile.root","RECREATE");

  vector<Double_t> vEnergyGamma,vEnergyGammamin,vEfficiencyval,vErrornegative,vErrorpositive; 
  string line;
  Double_t errorofratios = 0.015; 
  TGraphAsymmErrors *detectionefficiencurve = new TGraphAsymmErrors();
  TCanvas *c100 = new TCanvas("tgraph_efficiency_curve","tgraph_efficiency_curve");

  //read efficiency curve data
  ifstream effcurve("/home/kta38/lansce/Analysis/EFFICIENCY_CURVE_DATA.txt");
  if(effcurve.is_open()){
    int linecount = 0;
    while(getline(effcurve,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 1){
	  //each line has 5 numbers separated by a space
	  stringstream iss(line);
	  string temp_egamma;
	  string temp_egammamin;
	  string temp_eff;
	  string temp_errneg;
	  string temp_errpos;
	  iss >> temp_egamma;
 	  iss >> temp_egammamin;
	  iss >> temp_eff;
	  iss >> temp_errneg;
	  iss >> temp_errpos;
	  vEnergyGamma.push_back(atof(temp_egamma.c_str()));
	  vEnergyGammamin.push_back(atof(temp_egammamin.c_str()));
	  vEfficiencyval.push_back(atof(temp_eff.c_str()));
	  vErrornegative.push_back(atof(temp_errneg.c_str()));
	  vErrorpositive.push_back(atof(temp_errpos.c_str()));
	}
      }
    }
  }
  //tgraph
  for(Int_t i = 0; i < vEnergyGamma.size(); i++){
    Double_t errornegative = sqrt(pow(vErrornegative[i],2) + pow(vEfficiencyval[i]*errorofratios,2));
    Double_t errorpositive = sqrt(pow(vErrorpositive[i],2) + pow(vEfficiencyval[i]*errorofratios,2));
    detectionefficiencurve->SetPoint(i,vEnergyGamma.at(i),vEfficiencyval.at(i));
    detectionefficiencurve->SetPointError(i,0,0,errornegative,errorpositive);   
    //cout <<"**** gamma E = "<<vEnergyGamma[i]<<", efficiency = "<<vEfficiencyval[i]<<", error neg = "<< errornegative <<", error pos = "<< errorpositive << endl;
    if(vEnergyGamma[i] == 5.1){
      efficiency = vEfficiencyval[i];
      effuncertaintylow = errornegative;
      effuncertaintyhigh = errorpositive;
      cout <<"**** gamma E = "<<vEnergyGamma[i]<<", efficiency = "<<vEfficiencyval[i]<<", error neg = "<< errornegative <<", error pos = "<< errorpositive << endl;
    }
  }
  detectionefficiencurve->SetTitle("; E_{#gamma,min} [MeV]; Efficiency [absolute units]");
  detectionefficiencurve->GetXaxis()->CenterTitle(true);
  detectionefficiencurve->GetYaxis()->CenterTitle(true);
  detectionefficiencurve->SetMarkerStyle(21);
  //detectionefficiencurve->SetMarkerSize(0.5);
  detectionefficiencurve->GetXaxis()->SetLimits(2.,6.4);
  detectionefficiencurve->GetHistogram()->SetMinimum(0.0);
  detectionefficiencurve->GetHistogram()->SetMaximum(0.9);
  c100->cd();
  detectionefficiencurve->Draw("AP");
  



  cout << endl << "Eficiency curve data is loaded and plotted"<< endl;
  //efficiency = 0.51;
  //efficiency_uncertainty = 0.0024;
  //efficiency = 0.34;
  //efficiency_uncertainty = 0.0204;

  cout << "Global average efficiency cut = " << efficiency << " uncertainty low = " << effuncertaintylow << ", uncertainty high = " << effuncertaintyhigh << endl;











  

  fout->cd();

  c100->Write();

  //hprimary_afterpbsub->Write();
  //c100->Write();

  //hprimary_afterpbsub_1D->Write();
  //c101->Write();

  //endf_Cd114nt_broadened->Write("endf_Cd114nt_broadened");
  //c102->Write();

  //c103->Write();


  fout->Write();
}
