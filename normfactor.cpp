#include "protonscalers.h"


using namespace std;


Double_t normfactor(int primary, int secondary){

  //integration limits
  Double_t x_low = 18.6;        
  Double_t x_high = 20.1;

  Double_t primary_normfactor = 0;
  Double_t secondary_normfactor = 0;
  Double_t normfactor = 0;

  //read in files
  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018.root";
  string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018.root";
  string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018.root";
  string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  
  string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  
  string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_all_2018.root";*/

  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
  string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
  string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
  string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  //10 ns CW
  string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  //10 ns CW
  string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";*/

  string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018_threshold_180keV.root";
  string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018_threshold_180keV.root";
  string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018_threshold_180keV.root";
  string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  //10 ns CW
  string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  //10 ns CW
  string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_all_2018_threshold_180keV.root";

  //assigning pramary isotope
  TFile *summed_file;
  if(primary == 114 || secondary == 114){
    summed_file = new TFile(Cd114_filepath.c_str());
    //TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_Corrected");
    TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_corr");
   
    TAxis *xaxis = hU235_En_Corrected->GetXaxis();
    Int_t binx1 = xaxis->FindBin(x_low);
    Int_t binx2 = xaxis->FindBin(x_high);
    if(primary == 114){
      primary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "primary_normfactor 114 = " << primary_normfactor << endl; 
    }if(secondary == 114){
      secondary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "secondary_normfactor = " << secondary_normfactor << endl; 
    }
  }
  if(primary == 113 || secondary == 113){
    summed_file = new TFile(Cd113_filepath.c_str());
    //TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_Corrected");
    TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_corr");
   
    TAxis *xaxis = hU235_En_Corrected->GetXaxis();
    Int_t binx1 = xaxis->FindBin(x_low);
    Int_t binx2 = xaxis->FindBin(x_high);
    if(primary == 113){
      primary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "primary_normfactor = " << primary_normfactor << endl; 
    }if(secondary == 113){
      secondary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "secondary_normfactor 113 = " << secondary_normfactor << endl; 
    }
  }
  if(primary == 112 || secondary == 112){
    summed_file = new TFile(Cd112_filepath.c_str());
    //TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_Corrected");
    TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_corr");
   
    TAxis *xaxis = hU235_En_Corrected->GetXaxis();
    Int_t binx1 = xaxis->FindBin(x_low);
    Int_t binx2 = xaxis->FindBin(x_high);
    if(primary == 112){
      primary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "primary_normfactor = " << primary_normfactor << endl; 
    }if(secondary == 112){
      secondary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "secondary_normfactor 112 = " << secondary_normfactor << endl; 
    }
  }
  if(primary == 111 || secondary == 111){
    summed_file = new TFile(Cd111_filepath.c_str());
    //TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_Corrected");
    TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_corr");
   
    TAxis *xaxis = hU235_En_Corrected->GetXaxis();
    Int_t binx1 = xaxis->FindBin(x_low);
    Int_t binx2 = xaxis->FindBin(x_high);
    if(primary == 111){
      primary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "primary_normfactor = " << primary_normfactor << endl; 
    }if(secondary == 111){
      secondary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "secondary_normfactor 111 = " << secondary_normfactor << endl; 
    }
  }
  if(primary == 110 || secondary == 110){
    summed_file = new TFile(Cd110_filepath.c_str());
    //TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_Corrected");
    TH1D* hU235_En_Corrected = (TH1D*)summed_file->Get("U235_En_corr");

    TAxis *xaxis = hU235_En_Corrected->GetXaxis();
    Int_t binx1 = xaxis->FindBin(x_low);
    Int_t binx2 = xaxis->FindBin(x_high);
    if(primary == 110){
      primary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "primary_normfactor = " << primary_normfactor << endl; 
    }if(secondary == 110){
      secondary_normfactor = hU235_En_Corrected->Integral(binx1,binx2);
      //cout << "secondary_normfactor 111 = " << secondary_normfactor << endl; 
    }
  }


  normfactor = primary_normfactor/secondary_normfactor;
  //cout << "normfactor for " << secondary << " = "<< normfactor << endl;
  //cout << "ratio of incident neutrons for " << secondary << " = "<< normfactor << endl;
  //cout << "ratio of incident neutrons " << primary <<"/"<< secondary << " = "  << normfactor << endl;

  return normfactor;
}
