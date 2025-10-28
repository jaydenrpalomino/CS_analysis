#include <iostream>
#include "main.h"
#include "diceboxinput.h"

using namespace std;


int main(){ 
//int main(Int_t argc, char* argv[]){ 
  
  /*if(argc < 4){
    cout << "Proper usage is: ./DICEBOXINPUT_Analysis source fitrangelow fitrangehigh ..." << endl;
    exit(-1);
  }
  
  //read in source number
  int source = atoi(argv[1]); 

  //vector for fit ranges
  vector<Double_t> fitrangelow,fitrangehigh;
  
  //read in secondary isotopes
  for(int i = 2; i < argc; i++){
    fitrangelow.push_back(atoi(argv[i]));
    fitrangehigh.push_back(atoi(argv[i+1]));
  }
 
  TH2D *hGammaCalib;
  //Na22 input file with both Energy_Threshold and HAVE_Threshold set to zero and gamma gate set at 0.01MeV
  TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Na22_107980_107982__108563_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //Ba133
  TFile *f7 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Ba133_107976_107979_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //Y88
  TFile *f8 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Y88_107969_107972_10ns_CW_0ns_CBT_0ns_DEBT.root");

  TFile *source_file;
  if(source == 22){
    source_file = f1;
    hGammaCalib = (TH2D*)source_file->Get("ESlow_ID_gammaNoPU");
  }
  if(source == 133){
    source_file = f7;
    hGammaCalib = (TH2D*)source_file->Get("ESlow_ID_gammaNoPU");
  }
  if(source == 88){
    source_file = f8;
    hGammaCalib = (TH2D*)source_file->Get("ESlow_ID_gammaNoPU");
  }
 

  //diceboxinput(hGammaCalib,fitrangelow,fitrangehigh,source);*/
  diceboxinput();
  

  return 0;

}
