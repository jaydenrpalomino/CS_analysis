#include <stdint.h>
#include <stdlib.h>     /* atoi */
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
#include <TSystem.h>
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
using namespace std;

//compton edge cal
Double_t comptonE(Double_t E){  
  return (2 * E * E)/(2 * E + 0.511);
}
//double gaussian
Double_t TwoGFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3]*exp(-0.5*pow(((x[0]-par[4])/par[5]),2));
}

Double_t akyemfunc(Double_t *x, Double_t *par){
  return par[0]*(1/(1 + exp((x[0]-par[1])/par[2])));
  //return par[0]*(1/(1 + exp((x[0]-par[1])/0.4)));
  //return par[0]*(1/(1 + exp((x[0]-par[1])/par[2])));
  //return 1/(1 + exp((x[0]-par[0])/2.59*pow(10,-8)));
}

Double_t bosomefunc(Double_t *x, Double_t *par){
  //return par[0]*((1/(1 + exp(x[0]-par[3])/par[4])));
  return par[0]*((1/(1 + exp((x[0]-par[1])/par[2]))) + (1/(1 + exp((x[0]-par[3])/par[4]))));
}

Double_t akyemansafunc(Double_t *x, Double_t *par){
  //return (par[0]*((1/(1 + exp((x[0]-par[1])/par[2]))) + (1/(1 + exp((x[0]-par[3])/par[4])))) + par[5]*exp(-0.5*pow(((x[0]-par[6])/par[7]),2)) + par[8]*exp(-0.5*pow(((x[0]-par[9])/par[10]),2)));
  //return par[0]*(1/(1 + exp((x[0]-par[1])/par[2]))) + par[3]*(1/(1 + exp((x[0]-par[4])/par[5]))); //works
  //return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3]*exp(-0.5*pow(((x[0]-par[4])/par[5]),2)); //works
  return par[0]*(1/(1 + exp((x[0]-par[1])/par[2]))) + par[3]*(1/(1 + exp((x[0]-par[4])/par[5]))) +  par[6]*exp(-0.5*pow(((x[0]-par[7])/par[8]),2)) + par[9]*exp(-0.5*pow(((x[0]-par[10])/par[11]),2));
}


void fermifunc(){

  TCanvas *gtk = new TCanvas("tryhere");
  //output file
  TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/fermioutput.root ","RECREATE");
  //input
  TFile *pube = new TFile("/data/lansce/7862-A/analysis/yields/fermidice.root");
  TH1D *hresolution = (TH1D*)pube->Get("PuBe_148");

  gtk->cd();
  //compton edge
  Double_t comp3pt9 = comptonE(3.9);   
  Double_t comp4pt4 = comptonE(4.4);
  Double_t range3pt9 = 4.0, range4pt4 = 4.6;
  cout << "compton edge for 3.9MeV = " << comp3pt9 << "MeV, and for 4.4MeV = " << comp4pt4 << "MeV" << endl;
  TLine *lyn1 = new TLine(comp3pt9,0.0,comp3pt9,220);
  TLine *lyn2 = new TLine(comp4pt4,0.0,comp4pt4,220);
  Double_t fitrangelow = 3.60, fitrangehigh = 4.10, fitrangelow2 = 4.20, fitrangehigh2 = 4.82;

  TF1 *gausfemi = new TF1("gausfemi",akyemansafunc,3.4,4.82,12); //11 
  /*gausfemi->SetParameter(0,100);
  gausfemi->SetParameter(1,comp3pt9+6*0.005*comp3pt9);
  gausfemi->SetParameter(2,0.005*comp3pt9);
  gausfemi->SetParameter(3,comp4pt4+6*0.0025*comp4pt4);
  gausfemi->SetParameter(4,0.0025*comp4pt4);
  gausfemi->SetParameter(5,443);
  gausfemi->SetParameter(6,3.905);
  gausfemi->SetParameter(7,0.219512);
  gausfemi->SetParameter(8,441);
  gausfemi->SetParameter(9,4.405);
  gausfemi->SetParameter(10,0.151507);
  gausfemi->SetLineColor(kRed);
  gausfemi->SetLineWidth(2);
  gausfemi->Draw();*/

  gausfemi->SetParameter(0,100);
  gausfemi->SetParameter(1,comp3pt9+6*0.005*comp3pt9);
  gausfemi->SetParameter(2,0.005*comp3pt9);
  gausfemi->SetParameter(3,100);
  gausfemi->SetParameter(4,comp4pt4+6*0.0025*comp4pt4);
  gausfemi->SetParameter(5,0.0025*comp4pt4);

  gausfemi->SetParameter(6,443); 
  gausfemi->SetParameter(7,3.905);
  gausfemi->SetParameter(8,0.219512);
  gausfemi->SetParameter(9,441);
  gausfemi->SetParameter(10,4.405);
  gausfemi->SetParameter(11,0.151507);
  gausfemi->SetLineColor(kRed);
  gausfemi->SetLineWidth(2);
  gausfemi->Draw();

  /*gausfemi->SetParameter(0,100);
  gausfemi->SetParameter(1,comp3pt9+6*0.005*comp3pt9);
  gausfemi->SetParameter(2,0.005*comp3pt9);
  gausfemi->SetParameter(3,100);
  gausfemi->SetParameter(4,comp4pt4+6*0.0025*comp4pt4);
  gausfemi->SetParameter(5,0.0025*comp4pt4);
  gausfemi->SetLineColor(kRed);
  gausfemi->SetLineWidth(2);
  //gausfemi->Draw();*/
  /*gausfemi->SetParameter(0,443); //works
  gausfemi->SetParameter(1,3.905);
  gausfemi->SetParameter(2,0.219512);
  gausfemi->SetParameter(3,441);
  gausfemi->SetParameter(4,4.405);
  gausfemi->SetParameter(5,0.151507);
  gausfemi->SetLineColor(kRed);
  gausfemi->SetLineWidth(2);
  gausfemi->Draw();*/

  TF1 *doublegaus = new TF1("doublegaus",TwoGFunction,fitrangelow,fitrangehigh2,6);
  doublegaus->SetParameter(0,443); //443
  doublegaus->SetParameter(1,3.905);
  doublegaus->SetParameter(2,0.219512); 
  doublegaus->SetParameter(3,441); //441
  doublegaus->SetParameter(4,4.405);
  doublegaus->SetParameter(5,0.151507);
  doublegaus->SetLineColor(kBlue);
  doublegaus->SetLineWidth(2);
  doublegaus->Draw("same");
  //gausfemi->Draw("same");

  cout << "3.9 centroid = " << comp3pt9+6*0.0025*comp3pt9 << ", 4.4 centroid = " << comp4pt4+6*0.0025*comp4pt4 << ", 3.9 width = " << 0.005*comp3pt9 << ", 4.4 width = " << 0.0025*comp4pt4 << endl;

  TF1 *totalfunc = new TF1("totalfunc",bosomefunc,3.4,4.8,5);
  totalfunc->SetParameter(0,100);
  //totalfunc->SetParameter(1,comp3pt9+6*0.005*comp3pt9);
  totalfunc->SetParameter(1,comp3pt9+6*0.0025*comp3pt9);
  //totalfunc->SetParameter(2,0.005*comp3pt9);
  totalfunc->SetParameter(2,0.0103963);
  totalfunc->SetParameter(3,comp4pt4+6*0.0025*comp4pt4);
  totalfunc->SetParameter(4,0.0025*comp4pt4);
  totalfunc->SetLineColor(kViolet);
  totalfunc->SetLineWidth(2);
  totalfunc->Draw("same");

  /*TF1 *hkdl = new TF1("hkdl",akyemfunc,3.4,4.8,3);  //0,20 
  hkdl->SetParameter(0,100);
  hkdl->SetParameter(1,comp3pt9+6*0.005*comp3pt9);  //add ,comp3pt9+0.75*comp3pt9
  hkdl->SetParameter(2,0.005*comp3pt9);
  hkdl->SetLineColor(kRed);
  hkdl->SetLineWidth(2);
  hkdl->Draw();

  TF1 *hjkl = new TF1("hjkl",akyemfunc,3.4,4.8,3);
  hjkl->SetParameter(0,50); //200
  hjkl->SetParameter(1,comp4pt4+6*0.0025*comp4pt4);  //comp4pt4+4*0.005*comp4pt4
  hjkl->SetParameter(2,0.0025*comp4pt4); //0.005/2 then /4
  hjkl->SetLineColor(kBlue);
  hjkl->SetLineWidth(2);
  hjkl->Draw("same");*/

  lyn1->SetLineColor(kBlack);
  lyn1->SetLineWidth(2);
  lyn1->Draw("same");
  lyn2->SetLineColor(kGreen);
  lyn2->SetLineWidth(2);
  lyn2->Draw("same");
  




   
  fout->cd();
  fout->Write();
}
