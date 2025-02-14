#ifndef DICEBOXINPUT_H
#define DICEBOXINPUT_H


#include <iostream>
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
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
   
using namespace std;
void diceboxinput(TH2D* &hGammaCalib,std::vector<Double_t> fitrangelow,std::vector<Double_t>fitrangehigh,Int_t source);


#endif
