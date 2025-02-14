#ifndef DICEBOXINPUT_H
#define DICEBOXINPUT_H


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
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
#include "TPave.h"
#include "TText.h"
#include "TPaveText.h"
#include "TPaveStats.h"
#include <vector>
   

void diceboxinput();
//void diceboxinput(TH2D* &hGammaCalib,std::vector<Double_t> fitrangelow,std::vector<Double_t>fitrangehigh,Int_t source);


#endif
