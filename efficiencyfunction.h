#ifndef EFFICIENCYFUNCTION_H
#define EFFICIENCYFUNCTION_H


#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <string.h>
#include <stdio.h>
#include "TH1.h"
#include "TF1.h"
#include "TH2.h"
#include "TF2.h"
#include "TH3.h"
#include "TTree.h"
#include "TPad.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
#include "TVectorDfwd.h"


void efficiencyfunction(Double_t &efficiency,  Double_t &effuncertaintylow,  Double_t &effuncertaintyhigh);


#endif
