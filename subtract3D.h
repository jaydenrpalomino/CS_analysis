#ifndef SUBTRACT3D_H
#define SUBTRACT3D_H

//C/C++ includes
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
#include "TFile.h"
#include "TLine.h"
#include "TTree.h"
#include "TPad.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TStyle.h"
#include <TSystem.h>
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include <math.h>
#include <vector>
#include <cmath>
#include "TLegend.h"

#include "protonscalers.h"
#include "normfactor.h"
#include "subtractpb.h"

using namespace std;


//void subtract3D(TH3D* &hist3D_primary, std::vector<TH3D*> &hist3D_secondary, int primary, std::vector<int> secondary, std::vector<Double_t> ratios, std::vector<Double_t> normfactors, TH1D* &histofyield,vector<vector<vector<TH1D*>>> &vhprim_yield,TH1D* &histofyield_rebinned,vector<vector<vector<TH1D*>>> &vhprim_yield_rebinned,TH1D* &histofrawprim1D,TH1D* &histofrawprim1D_rebinned, Double_t &kappa, Double_t &kappa_uncertainty, Double_t &numofatoms_C114, Double_t &numofatoms_C114uncertainty,vector<Double_t> &Cd114qvaluewinlow,vector<Double_t> &Cd114qvaluewinhigh,vector<Double_t> &Bariumrangelow,vector<Double_t> &Bariumrangehigh,vector<Int_t> &Multcutlow, vector<Int_t> &Multcuthigh);

void subtract3D(TH3D* &hist3D_primary, vector<TH3D*> &hist3D_secondary, int primary, vector<int> secondary, vector<Double_t> ratios, vector<Double_t> normfactors, TH1D* &histofyield,vector<vector<vector<TH1D*>>> &vhprim_yield,TH1D* &histofrawprim1D,TH1D* &histofyield_rebinned,vector<vector<vector<TH1D*>>> &vhprim_yield_rebinned,TH1D* &histofrawprim1D_rebinned,Double_t &kappa, Double_t &kappa_uncertainty, Double_t &numofatoms_Cd114, Double_t &numofatoms_Cd114uncertainty,vector<Double_t> &Cd114qvaluewinlow,vector<Double_t> &Cd114qvaluewinhigh,vector<Double_t> &Bariumrangelow,vector<Double_t> &Bariumrangehigh,vector<Int_t> &Multcutlow, vector<Int_t> &Multcuthigh);


#endif
