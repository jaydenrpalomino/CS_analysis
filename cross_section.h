
#ifndef CROSS_SECTION_H
#define CROSS_SECTION_H


#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <string.h>
#include <stdio.h>
#include <cmath>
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
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
#include "TVectorDfwd.h"
#include "TLegend.h"

using namespace std;


//void cross_section(TH1D* &histofyield,, vector<vector<vector<TH1D*>>> &vhprim_yield,TH1D* &histofrawprim1D,TH1D* &histofyield_rebinned,vector<vector<vector<TH1D*>>> &vhprim_yield_rebinned,TH1D* &histofrawprim1D_rebinned,TH1D* &NeutronFluxfinal, TH1D* &NeutronFlux_pereVfinal, TGraphErrors* &tgNeutronFluxfinal,TGraphErrors* &transmissionfactor,Double_t &kappa,Double_t &kappa_uncertainty,Double_t &numofatoms_Cd114,Double_t &numofatoms_Cd114uncertainty,Double_t &efficiency,Double_t &effuncertaintylow, Double_t &effuncertaintyhigh,vector<Double_t> &Cd114qvaluewinlow,vector<Double_t> &Cd114qvaluewinhigh,vector<Double_t> &Bariumrangelow,vector<Double_t> &Bariumrangehigh,vector<Int_t> &Multcutlow, vector<Int_t> &Multcuthigh);

void cross_section(TH1D* &histofyield,vector<vector<vector<TH1D*>>> &vhprim_yield,TH1D* &histofrawprim1D,TH1D* &histofyield_rebinned,vector<vector<vector<TH1D*>>> &vhprim_yield_rebinned,TH1D* &histofrawprim1D_rebinned,TH1D* &NeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal,TGraphErrors* &tgNeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal_rebinned,TH1D* &NeutronFluxfinal_rebinned,TGraphErrors* &transmissionfactor,TGraphErrors* &transmissionfactor_rebinned,Double_t &kappa,Double_t &kappa_uncertainty,Double_t &numofatoms_Cd114,Double_t &numofatoms_Cd114uncertainty,Double_t &efficiency,Double_t &effuncertaintylow, Double_t &effuncertaintyhigh,vector<Double_t> &Cd114qvaluewinlow,vector<Double_t> &Cd114qvaluewinhigh,vector<Double_t> &Bariumrangelow,vector<Double_t> &Bariumrangehigh,vector<Int_t> &Multcutlow, vector<Int_t> &Multcuthigh);


#endif
