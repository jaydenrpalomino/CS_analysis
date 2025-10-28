#ifndef BEAMMONITORS_H
#define BEAMMONITORS_H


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
#include "TStyle.h"
#include "TFile.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include "TLine.h"
#include "TVectorDfwd.h"


void beammonitors(int primary,TH1D* &NeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal,TGraphErrors* &tgNeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal_rebinned,TH1D* &NeutronFluxfinal_rebinned);


#endif
