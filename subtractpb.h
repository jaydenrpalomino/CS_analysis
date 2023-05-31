#ifndef SUBTRACTPD_H
#define SUBTRACTPD_H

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
#include "TStyle.h"
#include "TColor.h"
#include "TROOT.h"
#include "TAxis.h"
#include "TMath.h"
#include <math.h>
#include <vector>

#include "normfactor.h"

using namespace std;



//std::vector<Double_t> subtractpb(TH3D* &hprimary_sub_pb, TH3D* &hsecondary_Pb208_sub_pb,Double_t pb_mult_lower,Double_t pb_mult_upper,Double_t ba_low, Double_t ba_high, vector<Double_t> &scaling_array, vector<Double_t> &scaling_arrayE);
void subtractpb(TH3D* &hprimary_sub_pb, TH3D* &hsecondary_Pb208_sub_pb, Double_t pb_mult_lower, Double_t pb_mult_upper, Double_t ba_low, Double_t ba_high, vector<Double_t> &scaling_array, vector<Double_t> &scaling_arrayE);


#endif
