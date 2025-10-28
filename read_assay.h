#ifndef READ_ASSAY_H
#define READ_ASSAY_H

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


void read_assay(int primary, std::vector<int> secondary);


#endif
