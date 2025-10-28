#include <iostream>
#include <TSystem.h>
#include "diceboxinput.h"
#include "TMultiGraph.h"
#include "subtractpb.h"

using namespace std;

//linear background function
Double_t linearbkgnd(Double_t *x, Double_t *par) {
  return par[0] + par[1]*x[0];
}

//quadratic background function
Double_t quadraticbkgnd(Double_t *x, Double_t *par) {
  return par[0] + par[1]*x[0] + par[2]*x[0]*x[0];
}

//gaussian Peak function
Double_t gaussianpeak(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*((x[0]-par[1])/par[2])*((x[0]-par[1])/par[2]));
}

//Sum of background and peak function
Double_t fitFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3] + par[4]*x[0];
}

Double_t TwoGFunction(Double_t *x, Double_t *par) {
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2)) + par[3]*exp(-0.5*pow(((x[0]-par[4])/par[5]),2));
}

//noninteger bin
Double_t  valueofx(Double_t halfheight, Double_t maxheight, Double_t centroid,Double_t sigma){
  return (centroid - sigma*pow(-2*log(halfheight/maxheight),0.5));        //negative root
}

//11th order polynomia
//Double_t multivarfit(Double_t *x, Double_t *par){
//Double_t resolutionfitfunc(Double_t *x, Double_t *par){
//return par[0] + par[1]*x[0] + par[2]*x[0]*x[0] + par[3]*x[0]*x[0]*x[0] + par[4]*x[0]*x[0]*x[0]*x[0] + par[5]*x[0]*x[0]*x[0]*x[0]*x[0];
//return (sqrt(exp)/exp);
//return par[0]*(sqrt(exp(par[1]*x[0]))/exp());
//}

//compton_edge
Double_t comptonE(Double_t E){  
  return (2 * E * E)/(2 * E + 0.511);
} 

//linear part of compton edge edge 
Double_t comptonfitt(Double_t *x, Double_t *par){
  //Double_t fitheight;
  //return fitheight;
  return par[0];
}
//gaussian part of compton edge edge 
Double_t gauspk(Double_t *x, Double_t *par){
  return par[0]*exp(-0.5*pow(((x[0]-par[1])/par[2]),2));
}

//Double_t fermifunc(Double_t *x, Double_t Ef){
Double_t fermifunc(Double_t *x, Double_t *par){
  return par[0]*(1/(1 + exp((x[0]-par[1])/par[2])));
  //return par[0]*(1/(1 + exp((x[0]-par[1])/0.4)));
  //return par[0]*(1/(1 + exp((x[0]-par[1])/0.2)));
  //return 1/(1 + exp((x[0]-par[0])/2.59*pow(10,-8))); 
}
//Double_t fermifunc(Double_t *x, Double_t Ef){
Double_t twofermifunc(Double_t *x, Double_t *par){
  //return par[0]*(1/(1 + exp((x[0]-par[1])/par[2]))) + par[3]*(1/(1 + exp((x[0]-par[4])/par[5]))); 
  return par[0]*((1/(1 + exp((x[0]-par[1])/par[2]))) + (1/(1 + exp((x[0]-par[3])/par[4]))));
}


//two fermi functions and two gaussians
Double_t fermigaussfunc(Double_t *x, Double_t *par){
  //par[0]*((1/(1 + exp((x[0]-par[1])/par[2]))) + (1/(1 + exp((x[0]-par[3])/par[4])))) + par[5]*exp(-0.5*pow(((x[0]-par[6])/par[7]),2)) + par[8]*exp(-0.5*pow(((x[0]-par[9])/par[10]),2));
  return par[0]*(1/(1 + exp((x[0]-par[1])/par[2]))) + par[3]*(1/(1 + exp((x[0]-par[4])/par[5]))) +  par[6]*exp(-0.5*pow(((x[0]-par[7])/par[8]),2)) + par[9]*exp(-0.5*pow(((x[0]-par[10])/par[11]),2));
}

//resilution
/*Double_t eneresofunc1(Double_t *x, Double_t *par){
  //return ((1/2.355)*(0.01089*x[0]+par[0]*sqrt(x[0])));
  return ((1/2.355)*(par[0]*x[0]+par[1]*sqrt(x[0])));
}*/

Double_t eneresofunc2(Double_t *x, Double_t *par){
  return (sqrt(par[0] + par[1]*x[0] + par[2]*x[0]*x[0]));
  //return (par[0] + par[1]*sqrt(x[0]) + par[2]*x[0]);
  //return (par[0] + par[1]*sqrt(x[0]));
  //return (sqrt(par[0] + par[1]*x[0]*x[0]));
}

Double_t eneresofunc3(Double_t *x, Double_t *par){
  return (sqrt(par[0] + par[1]*x[0]/1000 + par[2]*x[0]*x[0]/1000000));
}


Double_t eneresofunc4(Double_t *x, Double_t *par){
  //return (0.01089*x[0] + par[0]*sqrt(x[0]));
  return (par[0]*x[0] + par[1]*sqrt(x[0]));
}

//void diceboxinput(TH2D* &hGammaCalib,vector<Double_t> fitrangelow,vector<Double_t>fitrangehigh,Int_t source){
void diceboxinput(){

  gStyle->SetOptTitle(kFALSE);
  gStyle->SetPalette(kSolar);
  gStyle->SetOptFit(11111);
  
  TCanvas *c1 = new TCanvas("hGammaCalib_Na22");
  TCanvas *c1a = new TCanvas();
  TCanvas *c1b = new TCanvas("hGamma_Na22");
  TCanvas *c2 = new TCanvas("hGammaCalib_Cd114");
  TCanvas *c3 = new TCanvas("hGammaCalib_PuBe");
  TCanvas *c4 = new TCanvas();
  TCanvas *c4a = new TCanvas();
  TCanvas *c5 = new TCanvas();
  TCanvas *c5a = new TCanvas();
  //TCanvas *c6 = new TCanvas("resolutions_at_def_energies","resolutions_at different_energies",200,10,700,500);
  //TCanvas *c6 = new TCanvas("resolutions_at_def_energies",);
  TCanvas *c7 = new TCanvas();
  TCanvas *c7a = new TCanvas();
  TCanvas *c8 = new TCanvas();
  TCanvas *c8a = new TCanvas();
  TCanvas *c10 = new TCanvas("detector_resolution_vs_detector_num");
  TCanvas *c11 = new TCanvas("detector_resolution_vs_energy");
  TCanvas *c40 = new TCanvas();
  TCanvas *c41 = new TCanvas();
  TCanvas *c42 = new TCanvas();
  TCanvas *c43 = new TCanvas();
  TCanvas *c44 = new TCanvas("comparing_resolutions","comparing_resolutions");

  //auto c10 = new TCanvas("resolution");
  TCanvas *c12 = new TCanvas();
  TCanvas *c12a = new TCanvas();
  TCanvas *c15 = new TCanvas();
  TCanvas *c16 = new TCanvas();
  TCanvas *c17 = new TCanvas();
  TCanvas *c20 = new TCanvas("detetctor_calibration");
  TCanvas *c21 = new TCanvas("detetctor_calibration2");
  TCanvas *c22 = new TCanvas("TotalEfficiency_LinQuad");
  TCanvas *c30 = new TCanvas("efficiency_linear");
  TCanvas *c31 = new TCanvas("efficiency_quadratic");
  TCanvas *c32 = new TCanvas("Totalefficiency_lin");
  TCanvas *c33 = new TCanvas("Totalefficiency_quad");

  TCanvas *c60 = new TCanvas("hGammaCalib_Na22_withp2");
  TCanvas *c61 = new TCanvas("hGammaCalib_Y88_withp2");
  TCanvas *c62 = new TCanvas("hGammaCalib_PuBe_withp2");

  TCanvas *c70 = new TCanvas();
  TCanvas *c71 = new TCanvas();
  TCanvas *c72 = new TCanvas();
  TCanvas *c73 = new TCanvas();
  TCanvas *c74 = new TCanvas();
  TCanvas *c75 = new TCanvas();

  TCanvas *c80 = new TCanvas();
  TCanvas *c81 = new TCanvas();

  TCanvas *c90 = new TCanvas("hGammaCalibNa22_quadcalib");//for calibration checks
  TCanvas *c91 = new TCanvas("hGammaCalibY88_quadcalib");
  TCanvas *c92 = new TCanvas("hGammaCalibPuBe_quadcalib");
  TCanvas *c93 = new TCanvas();
  TCanvas *c94 = new TCanvas();
  TCanvas *c95 = new TCanvas();
  TCanvas *c96 = new TCanvas();
  TCanvas *c97 = new TCanvas();
  TCanvas *c98 = new TCanvas("Centroids_before_qcalib");
  TCanvas *c99 = new TCanvas("Centroids_after_qcalib");
  TCanvas *c100 = new TCanvas("Centroids_before_and_after_calibration");

  TCanvas *c10000 = new TCanvas();
  
  TGraph *detectorresol_Na22_511keV = new TGraph();  detectorresol_Na22_511keV->SetTitle("Resolution at 511keV of Na22");
  TGraph *detectorresol_Na22_1274keV = new TGraph(); detectorresol_Na22_1274keV->SetTitle("Resolution at 1274keV of Na22");
  TGraph *detectorresol_Y88_898keV = new TGraph();   detectorresol_Y88_898keV->SetTitle("Resolution at 898keV of Y88");
  TGraph *detectorresol_Y88_1836keV = new TGraph();  detectorresol_Y88_1836keV->SetTitle("Resolution at 1836keV of Y88");
  TGraph *detectorresol_PuBe_3900keV = new TGraph();  detectorresol_PuBe_3900keV->SetTitle("Resolution at 3900keV of PuBe");
  TGraph *detectorresol_PuBe_4400keV = new TGraph();  detectorresol_PuBe_4400keV->SetTitle("Resolution at 4400keV of PuBe");
  //TGraph *detector_resolution = new TGraph();  detector_resolution->SetTitle("Resolution vs Energy");
  TGraphErrors *detector_resolution = new TGraphErrors();  detector_resolution->SetTitle("Resolution vs Energy");
  //TGraph *detectorresolution = new TGraph[162];
  TGraphErrors *detectorresolution = new TGraphErrors[162];
  //TGraphErrors *detectorresolutionsig = new TGraphErrors[162];
  TGraphErrors *detectorresolutionsig[162];
  TGraph *detectorresolution2018 = new TGraph[162];       //****
  TGraph *detectorresolution_noerror[162];
  TGraph *detectorresolutionFWHM[162];

  //TGraph *detectorcalibs = new TGraph[162];
  TGraphErrors *detectorcalibs = new TGraphErrors[162];
  //auto detectorcalibs = new TGraphErrors[162];
  TGraphErrors *detectorcalibsq = new TGraphErrors[162];
  TGraphErrors *centroidsl = new TGraphErrors[162];
  TGraphErrors *centroidsq = new TGraphErrors[162];
  TGraphErrors *centroidschannellin = new TGraphErrors[162];
  TGraphErrors *centroidschannelquad = new TGraphErrors[162];
  //TGraphErrors *CentroidCalibration1 = new TGraphErrors();
  //TGraphErrors *CentroidCalibration2 = new TGraphErrors();
  TGraph *CentroidCalibration1 = new TGraph();
  TGraph *CentroidCalibration2 = new TGraph();

  TGraph *TotalCalibration = new TGraph();
  TGraph *TotalCalibrationclone = new TGraph();
  //TGraph *detefflin = new TGraph[162];
  TGraphErrors *detefflin = new TGraphErrors[162];
  //TGraph *deteffquad = new TGraph[162];
  TGraphErrors *deteffquad = new TGraphErrors[162];
  //TGraph *TotalEfficiencylin = new TGraph();
  TGraphErrors *TotalEfficiencylin = new TGraphErrors();
  //TGraph *TotalEfficiencyquad = new TGraph();
  TGraphErrors *TotalEfficiencyquad = new TGraphErrors();

  TGraphErrors *detcalicheck = new TGraphErrors[162];
  TGraphErrors *channellinck = new TGraphErrors[162];
  TGraphErrors *channelquadck = new TGraphErrors[162];

  //TGraphErrors *quadcalib_before = new TGraphErrors[162];
  //TGraphErrors *quadcalib_after = new TGraphErrors[162];
  //TGraphErrors *quadcalib_before = new TGraphErrors();
  //TGraphErrors *quadcalib_after = new TGraphErrors();
  TGraph *quadcalib_before = new TGraph();
  TGraph *quadcalib_before511 = new TGraph();
  TGraph *quadcalib_before1274 = new TGraph();
  TGraph *quadcalib_before898 = new TGraph();
  TGraph *quadcalib_before1836 = new TGraph();
  TGraph *quadcalib_before3900 = new TGraph();
  TGraph *quadcalib_before4400 = new TGraph();
  TGraph *quadcalib_before511clone = new TGraph(); 
  TGraph *quadcalib_before1274clone = new TGraph();
  TGraph *quadcalib_before898clone = new TGraph(); 
  TGraph *quadcalib_before1836clone = new TGraph();
  TGraph *quadcalib_before3900clone = new TGraph();
  TGraph *quadcalib_before4400clone = new TGraph();

  TGraph *quadcalib_after = new TGraph();
  TGraph *quadcalib_after511 = new TGraph();
  TGraph *quadcalib_after1274 = new TGraph();
  TGraph *quadcalib_after898 = new TGraph();
  TGraph *quadcalib_after1836 = new TGraph();
  TGraph *quadcalib_after3900 = new TGraph();
  TGraph *quadcalib_after4400 = new TGraph();
  
  Double_t bincontentt = 0.0,bincontentt2 = 0.0,bincenter,hardware_threshold = 0.0, binlowedge,bincenter2,hardware_threshold2, binlowedge2; 
  Double_t centroid,centroid1,centroid2,sigma,sigma1,sigma2,FWHM,FWHM1,FWHM2,resolution,resolution39,resolution44,maxheight,fitheight,halfheight,halfhcenter; 
  Double_t resolutionerr,resolutionerr39,resolutionerr44;
  vector<Double_t> resolutions_Na22_511keV,resolutions_Na22_1274keV,resolutions_Y88_898keV,resolutions_Y88_1836keV,resolutions_PuBe_3900keV,resolutions_PuBe_4400keV;
  vector<Double_t> resolutions_Na22_511keVerr,resolutions_Na22_1274keVerr,resolutions_Y88_898keVerr,resolutions_Y88_1836keVerr,resolutions_PuBe_3900keVerr,resolutions_PuBe_4400keVerr;
  vector<Double_t> resNa22_511keV,resNa22_1274keV,resY88_898keV,resY88_1836keV,resPuBe_3900keV,resPuBe_4400keV;
  vector<Double_t> resNa22_511keVErr,resNa22_1274keVErr,resY88_898keVErr,resY88_1836keVErr,resPuBe_3900keVErr,resPuBe_4400keVErr;

  TH1D *hResolution,*hResolution_clone;
  vector<TCanvas*> detthresholdfits,Na22_511keVfits, Na22_1274keVfits, Y88_898keVfits, Y88_1836keVfits, PuBe_fits,calibvector,calibvectorclone,calibcentroidv,lineff,quadeff,detresolution,detresolutionsig,reso2018plot,detresolutionFWHM;
  vector<TCanvas*> calicheck511,calicheck1274,calicheck898,calicheck1836,calicheckPuBe,checkofp2calib;

  vector<TCanvas*> Na22_511keV_channels,Na22_1274keV_channels,Y88_898keV_channels,Y88_1836keV_channels,PuBe_channels,calibcentroidchannel,calibchannelhighE;
  vector<TCanvas*> Na22_511quadcalib, Na22_1274quadcalib,Y88_898quadcalib,Y88_1836quadcalib,PuBequadcalib;
  //vector<TCanvas*> quadraticcalibbefore,quadraticcalibafter;

  vector<Double_t> LitEnergies = {511.0,1274.537,898.036,1836.052,3928.82,4439.82}; //{511.006,1274.537,898.036,1836.052,3900,4400};
  vector<Double_t> LitEnergiesErr = {0.0,0.003,0.004,0.013,0.0,0.21};               // 3900 keV uncertainty is assumed
  Double_t LitEnergiesarray[6] = {511.0,1274.537,898.036,1836.052,3900,4400};
  Double_t LitEnergiesErrarray[6] = {0.0,0.003,0.004,0.013,0.21,0.21};

  vector<Int_t> centroid_511,centerr_511,centroid_1274,centerr_1274,centroid_898,centerr_898,centroid_1836,centerr_1836,centroid_3900,centerr_3900,centroid_4400,centerr_4400;
  Double_t centerr511,centerr1274,centerr898,centerr1836,centerr3900,centerr4400,sigmaerr,sigmaerr39,sigmaerr44;
  vector<Double_t> e511,e511er,e1274,e1274er,e898,e898er,e1836,e1836er,e3900,e3900er,e4400,e4400er;

  vector<Double_t> centroid_511channel,centroid_511channelerr,centroid_1274channel,centroid_1274channelerr,centroid_898channel,centroid_898channelerr,centroid_1836channel,centroid_1836channelerr,centroid_3900channel,centroid_3900channelerr,centroid_4400channel,centroid_4400channelerr;

  vector<Double_t> linfitp0, linfitp1, quadfitp0, quadfitp1, quadfitp2,linfitp0err,linfitp1err,quadfitp0err,quadfitp1err,quadfitp2err;
  Double_t cent511[162],centerror511[162],cent1274[162],centerror1274[162],cent898[162],centerror898[162],cent1836[162],centerror1836[162],cent3900[162],centerror3900[162],cent4400[162],centerror4400[162]; 
  //quadritic fit vectors not behaving well
  Double_t deteff511,deteff1274,deteff898,deteff1836,deteff3900,deteff4400,deteff511err,deteff1274err,deteff898err,deteff1836err,deteff3900err,deteff4400err;
  vector<Double_t> efflin511,effquad511,efflin1274,effquad1274,efflin898,effquad898,efflin1836,effquad1836,efflin3900,effquad3900,efflin4400,effquad4400;
  vector<Double_t> efflin511err,effquad511err,efflin1274err,effquad1274err,efflin898err,effquad898err,efflin1836err,effquad1836err,efflin3900err,effquad3900err,efflin4400err,effquad4400err; 
  vector<Double_t> quadcentfitp0,quadcentfitp0err,quadcentfitp1,quadcentfitp1err,quadcentfitp2,quadcentfitp2err;

  vector<Double_t> linchannelfitp0,linchannelfitp0err,linchannelfitp1,linchannelfitp1err,quadchannelfitp0,quadchannelfitp0err,quadchannelfitp1,quadchannelfitp1err,quadchannelfitp2,quadchannelfitp2err;
  vector<Double_t> channelcntroids,channnelcentroider,channelp0,channelp1,channelp2;

  vector<Double_t> centroid511bfquad,centroid1274bfquad,centroid898bfquad,centroid1836bfquad,centroid3900bfquad,centroid4400bfquad;
  vector<Double_t> centroid511quad,centroid511quader,centroid1274quad,centroid1274quader,centroid898quad,centroid898quader,centroid1836quad,centroid1836quader,centroid3900quad,centroid3900quader,centroid4400quad,centroid4400quader;//for calibration check
  vector<Double_t> centroid4400bfquadr,centroid4400afquadr;

  TH3D *hEn_Ecl_M,*hEn_Ecl_M2,*hEn_Ecl_M3,*hEn_Ecl_M420;
  TH2D *hGammaCalib_Na22,*hGammaCalib2_Na22,*hGammaCalib_Cd114,*hGammaCalib2_Cd114,*hGammaCalib_PuBe,*hGammaCalib_Ba133,*hGammaCalib_Y88;
  TH2D *hEcl_En,*hEcl_En2,*hEcl_En3,*hEcl_En420;
  TH1D *hdetthreshold_Na22,*hdetthreshold2_Na22,hdetthreshold_Cd114,*hdetthreshold2_Cd114;
  
  TH2D *hGammaCalib_Na22_calibrated,*hGammaCalib_Y88_calibrated,*hGammaCalib_PuBe_calibrated;
  vector<Double_t> centcheck511,centerrcheck511,centcheck1274,centerrcheck1274,centcheck898,centerrcheck898,centcheck1836,centerrcheck1836,centcheck3900,centerrcheck3900,centcheck4400,centerrcheck4400;

  TH2D *hGamma_Na22,*hGamma_Y88,*hGamma_PuBe;
  TH2D *hGammaCalibNa22_quadcalib,*hGammaCalibY88_quadcalib,*hGammaCalibPuBe_quadcalib; //check quad calib

  vector<TH3D*> Cd114_En_Ecl_Mcl,Cd114_En_Ecl_Mult2,Cd114_En_Ecl_Mult3,Cd114_En_Ecl_Mult420; 
  vector<TH2D*> Cd114_Ecl_En,Cd114_Ecl_En2,Cd114_Ecl_En3,Cd114_Ecl_En420;
  vector<TH3D*> Cd113_En_Ecl_Mcl,Cd113_En_Ecl_Mult2,Cd113_En_Ecl_Mult3,Cd113_En_Ecl_Mult420; 
  vector<TH2D*> Cd113_Ecl_En,Cd113_Ecl_En2,Cd113_Ecl_En3,Cd113_Ecl_En420;
  vector<TH3D*> Cd112_En_Ecl_Mcl,Cd112_En_Ecl_Mult2,Cd112_En_Ecl_Mult3,Cd112_En_Ecl_Mult420; 
  vector<TH2D*> Cd112_Ecl_En,Cd112_Ecl_En2,Cd112_Ecl_En3,Cd112_Ecl_En420;
  vector<TH1D*> Cd114_ng_all,Cd114_ng_mult2,Cd114_ng_mult3,Cd114_ng_mult420,Cd113_ng,Cd112_ng;

  vector<Double_t> Cd114lowbound = {54.80,113.459,210.075,388.70}; //55.89
  vector<Double_t> Cd114upbound = {57.41,122.681,236.605,395.01}; //56.91
  vector<Double_t> Cd113lowbound = {62.2858,104.339,142.36,157.91,192.06,214.41,260.31,268.59};
  vector<Double_t> Cd113upbound = {64.8002,111.936,143.69,159.45,193.55,215.93,261.76,270.04};
  vector<Double_t> Cd112lowbound = {59.1296,77.063,225.04};
  vector<Double_t> Cd112upbound = {75.2358,91.6039,78,227.47};
  vector<Int_t> Cd114histEn = {56,120,226,391};
  vector<Int_t> Cd113histEn = {63,108,143,158,192,215,261,269};
  vector<Int_t> Cd112histEn = {66,83,226};
  vector<Int_t> Cd114lowbins, Cd114upbins,Cd113lowbins,Cd113upbins,Cd112lowbins, Cd112upbins; 

  //output file
  //TFile *fout = new TFile("/data/lansce/7862-A/analysis/yields/dicebox.root","RECREATE");
  TFile *fout = new TFile("/data/lansce/analysis/yields/dicebox_neww2.root","RECREATE");

  //Na22 input file with both Energy_Threshold and HAVE_Threshold set to zero and gamma gate set at 0.01MeV
  //TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Na22_107980_107982__108563_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f1 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_22Na_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f1 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_2020_22Na_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f1 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_beforeqc.root");
  //TFile *f1 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_beforeqcalib.root");                          //2018 before calib
  //TFile *f1 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_singlefitnewest_11242021.root");   //2018 after calib
  //TFile *f1 = new TFile("/data/lansce/analysis/summed_files/Sum_All_Na22_10ns_Calibrated_singlefitnewest_11242021.root");      //for first qcalib resolution***
  //TFile *f1 = new TFile("/data/lansce/analysis/summed_files/Sum_22Na_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  //TFile *f1 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_bf_qcalibration_2019.root");  //2019
  //TFile *f1 = new TFile("/data/lansce/analysis/summed_files/Sum_22Na_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06102022.root");       //no quad calib
  TFile *f1 = new TFile("/data/lansce/analysis/summed_files/Sum_22Na_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_07222022.root");       //no quad calib, new 3d hist

  //PuBe input file with Energy_Threshold = 0.15 and HAVE_Threshold
  //TFile *f3 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_PuBe_107973_107975_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f3 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_PuBe_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f3 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_2020_PuBe_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f3 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_beforeqc.root");
  //TFile *f3 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_beforeqcalib.root");   //2018
  //TFile *f3 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_singlefitnewest_11242021.root");     //2018 after calib
  //TFile *f3 = new TFile("/data/lansce/analysis/summed_files/Sum_All_PuBe_10ns_Calibrated_singlefitnewest_11242021.root");      //for first qcalib resolution***
  //TFile *f3 = new TFile("/data/lansce/analysis/summed_files/Sum_PuBe_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  //TFile *f3 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_bf_qcalibration_2019.root");   //2019
  //TFile *f3 = new TFile("/data/lansce/analysis/summed_files/Sum_PuBe_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06102022.root");        //no quad calib
  TFile *f3 = new TFile("/data/lansce/analysis/summed_files/Sum_PuBe_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_07222022.root");        //no quad calib, new 3d hist

  //Y88
  //TFile *f8 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum2020_Stage1_Histograms_Y88_107969_107972_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f8 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_88Y_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f8 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_2020_88Y_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f8 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_beforeqc.root");
  //TFile *f8 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_beforeqcalib.root");  //2018
  //TFile *f8 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_singlefitnewest_11242021.root");     //2018 after calib
  //TFile *f8 = new TFile("/data/lansce/analysis/summed_files/Sum_All_Y88_10ns_Calibrated_singlefitnewest_11242021.root");       //for first qcalib resolution***
  //TFile *f8 = new TFile("/data/lansce/analysis/summed_files/Sum_88Y_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  //TFile *f8 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_bf_qcalibration_2019.root");  //2019
  //TFile *f8 = new TFile("/data/lansce/analysis/summed_files/Sum_88Y_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06102022.root");         //no quad calib
  TFile *f8 = new TFile("/data/lansce/analysis/summed_files/Sum_88Y_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_07222022.root");         //no quad calib, new 3d hist

  //Cd114 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  //TFile *f4 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT.root"); 
  //TFile *f4 = new TFile("/data/lansce/analysis/stage1_root/Sum_All_2020_114Cd_10ns_CW_0ns_CBT_0ns_DEBT.root"); 
  //TFile *f4 = new TFile("/data/lansce/analysis/stage1_root/Sum_114Cd_all_2018.root");                                   //only 2018 data for now
  //TFile *f4 = new TFile("/data/lansce/analysis/summed_files/Sum_114Cd_all_2018.root");
  //TFile *f4 = new TFile("/data/lansce/analysis/summed_files/Sum_114Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  TFile *f4 = new TFile("/data/lansce/analysis/summed_files/Sum_114Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06022022.root");    //2018 no quad calib***

  //Cd113 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  //TFile *f5 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_113Cd_10ns_CW_0ns_CBT_0ns_DEBT.root"); 
  //TFile *f5 = new TFile("/data/lansce/analysis/stage1_root/Sum_113Cd_all_2018.root");                                   //only 2018 data for now
  //TFile *f5 = new TFile("/data/lansce/analysis/summed_files/Sum_113Cd_all_2018.root");
  //TFile *f5 = new TFile("/data/lansce/analysis/summed_files/Sum_113Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  TFile *f5 = new TFile("/data/lansce/analysis/summed_files/Sum_113Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06022022.root");   //2018 no quad calib***

  //Cd112 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  //TFile *f6 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_112Cd_10ns_CW_0ns_CBT_0ns_DEBT.root"); 
  //TFile *f6 = new TFile("/data/lansce/analysis/stage1_root/Sum_112Cd_all_2018.root");                                   //only 2018 data for now
  //TFile *f6 = new TFile("/data/lansce/analysis/summed_files/Sum_112Cd_all_2018.root"); 
  //TFile *f6 = new TFile("/data/lansce/analysis/summed_files/Sum_112Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  TFile *f6 = new TFile("/data/lansce/analysis/summed_files/Sum_112Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06022022.root");   //2018 no quad calib***

  //Cd111 input file
  //TFile *file_Cd111 = new TFile("/data/lansce/analysis/stage1_root/Sum_111Cd_all_2019.root");                           //only 2019 data for now
  TFile *file_Cd111 = new TFile("/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root");

  //Cd110 input file
  //TFile *file_Cd110 = new TFile("/data/lansce/analysis/stage1_root/Sum_110Cd_all_2019.root");                           //only 2019 data for now
  TFile *file_Cd110 = new TFile("/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root");

  //Pb208 input file with Energy_Threshold = 0.15 and HAVE_Threshold = 1 
  //TFile *f9 = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_208Pb_10ns_CW_0ns_CBT_0ns_DEBT.root");
  //TFile *f9 = new TFile("/data/lansce/analysis/stage1_root/Sum_208Pb_all_2018.root");                                   //only 2018 data for now
  //TFile *f9 = new TFile("/data/lansce/analysis/summed_files/Sum_208Pb_all_2018.root"); 
  //TFile *f9 = new TFile("/data/lansce/analysis/summed_files/Sum_208Pb_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_05032022.root");
  TFile *f9 = new TFile("/data/lansce/analysis/summed_files/Sum_208Pb_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_diceinput_06022022.root");   //2018 no quad calib***

  //calibrated files
  /*TFile *Na22_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_Na22_10ns_Calibrated.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_Y88_10ns_Calibrated.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_PuBe_10ns_Calibrated.root");
    TFile *Na22_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_Na22_10ns_CW_0ns_CBT_0ns_DEBT_Calibrated_new.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_88Y_10ns_CW_0ns_CBT_0ns_DEBT_Calibrated_new.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_PuBe_10ns_CW_0ns_CBT_0ns_DEBT_Calibrated_new.root");*/
  /*TFile *Na22_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_Na22_10ns_Calibrated_newnew.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_Y88_10ns_Calibrated_newnew.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/7862-A/analysis/stage1_root/Sum_All_2020_PuBe_10ns_Calibrated_newnew.root");
    TFile *Na22_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_singlefit.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_singlefit.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_singlefit.root");
    TFile *Na22_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_singlefitnew.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_singlefitnew.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_singlefitnew.root");
    TFile *Na22_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_singlefitnewest.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_singlefitnewest.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_singlefitnewest.root");
    TFile *Na22_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_singlefitnewest_11232021.root");
    TFile *Y88_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_singlefitnewest_11232021.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_singlefitnewest_11242021.root");   
    TFile *Na22_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_Calibrated_singlefitnewest_11242021.root");   //2018
    TFile *Y88_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_Calibrated_singlefitnewest_11242021.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_Calibrated_singlefitnewest_11242021.root");
    TFile *Na22_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Na22_10ns_qcali_2019.root");   //2019
    TFile *Y88_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_Y88_10ns_qcali_2019.root");
    TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/stage1_root/Sum_All_PuBe_10ns_qcali_2019.root");*/

  TFile *Na22_calibrated = new TFile("/data/lansce/analysis/summed_files/Sum_All_Na22_10ns_qcali_2019.root");   //2019
  TFile *Y88_calibrated = new TFile("/data/lansce/analysis/summed_files/Sum_All_Y88_10ns_qcali_2019.root");
  TFile *PuBe_calibrated = new TFile("/data/lansce/analysis/summed_files/Sum_All_PuBe_10ns_qcali_2019.root");

  //read in calib_ideal txt file
  Int_t detectornum[162];
  Double_t slowoffset[162],slowslope[162],slowquad[162],fastoffset[162],fastslope[162];
  ifstream infile;
  infile.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/calib_ideal_2018.dat");
  for(Int_t i = 0; i < 162; i++){
    infile >> detectornum[i] >> slowoffset[i] >> slowslope[i] >> slowquad[i] >> fastoffset[i] >> fastslope[i];
  }

  //output p2 in a text file
  ofstream output_file, output_file2,output_file2b,output_file3,output_file3b,output_file2c,calibideal_tutu,output_file4,output_file5,output_file6,outputfile7;
  //output_file.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/parameter_p2_channels.txt",ofstream::out);
  //output_file2.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/parameter_p2_centroids.txt",ofstream::out);
  output_file2b.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/parameter_p2_channelfits_w3900MeV.txt",ofstream::out); //channel fit params(3900 MeV peak included)
  output_file2c.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/parameter_p2_channelfits_no3900MeV.txt",ofstream::out); //channel fit params (no 3900 MeV peak)
  calibideal_tutu.open("/home/kta38/lansce/CJP/DANCE_Analysis_2020/calibideal_tutu2020.txt",ofstream::out);
  //output_file3.open("/data/lansce/7862-A/analysis/yields/detector_hardware_thresholds.txt",ofstream::out);
  output_file3.open("/data/lansce/analysis/yields/detector_hardware_thresholds.txt",ofstream::out);
  output_file3b.open("/data/lansce/analysis/yields/detector_hardware_thresholds_sigma.txt",ofstream::out);
  output_file4.open("/data/lansce/analysis/yields/resolution_percent_parameters.txt",ofstream::out);
  output_file5.open("/data/lansce/analysis/yields/resolution_sig_parameters.txt",ofstream::out);
  output_file6.open("/data/lansce/analysis/yields/resolution_sig_parameters_noerror.txt",ofstream::out);
  outputfile7.open("/data/lansce/analysis/yields/resolution_FWHM_parameters_noerror.txt",ofstream::out);

  //******************for detector threshold, get hGammaCalib histogram for Na22 
  hGammaCalib_Na22 = (TH2D*)f1->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Na22->SetTitle("hGammaCalib_Na22");
  c1->cd();
  hGammaCalib_Na22->Draw("colz");
  hGammaCalib2_Na22 = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  
  hGamma_Na22 = (TH2D*)f1->Get("ISlow_ID_gamma");
  c1b->cd();
  hGamma_Na22->Draw("colz");

  hGammaCalib_Y88 = (TH2D*)f8->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_Y88->SetTitle("hGammaCalib_Y88");
  hGamma_Y88 = (TH2D*)f8->Get("ISlow_ID_gamma");

  hGammaCalib_PuBe = (TH2D*)f3->Get("ESlow_ID_gammaNoPU");
  hGammaCalib_PuBe->SetTitle("hGammaCalib_PuBe");
  c3->cd();
  hGammaCalib_PuBe->Draw("colz");
  //hGammaCalib2_PuBe = (TH2D*)hGammaCalib_Na22->Clone("hGammaCalib2_Na22");
  hGamma_PuBe = (TH2D*)f3->Get("ISlow_ID_gamma");

  hGammaCalibNa22_quadcalib = (TH2D*)Na22_calibrated->Get("ESlow_ID_gammaNoPU");
  c90->cd();
  hGammaCalibNa22_quadcalib->Draw("colz");

  hGammaCalibY88_quadcalib = (TH2D*)Y88_calibrated->Get("ESlow_ID_gammaNoPU");
  c91->cd();
  hGammaCalibY88_quadcalib->Draw("colz");

  hGammaCalibPuBe_quadcalib = (TH2D*)PuBe_calibrated->Get("ESlow_ID_gammaNoPU");
  c92->cd();
  hGammaCalibPuBe_quadcalib->Draw("colz");
  
  for(Int_t i = 0; i < hGammaCalib2_Na22->GetNbinsY(); i++){
    c1a = new TCanvas(Form("HW_Thresholdfits_%d",i));
    c4 = new TCanvas(Form("Na22_511keV_%d",i));
    c4a = new TCanvas(Form("Na22_511keV_channel_%d",i));
    c5 = new TCanvas(Form("Na22_1274keV_%d",i));
    c5a = new TCanvas(Form("Na22_1274keV_channel_%d",i));
    c7 = new TCanvas(Form("Y88_898keV_%d",i));
    c7a = new TCanvas(Form("Y88_898keV_channel_%d",i));
    c8 = new TCanvas(Form("Y88_1836keV_%d",i));
    c8a = new TCanvas(Form("Y88_1836keV_channel_%d",i));
    c12 = new TCanvas(Form("PuBe_%d",i));
    c12a = new TCanvas(Form("PuBe_channel_%d",i));
    c15 = new TCanvas(Form("dcalibs_%d",i));
    c16 = new TCanvas(Form("dcalibsclone_%d",i));
    c17 = new TCanvas(Form("dcalibrationscent_%d",i));
    c30 = new TCanvas(Form("efflin_%d",i));
    c31 = new TCanvas(Form("effquad_%d",i));
    c40 = new TCanvas(Form("det_%d_resolution_percent_vs_energy",i));
    c41 = new TCanvas(Form("det_%d_resolution_sigma_vs_energy",i));
    c42 = new TCanvas(Form("det_%d_resolution_2018",i));
    c43 = new TCanvas(Form("det_%d_resolution_FWHM",i));

    c70 = new TCanvas(Form("cali511_%d",i));
    c71 = new TCanvas(Form("cali1274_%d",i));
    c72 = new TCanvas(Form("cali898_%d",i));
    c73 = new TCanvas(Form("cali1836_%d",i));
    c74 = new TCanvas(Form("caliPuBe_%d",i));
    c75 = new TCanvas(Form("p2calibcheck_%d",i));

    c80 = new TCanvas(Form("calib_channel_%d_bpf",i)); //bpf means in this case both PuBe peaks were fitted but only 4400 keV was plotted 
    c81 = new TCanvas(Form("channelcalib_%d",i));

    c93 = new TCanvas(Form("Na22_511keV_calibrated_%d",i));
    c94 = new TCanvas(Form("Na22_1274keV_calibrated_%d",i));
    c95 = new TCanvas(Form("Y88_898keV_calibrated_%d",i));
    c96 = new TCanvas(Form("Y88_1836keV_calibrated_%d",i));
    c97 = new TCanvas(Form("PuBe_calibrated_%d",i));
    //c98 = new TCanvas(Form("Centroids_before_calib_%d",i));
    //c99 = new TCanvas(Form("Centroids_after_calib_%d",i));
    
    detthresholdfits.push_back(c1a);
    Na22_511keVfits.push_back(c4);
    Na22_511keV_channels.push_back(c4a);
    Na22_1274keVfits.push_back(c5);
    Na22_1274keV_channels.push_back(c5a);
    Y88_898keVfits.push_back(c7);
    Y88_898keV_channels.push_back(c7a);
    Y88_1836keVfits.push_back(c8);
    Y88_1836keV_channels.push_back(c8a);
    PuBe_fits.push_back(c12);
    PuBe_channels.push_back(c12a);
    calibvector.push_back(c15);
    calibvectorclone.push_back(c16);
    calibcentroidv.push_back(c17);
    lineff.push_back(c30);
    quadeff.push_back(c31);
    detresolution.push_back(c40);
    detresolutionsig.push_back(c41);
    reso2018plot.push_back(c42);
    detresolutionFWHM.push_back(c43);

    calicheck511.push_back(c70);
    calicheck1274.push_back(c71);
    calicheck898.push_back(c72);
    calicheck1836.push_back(c73);
    calicheckPuBe.push_back(c74);

    checkofp2calib.push_back(c75);
    calibcentroidchannel.push_back(c80);
    calibchannelhighE.push_back(c81);

    Na22_511quadcalib.push_back(c93);
    Na22_1274quadcalib.push_back(c94);
    Y88_898quadcalib.push_back(c95);
    Y88_1836quadcalib.push_back(c96);
    PuBequadcalib.push_back(c97);
    //quadraticcalibbefore.push_back(c98);
    //quadraticcalibafter.push_back(c99);
  }

  for(Int_t i = 1; i < (hGammaCalib2_Na22->GetNbinsY()+1); i++){
    detthresholdfits[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin;
    
    fitrangelow = 0.0; 
    fitrangehigh = 0.38; //changed from 0.31 to 0.32 now .35
    hdetthreshold2_Na22 = hGammaCalib2_Na22->ProjectionX(Form("threshold_%d",i),i,i);
    TAxis *EsumAxis = hGammaCalib2_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 

    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hdetthreshold2_Na22->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hdetthreshold2_Na22->GetXaxis()->GetBinCenter(binmax);
      }
    }
    Double_t cal_comp = comptonE(0.511);   
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,11000);
    
    //fit bkgd and peak
    TF1 *linfit = new TF1("linfit",linearbkgnd,0.75,0.90,2);  //linear fit for bkgrnd //.75 .90 (0.388,0.409)
    //linfit->SetParameters(3887.03,-1747.65);
    hdetthreshold2_Na22->Fit(linfit,"MRQ");
    Double_t bkgdcal = linfit->Eval(binmaxcenter);
    
    TF1 *hwthreshfit = new TF1("hwthreshfit","gaus",0.0,0.19); // from 0.02 to 0.32, 0.40 was using 0.20
    hwthreshfit->SetParameters(maxbincontent-bkgdcal,binmaxcenter,0.124326); //amp 9060, mean  0.2999 or 0.17, sigma 0.124326
    /*if(i > 158 && i < 160){
    //cout << "********* " << (i-1) << ", max = " << maxbincontent << ", bknd = " << bkgdcal << " bincentmax = " << binmaxcenter << endl;
    hwthreshfit->FixParameter(0,10394.80);
    hwthreshfit->FixParameter(1,0.216605);
    hwthreshfit->FixParameter(2,0.0769078);
    hdetthreshold2_Na22->Fit(hwthreshfit,"MRQ");
    }else{
    hdetthreshold2_Na22->Fit(hwthreshfit,"MRQ");
    }*/
    hdetthreshold2_Na22->Fit(hwthreshfit,"MRQ");
    hdetthreshold2_Na22->GetXaxis()->SetRangeUser(0,0.90);
    hdetthreshold2_Na22->Draw();
    //lyn1->SetLineColor(kBlack);
    //lyn1->SetLineWidth(2);
    //lyn1->Draw("same");
 
    if(i > 158 && i < 160){
      hwthreshfit->FixParameter(0,8438.91); //9438.91  7038.91  0.194328
      hwthreshfit->FixParameter(1,0.28813); //0.197635    0.30813
      hwthreshfit->FixParameter(2,0.113098);  //0.1159098
      //hdetthreshold2_Na22->Fit(hwthreshfit,"MRQ");
    }

    fitheight = hwthreshfit->GetParameter(0);
    centroid = hwthreshfit->GetParameter(1);
    sigma = hwthreshfit->GetParameter(2); 
    halfheight = maxbincontent/2.0;

    hardware_threshold = valueofx(halfheight,fitheight,centroid,sigma);
    //cout << "For detector " << i << ", centroid = " << centroid << ", fitheight = " << fitheight << ", halfheight = " << halfheight << ", sigma = " << sigma << ", Hardware Threshold = " << hardware_threshold  << ", maxbincontent = " << maxbincontent << ", bkgnd = " << bkgdcal << ", maxbincontent - bkgnd = " << maxbincontent - bkgdcal << endl;
    cout<<"det " <<(i-1)<< ", centroid = "<<centroid<<", fitheight = "<<fitheight<<", halfheight = "<<halfheight<<", sigma = "<<sigma<<", thres = "<<hardware_threshold<<endl;
    TLine *lyn2 = new TLine(hardware_threshold,0.0,hardware_threshold,11000);
    lyn2->SetLineColor(kGreen);
    lyn2->SetLineWidth(2);
    lyn2->Draw("same");

    //check fit
    TF1 *checkfit = new TF1("checkfit","gaus",0.08,0.50); 
    checkfit->SetParameters(fitheight,centroid,sigma);
    checkfit->SetLineColor(kBlack);
    checkfit->SetLineWidth(2);
    checkfit->Draw("same");

    output_file3 << (i-1) << "\t" << hardware_threshold  << endl; 
    output_file3b << (i-1) << "\t" << hardware_threshold  << "    " << sigma << endl;  //write hardware thresholds to file
    //output_file << i << "\t" << quadfitp2[i]  << endl;  //write p2 values to file
  }  

  //*******************resolution  and calibration **********************************
  //Na22 511keV
  for(Int_t i = 1; i < (hGammaCalib2_Na22->GetNbinsY()+1); i++){
    Na22_511keVfits[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 0.3; 
    fitrangehigh = 0.7;
    
    hResolution = hGammaCalib2_Na22->ProjectionX(Form("detector_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib2_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   //0.3
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); //0.7
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    //compton
    /*comp_edge->Reset();
      for(Int_t k = 0; k < hResolution->GetNbinsX(); k++){
      compbincont = hResolution->GetBinContent(k);
      compbincent = hResolution->GetXaxis()->GetBinCenter(k);
      cal_comp = comptonE(compbincont);   //
      comp_edge->SetBinContent(k,cal_comp);
      }*/
    Double_t cal_comp = comptonE(0.511);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,11000);

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    //linfit->SetLineColor(kBlue);
    //linfit->Draw("same");
    //comp_edge->SetLineColor(kBlack);
    //comp_edge->Draw("same");
    //lyn1->SetLineColor(kBlack);
    //lyn1->SetLineWidth(2);
    //lyn1->Draw("same");

    //calculating resolution
    centroid = fitFunc->GetParameter(1);
    centerr511 = fitFunc->GetParError(1);
    sigma = fitFunc->GetParameter(2);
    sigmaerr = fitFunc->GetParError(2);
    FWHM = sigma * 2.35;
    //cout << "At 511keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){
      centroid = -0.511; //just to avoid a blow up at 0, 77 and 87
    }
    resolution = FWHM/centroid;
    resolutions_Na22_511keV.push_back(resolution);
    resolutions_Na22_511keVerr.push_back(resolutionerr = (sigmaerr * 2.35)/centroid);

    resNa22_511keV.push_back(sigma);
    resNa22_511keVErr.push_back(sigmaerr);
    //cout << "detector " << i << ", sigma = " << sigma << ", sigma error = " << centerr511  << ", resolution_511 = " << resolution << ", reso_err = " << resolutionerr << endl;
    //centroid_511.push_back(centroid);
    //centerr_511.push_back(centerr511 = fitFunc->GetParError(1));
    //numofdet.push_back(i);
    centroid511bfquad.push_back(centroid);
  
    e511.push_back(1000*centroid);
    e511er.push_back(1000*fitFunc->GetParError(1));
    centroid_511.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_511.push_back(centroiderrbin = EsumAxis->FindBin(centerr511));
    cent511[i] = centroid;
    centerror511[i] =  centerr511;
  }

  //Na22 1274keV
  for(Int_t i = 1; i < (hGammaCalib2_Na22->GetNbinsY()+1); i++){
    Na22_1274keVfits[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 1.08; 
    fitrangehigh = 1.5;

    hResolution = hGammaCalib2_Na22->ProjectionX(Form("detector_%d_1274keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib2_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    //compton
    Double_t cal_comp = comptonE(1.27454);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,3500);
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.0703165);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    /*linfit->SetLineColor(kBlue);
      linfit->Draw("same");
      lyn1->SetLineColor(kBlack);
      lyn1->SetLineWidth(2);
      lyn1->Draw("same");*/
    
    centroid = fitFunc->GetParameter(1);
    centerr1274 = fitFunc->GetParError(1);
    sigma = fitFunc->GetParameter(2);
    sigmaerr = fitFunc->GetParError(2);
    FWHM = sigma * 2.35;
    //cout << "At 1274keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.27454;
    }
    resolution = FWHM/centroid;
    resolutions_Na22_1274keV.push_back(resolution);
    resolutions_Na22_1274keVerr.push_back(resolutionerr = (sigmaerr * 2.35)/centroid);

    resNa22_1274keV.push_back(sigma);
    resNa22_1274keVErr.push_back(sigmaerr);

    //centroid_1274.push_back(centroid);
    //centerr_1274.push_back(centerr1274 = fitFunc->GetParError(1));
    centroid1274bfquad.push_back(centroid);

    e1274.push_back(1000*centroid);
    e1274er.push_back(1000*fitFunc->GetParError(1));
    centroid_1274.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1274.push_back(centroiderrbin = EsumAxis->FindBin(centerr1274));
    cent1274[i] = centroid;
    centerror1274[i] =  centerr1274;
  }

  //Na22 511keV (in channel numbers)
  for(Int_t i = 1; i < (hGamma_Na22->GetNbinsY()+1); i++){
    Na22_511keV_channels[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 1200; 
    fitrangehigh = 2200;

    hResolution = hGamma_Na22->ProjectionX(Form("detchannel_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGamma_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    //linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr511 = fitFunc->GetParError(1);
    //cout << "At 511keV: centroid for det " << i << " = " << centroid << endl;
    if(centroid == 0){
      centroid = -1801.37; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_511channel.push_back(centroid);
    centroid_511channelerr.push_back(centerr511);
    //cout << "centroid 511 = " << centroid << ", error = " << centerr511 << endl; 
  }
  //Na22 1274keV (in channel numbers)
  for(Int_t i = 1; i < (hGamma_Na22->GetNbinsY()+1); i++){
    Na22_1274keV_channels[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 4000; 
    fitrangehigh = 5000;

    hResolution = hGamma_Na22->ProjectionX(Form("detchannel_%d_1274keV",i),i,i);
    TAxis *EsumAxis = hGamma_Na22->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    //linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr1274 = fitFunc->GetParError(1);
    //cout << "At 1274keV: centroid for det " << i << " = " << centroid << endl;
    if(centroid == 0){
      centroid = -4489.64; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_1274channel.push_back(centroid);
    centroid_1274channelerr.push_back(centerr1274);
  }
  
  //after quadratic calibration
  //511
  for(Int_t i = 1; i < (hGammaCalibNa22_quadcalib->GetNbinsY()+1); i++){
    Na22_511quadcalib[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 0.3; 
    fitrangehigh = 0.7;

    hResolution = hGammaCalibNa22_quadcalib->ProjectionX(Form("det_%d_511keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibNa22_quadcalib->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   //0.3
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); //0.7
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
   
    //calculating resolution
    centroid = fitFunc->GetParameter(1);
    centerr511 = fitFunc->GetParError(1);
    //cout << "centroid for detector "<< i << " at 511 eV  is " << centroid << endl;
    if(centroid == 0){
      //centroid = -0.511; //just to avoid a blow up at 0, 77 and 87
      centroid = 0;
    }
    centroid511quad.push_back(centroid);
    centroid511quader.push_back(centerr511);
  }
  //1274  
  for(Int_t i = 1; i < (hGammaCalibNa22_quadcalib->GetNbinsY()+1); i++){
    Na22_1274quadcalib[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 1.08; 
    fitrangehigh = 1.5;

    hResolution = hGammaCalibNa22_quadcalib->ProjectionX(Form("det_%d_1274keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibNa22_quadcalib->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.0703165);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    
    centroid = fitFunc->GetParameter(1);
    centerr1274 = fitFunc->GetParError(1);

    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.27454;
    }
    centroid1274quad.push_back(centroid);
    centroid1274quader.push_back(centerr1274);
  }

  //Y88 898keV
  for(Int_t i = 1; i < (hGammaCalib_Y88->GetNbinsY()+1); i++){
    Y88_898keVfits[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 0.69; 
    fitrangehigh = 1.09;

    hResolution = hGammaCalib_Y88->ProjectionX(Form("detector_%d_898keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib_Y88->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;

    //compton
    Double_t cal_comp = comptonE(0.89804);   //
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,3500);
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.0639627); 
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    /*linfit->SetLineColor(kBlue);
      linfit->Draw("same");
      lyn1->SetLineColor(kBlack);
      lyn1->SetLineWidth(2);
      lyn1->Draw("same");*/
    
    centroid = fitFunc->GetParameter(1);
    centerr898 = fitFunc->GetParError(1);
    sigma = fitFunc->GetParameter(2);
    sigmaerr = fitFunc->GetParError(2);
    FWHM = sigma * 2.35;
    //cout << "At 898keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -0.89804;
    }
    resolution = FWHM/centroid;
    resolutions_Y88_898keV.push_back(resolution);
    resolutions_Y88_898keVerr.push_back(resolutionerr = (sigmaerr * 2.35)/centroid);

    resY88_898keV.push_back(sigma);
    resY88_898keVErr.push_back(sigmaerr);
    //centroid_898.push_back(centroid);
    //centerr_898.push_back(centerr898 = fitFunc->GetParError(1));

    centroid898bfquad.push_back(centroid);
    e898.push_back(1000*centroid);
    e898er.push_back(1000*fitFunc->GetParError(1));
    centroid_898.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_898.push_back(centroiderrbin = EsumAxis->FindBin(centerr898));
    cent511[i] = centroid;
    centerror898[i] =  centerr898;
  }

  //Y88 1836 keV
  for(Int_t i = 1; i < (hGammaCalib_Y88->GetNbinsY()+1); i++){
    Y88_1836keVfits[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 1.60; 
    fitrangehigh = 2.20;

    hResolution = hGammaCalib_Y88->ProjectionX(Form("detector_%d_1836keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib_Y88->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    //Double_t bkgndlowoffset = 0.25;
    //Double_t bkgndhighoffset = 0.20;

    //compton
    Double_t cal_comp = comptonE(1.836);   
    TLine *lyn1 = new TLine(cal_comp,0.0,cal_comp,2000);
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.089740); 
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    /*linfit->SetLineColor(kBlue);
      linfit->Draw("same");
      lyn1->SetLineColor(kBlack);
      lyn1->SetLineWidth(2);
      lyn1->Draw("same");*/
    
    centroid = fitFunc->GetParameter(1);
    sigma = fitFunc->GetParameter(2);
    centerr1836 = fitFunc->GetParError(2);
    FWHM = sigma * 2.35;
    //cout << "At 1836keV: centroid for det " << i << " = " << centroid << ", sigma = " << sigma << endl;
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.8360;
    }
    resolution = FWHM/centroid;
    resolutions_Y88_1836keV.push_back(resolution);
    resolutions_Y88_1836keVerr.push_back(resolutionerr = (centerr1836 * 2.35)/centroid);

    resY88_1836keV.push_back(sigma);
    resY88_1836keVErr.push_back(sigmaerr);
    //centroid_1836.push_back(centroid);
    //centerr_1836.push_back(centerr1836 = fitFunc->GetParError(1));

    centroid1836bfquad.push_back(centroid);
    e1836.push_back(1000*centroid);
    e1836er.push_back(1000*fitFunc->GetParError(1));
    centroid_1836.push_back(centroidbin = EsumAxis->FindBin(centroid));
    centerr_1836.push_back(centroiderrbin = EsumAxis->FindBin(centerr1836));
    cent1836[i] = centroid;
    centerror1836[i] =  centerr1836;
  }

  //Y88 898keV (in channel numbers)
  for(Int_t i = 1; i < (hGamma_Y88->GetNbinsY()+1); i++){
    Y88_898keV_channels[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 2605; 
    fitrangehigh = 3600;

    hResolution = hGamma_Y88->ProjectionX(Form("detchannel_%d_898keV",i),i,i);
    TAxis *EsumAxis = hGamma_Y88->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    //linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr898 = fitFunc->GetParError(1);
    //cout << "At 1274keV: centroid for det " << i << " = " << centroid << endl;
    if(centroid == 0){
      centroid = -3258.9; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_898channel.push_back(centroid);
    centroid_898channelerr.push_back(centerr898);
  }
  //Y88 1836keV (in channel numbers)
  for(Int_t i = 1; i < (hGamma_Y88->GetNbinsY()+1); i++){
    Y88_1836keV_channels[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    fitrangelow = 6100; 
    fitrangehigh = 7500;

    hResolution = hGamma_Y88->ProjectionX(Form("detchannel_%d_1836keV",i),i,i);
    TAxis *EsumAxis = hGamma_Y88->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
    
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 708.0;
    Double_t bkgndhighoffset = 530.0;

    //fits
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);  //linear fit for bkgrnd
    //linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;    

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.04892);
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh + 708.0);
    hResolution->Draw();
    linfit->SetLineColor(kBlue);
    linfit->Draw("same");
    
    centroid = fitFunc->GetParameter(1);
    centerr1836 = fitFunc->GetParError(1);
    //cout << "At 1274keV: centroid for det " << i << " = " << centroid << endl;
    if(centroid == 0){
      centroid = -6710.99; //just to avoid a blow up at 0, 77 and 87
    }
    centroid_1836channel.push_back(centroid);
    centroid_1836channelerr.push_back(centerr1836);
  }

  //after quadratic caliration
  //898
  for(Int_t i = 1; i < (hGammaCalibY88_quadcalib->GetNbinsY()+1); i++){
    Y88_898quadcalib[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 0.69; 
    fitrangehigh = 1.09;

    hResolution = hGammaCalibY88_quadcalib->ProjectionX(Form("det_%d_898keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibY88_quadcalib->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.0639627); 
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    
    centroid = fitFunc->GetParameter(1);
    centerr898 = fitFunc->GetParError(1);
 
    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -0.89804;
    }
    centroid898quad.push_back(centroid);
    centroid898quader.push_back(centerr898);
  }

  //1836
  for(Int_t i = 1; i < (hGammaCalibY88_quadcalib->GetNbinsY()+1); i++){
    Y88_1836quadcalib[i-1]->cd();
    Double_t binmaxcenter = 0,maxbincontent = 0,fitrangelow,fitrangehigh;
    Int_t fitrangelowbin,fitrangehighbin,centroidbin,centroiderrbin;
    //prompt user for fit ranges
    fitrangelow = 1.60; 
    fitrangehigh = 2.20;

    hResolution = hGammaCalibY88_quadcalib->ProjectionX(Form("detector_%d_1836keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibY88_quadcalib->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow);   
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh); 
  
    Int_t binmax = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    
    TF1 *linfit = new TF1("linfit",linearbkgnd,binmaxcenter-bkgndlowoffset,binmaxcenter-bkgndhighoffset,2);
    //linfit->SetParameters(6486.14,-4779.96);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", background = " << bkgdVal << endl;

    TF1 *fitFunc = new TF1("fitFunc",fitFunction,fitrangelow,fitrangehigh,5);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.089740); 
    fitFunc->SetParameter(3,linfit->GetParameter(0));
    fitFunc->SetParameter(4,linfit->GetParameter(1));
    
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh + 0.2);
    hResolution->Draw();
    
    centroid = fitFunc->GetParameter(1);
    centerr1836 = fitFunc->GetParError(2);

    if(centroid == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid = -1.8360;
    }
    centroid1836quad.push_back(centroid);
    centroid1836quader.push_back(centerr1836);
  }

  //PuBe 3900keV and 4400keV  
  for(Int_t i = 1; i < (hGammaCalib_PuBe->GetNbinsY()+1); i++){
    PuBe_fits[i-1]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
    //prompt user for fit ranges
    fitrangelow = 3.60; 
    fitrangehigh = 4.10;
    fitrangelow2 = 4.20;
    fitrangehigh2 = 4.82;
    
    hResolution = hGammaCalib_PuBe->ProjectionX(Form("detector_%d_4400keV",i),i,i);
    TAxis *EsumAxis = hGammaCalib_PuBe->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    fitrangelowbin2 = EsumAxis->FindBin(fitrangelow2); 
    fitrangehighbin2 = EsumAxis->FindBin(fitrangehigh2);
    
    Int_t binmax = 0,binmax2 = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    for(Int_t j = fitrangelowbin2; j <= fitrangehighbin2; j++){
      Int_t temp2 = hResolution->GetBinContent(j);
      if(temp2 > maxbincontent2){
	maxbincontent2 = temp2;
	binmax2 = j;
	binmaxcenter2 = hResolution->GetXaxis()->GetBinCenter(binmax2);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << " for 3.9MeV peak and for 4.4MeV peak bin max occurs at " << binmax2 << " and is " << maxbincontent2 << ", binmaxcenter2 = " << binmaxcenter2 << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    //calculating compton edges
    Double_t comp3pt9 = comptonE(3.9);   
    Double_t comp4pt4 = comptonE(4.4);
    //cout << "4.4 MeV compton edge = " << comp4pt4 << endl;
    
    TF1 *linfit4MeV = new TF1("linfit4MeV",linearbkgnd,5.0,5.5,2);
    //linfit4MeV->SetParameters(20,0.0001);
    hResolution->Fit(linfit4MeV,"MQR");
    linfit4MeV->SetLineColor(kGreen);
    //linfit4MeV->Draw("same");
    Double_t bkgndvalue = linfit4MeV->Eval(binmaxcenter2);

    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,comp3pt9,fitrangehigh2,6); //fitrangelow,fitrangehigh2
    fitFunc->SetParameter(0,maxbincontent);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.219512); 
    fitFunc->SetParameter(3,maxbincontent2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,0.151507);
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh2 + 0.2);
    hResolution->Draw();
    fitFunc->Draw("same");

    centroid1 = fitFunc->GetParameter(1); 
    centerr3900 = fitFunc->GetParError(1);
    centroid2 = fitFunc->GetParameter(4);
    centerr4400 = fitFunc->GetParError(4);
    sigma1 = fitFunc->GetParameter(2);
    sigma2 = fitFunc->GetParameter(5);
    sigmaerr39 = fitFunc->GetParError(2);
    sigmaerr44 = fitFunc->GetParError(5);

    //fit of 4.4 MeV peak
    TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,centroid2-0.1,centroid2+0.3,3);  //centroid2-0.2,centroid2+0.3
    fitfunc4MeV->SetParameter(0,maxbincontent2-bkgndvalue);
    fitfunc4MeV->SetParameter(1,centroid2);
    fitfunc4MeV->SetParameter(2,sigma2);
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetParameter(0,fitfunc4MeV->GetParameter(0));
    fitfunc4MeV->SetParameter(1,fitfunc4MeV->GetParameter(1));
    fitfunc4MeV->SetParameter(2,fitfunc4MeV->GetParameter(2));
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetLineColor(kBlack);
    fitfunc4MeV->Draw("same");
    Double_t cntrd44 = fitfunc4MeV->GetParameter(1);

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -3.900;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -4.400;
    }
    if(sigma1 < 0){   //convert negative sigma's to positive
      sigma1 = fabs(sigma1);
      sigmaerr39 = fabs(sigmaerr39);
    }
    if(sigma2 < 0){
      sigma2 = fabs(sigma2);
      sigmaerr44 = fabs(sigmaerr44);
    }
    if(centerr3900 < 0){
      centerr3900 = fabs(centerr3900);
    }
    if(centerr4400 < 0){
      centerr4400 = fabs(centerr4400);
    }
    FWHM1 = sigma1 * 2.35;
    FWHM2 = sigma2 * 2.35;
    resolution39 = FWHM1/centroid1;
    resolution44 = FWHM2/centroid2;
    resolutions_PuBe_3900keV.push_back(resolution39);
    resolutions_PuBe_4400keV.push_back(resolution44);
    resolutions_PuBe_3900keVerr.push_back(resolutionerr39 = (sigmaerr39 * 2.35)/centroid1);
    resolutions_PuBe_4400keVerr.push_back(resolutionerr44 = (sigmaerr44 * 2.35)/centroid2);

    /*resPuBe_3900keV.push_back(sigma1);
      resPuBe_3900keVErr.push_back(sigmaerr39);
      resPuBe_4400keVErr.push_back(sigmaerr44);
      resPuBe_4400keV.push_back(sigma2);*/
    resPuBe_4400keVErr.push_back(fitfunc4MeV->GetParError(2));
    resPuBe_4400keV.push_back(fitfunc4MeV->GetParameter(2));

    //cout << "detector num " << i << ", c1 = " << centroid1 << ", c2 = " << centroid2 << ", sigma39 = " << sigma1 << ", sigma44 = " << sigma2 << ", reso39 = " << resolution39 << ", reso44 = " << resolution44 << endl;
    centroid_3900.push_back(centroidbin = EsumAxis->FindBin(centroid1));
    centroid_4400.push_back(centroidbin2 = EsumAxis->FindBin(centroid2));
    centerr_3900.push_back(centroiderrbin = EsumAxis->FindBin(centerr3900));
    centerr_4400.push_back(centroiderrbin2 = EsumAxis->FindBin(centerr4400));
    e3900.push_back(1000*centroid1);
    e3900er.push_back(1000*fitFunc->GetParError(1));
    e4400.push_back(1000*centroid2);
    e4400er.push_back(1000*fitFunc->GetParError(4));	

    centroid3900bfquad.push_back(centroid1);
    centroid4400bfquad.push_back(centroid2);
    centroid4400bfquadr.push_back(cntrd44); //single fit

    cent3900[i] = centroid1;
    cent4400[i] = centroid2;
    centerror3900[i] =  centerr3900;
    centerror4400[i] =  centerr4400;
  }
  //PuBe (in channel numbers)
  for(Int_t i = 1; i < (hGamma_PuBe->GetNbinsY()+1); i++){
    PuBe_channels[i-1]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
    //prompt user for fit ranges
    fitrangelow = 13000;   //12482 13775
    fitrangehigh = 14700;  //14282 15687
    fitrangelow2 = 15300;  //14608 16070
    fitrangehigh2 = 17000; //16500
    
    hResolution = hGamma_PuBe->ProjectionX(Form("detect_%d_PuBe",i),i,i);
    TAxis *EsumAxis = hGamma_PuBe->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    fitrangelowbin2 = EsumAxis->FindBin(fitrangelow2); 
    fitrangehighbin2 = EsumAxis->FindBin(fitrangehigh2);
    
    Int_t binmax = 0,binmax2 = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    for(Int_t j = fitrangelowbin2; j <= fitrangehighbin2; j++){
      Int_t temp2 = hResolution->GetBinContent(j);
      if(temp2 > maxbincontent2){
	maxbincontent2 = temp2;
	binmax2 = j;
	binmaxcenter2 = hResolution->GetXaxis()->GetBinCenter(binmax2);
      }
    }
    //cout << "Centroid of 4.4 MeV peak = " << binmaxcenter2 << endl;

    //linear fit for background
    TF1 *linfit = new TF1("linfit",linearbkgnd,10500,11500,2);  //linear fit for bkgrnd
    //linfit->SetParameters(16874,-22104);
    hResolution->Fit(linfit,"MRQ");
    Double_t bkgdVal = linfit->Eval(binmaxcenter);
    Double_t bkgdVal2 = linfit->Eval(binmaxcenter2);    

    TF1 *linfit4MeV = new TF1("linfit4MeV",linearbkgnd,19000,21000,2);
    //linfit4MeV->SetParameters(20,0.0001);
    hResolution->Fit(linfit4MeV,"MQR");
    linfit4MeV->SetLineColor(kGreen);
    //linfit4MeV->Draw("same");
    Double_t bkgndvalue = linfit4MeV->Eval(binmaxcenter2);

    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,fitrangelow,fitrangehigh2,6);
    fitFunc->SetParameter(0,maxbincontent-bkgdVal);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,800);    //0.219512
    fitFunc->SetParameter(3,maxbincontent2-bkgdVal2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,450);    //0.151507
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow - 708.0,fitrangehigh2 + 708.0);
    hResolution->Draw();
    fitFunc->Draw("same");
    //linfit4MeV->Draw("same");

    centroid1 = fitFunc->GetParameter(1); 
    centerr3900 = fitFunc->GetParError(1);
    centroid2 = fitFunc->GetParameter(4);
    centerr4400 = fitFunc->GetParError(4);
    Double_t width4MeV = fitFunc->GetParameter(5);

    //fit of 4.4 MeV peak
    //TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,binmaxcenter2-450,binmaxcenter2+500,3);
    TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,centroid2-450,centroid2+700,3);
    fitfunc4MeV->SetParameter(0,maxbincontent2-bkgndvalue);
    fitfunc4MeV->SetParameter(1,centroid2);
    fitfunc4MeV->SetParameter(2,width4MeV);
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetLineColor(kBlack);
    fitfunc4MeV->Draw("same");
    Double_t channelcent = fitfunc4MeV->GetParameter(1);
    Double_t channelcenterr = fitfunc4MeV->GetParError(1);

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -14190.0;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -15990.0;
      channelcent = -15990.0;
    }
    if(centerr3900 < 0){
      centerr3900 = fabs(centerr3900);
    }
    if(centerr4400 < 0){
      centerr4400 = fabs(centerr4400);
      channelcenterr = fabs(channelcenterr);
    }
    centroid_3900channel.push_back(centroid1);
    centroid_3900channelerr.push_back(centerr3900);
    centroid_4400channel.push_back(centroid2);
    centroid_4400channelerr.push_back(centerr4400);
    
    channelcntroids.push_back(channelcent);
    channnelcentroider.push_back(channelcenterr);
  }

  //after quadratic calibration
  //3900 and 4400  
  for(Int_t i = 1; i < (hGammaCalibPuBe_quadcalib->GetNbinsY()+1); i++){
    PuBequadcalib[i-1]->cd(); 
    Double_t binmaxcenter = 0, maxbincontent = 0,fitrangelow,fitrangehigh, binmaxcenter2 = 0, maxbincontent2 = 0,fitrangelow2,fitrangehigh2;
    Int_t fitrangelowbin,fitrangehighbin,fitrangelowbin2,fitrangehighbin2,centroidbin,centroiderrbin,centroidbin2,centroiderrbin2;
    //prompt user for fit ranges
    fitrangelow = 3.60; 
    fitrangehigh = 4.10;
    fitrangelow2 = 4.20;
    fitrangehigh2 = 4.82;
    
    hResolution = hGammaCalibPuBe_quadcalib->ProjectionX(Form("det_%d_3940keV",i),i,i);
    TAxis *EsumAxis = hGammaCalibPuBe_quadcalib->GetXaxis();
    fitrangelowbin = EsumAxis->FindBin(fitrangelow); 
    fitrangehighbin = EsumAxis->FindBin(fitrangehigh);
    fitrangelowbin2 = EsumAxis->FindBin(fitrangelow2); 
    fitrangehighbin2 = EsumAxis->FindBin(fitrangehigh2);
    
    Int_t binmax = 0, binmax2 = 0;
    for(Int_t j = fitrangelowbin; j <= fitrangehighbin; j++){
      Int_t temp = hResolution->GetBinContent(j);
      if(temp > maxbincontent){
	maxbincontent = temp;
	binmax = j;
	binmaxcenter = hResolution->GetXaxis()->GetBinCenter(binmax);
      }
    }
    for(Int_t j = fitrangelowbin2; j <= fitrangehighbin2; j++){
      Int_t temp2 = hResolution->GetBinContent(j);
      if(temp2 > maxbincontent2){
	maxbincontent2 = temp2;
	binmax2 = j;
	binmaxcenter2 = hResolution->GetXaxis()->GetBinCenter(binmax2);
      }
    }
    //cout << "binmax for detector "<< i << " occurs at " << binmax << " and is " << maxbincontent << ", binmaxcenter = " << binmaxcenter << " for 3.9MeV peak and for 4.4MeV peak bin max occurs at " << binmax2 << " and is " << maxbincontent2 << ", binmaxcenter2 = " << binmaxcenter2 << endl;
    Double_t bkgndlowoffset = 0.2;
    Double_t bkgndhighoffset = 0.15;
    //calculating compton edges
    Double_t comp3pt9 = comptonE(3.9);

    TF1 *linfit4MeV = new TF1("linfit4MeV",linearbkgnd,5.0,5.5,2);
    hResolution->Fit(linfit4MeV,"MQR");
    linfit4MeV->SetLineColor(kGreen);
    //linfit4MeV->Draw("same");
    Double_t bkgndvalue = linfit4MeV->Eval(binmaxcenter2);

    TF1 *fitFunc = new TF1("fitFunc",TwoGFunction,comp3pt9,fitrangehigh2,6); //fitrangelow,fitrangehigh2
    fitFunc->SetParameter(0,maxbincontent);
    fitFunc->SetParameter(1,binmaxcenter);
    fitFunc->SetParameter(2,0.219512); 
    fitFunc->SetParameter(3,maxbincontent2);
    fitFunc->SetParameter(4,binmaxcenter2);
    fitFunc->SetParameter(5,0.151507);
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->Fit("fitFunc","MQR");
    hResolution->GetXaxis()->SetRangeUser(fitrangelow -0.2,fitrangehigh2 + 0.2);
    hResolution->Draw();
    fitFunc->Draw("same");

    centroid1 = fitFunc->GetParameter(1); 
    centerr3900 = fitFunc->GetParError(1);
    centroid2 = fitFunc->GetParameter(4);
    centerr4400 = fitFunc->GetParError(4);

    //fit of 4.4 MeV peak
    TF1 *fitfunc4MeV = new TF1("fitfunc4MeV",gaussianpeak,centroid2-0.10,centroid2+0.3,3);
    fitfunc4MeV->SetParameter(0,maxbincontent2-bkgndvalue);
    fitfunc4MeV->SetParameter(1,centroid2);
    fitfunc4MeV->SetParameter(2,sigma2);
    hResolution->Fit("fitfunc4MeV","MQR");
    fitfunc4MeV->SetLineColor(kBlack);
    fitfunc4MeV->Draw("same");
    Double_t cntrd44 = fitfunc4MeV->GetParameter(1);

    if(centroid1 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid1 = -3.900;
    }
    if(centroid2 == 0){ //just to avoid a blow up at 0, 77 and 87
      centroid2 = -4.400;
    }
    if(centerr3900 < 0){
      centerr3900 = fabs(centerr3900);
    }
    if(centerr4400 < 0){
      centerr4400 = fabs(centerr4400);
    }

    //cout << "detector num " << i << ", c1 = " << centroid1 << ", c2 = " << centroid2 << ", sigma39 = " << sigma1 << ", sigma44 = " << sigma2 << ", reso39 = " << resolution39 << ", reso44 = " << resolution44 << endl;
   
    centroid3900quad.push_back(centroid1);
    centroid3900quader.push_back(centerr3900);
    centroid4400quad.push_back(centroid2);
    centroid4400quader.push_back(centerr4400);
    centroid4400afquadr.push_back(cntrd44);  //single fit
  }

 
  c10000->cd();
  //*****************************filling resolution TGraphs
  //resolution vs detector number
  for(Int_t i = 0; i < resolutions_Na22_511keV.size(); i++){  
    detectorresol_Na22_511keV->SetPoint(detectorresol_Na22_511keV->GetN(),i,resolutions_Na22_511keV.at(i));
    detectorresol_Na22_1274keV->SetPoint(detectorresol_Na22_1274keV->GetN(),i,resolutions_Na22_1274keV.at(i));
    detectorresol_Y88_898keV->SetPoint(detectorresol_Y88_898keV->GetN(),i,resolutions_Y88_898keV.at(i));
    detectorresol_Y88_1836keV->SetPoint(detectorresol_Y88_1836keV->GetN(),i,resolutions_Y88_1836keV.at(i));
    detectorresol_PuBe_3900keV->SetPoint(detectorresol_PuBe_3900keV->GetN(),i,resolutions_PuBe_3900keV.at(i));
    detectorresol_PuBe_4400keV->SetPoint(detectorresol_PuBe_4400keV->GetN(),i,resolutions_PuBe_4400keV.at(i)); 
    if(i == 0 || i == 77 || i == 87){
      detectorresol_Na22_511keV->RemovePoint(i);
      detectorresol_Na22_1274keV->RemovePoint(i);
      detectorresol_Y88_898keV->RemovePoint(i);
      detectorresol_Y88_1836keV->RemovePoint(i);
      detectorresol_PuBe_3900keV->RemovePoint(i);
      detectorresol_PuBe_4400keV->RemovePoint(i);
    }
  }
  c10->cd();
  detectorresol_Na22_511keV->SetMarkerStyle(21);
  detectorresol_Na22_511keV->SetMarkerColor(2);
  detectorresol_Na22_511keV->Draw("AP");
  detectorresol_Na22_1274keV->SetMarkerStyle(47);
  detectorresol_Na22_1274keV->SetMarkerColor(44);
  detectorresol_Na22_1274keV->Draw("P");
  detectorresol_Y88_898keV->SetMarkerStyle(22);
  detectorresol_Y88_898keV->SetMarkerColor(12);
  detectorresol_Y88_898keV->SetMarkerStyle(29);
  detectorresol_Y88_898keV->SetMarkerColor(5);
  detectorresol_Y88_898keV->Draw("P");
  detectorresol_Y88_1836keV->SetMarkerStyle(8);
  detectorresol_Y88_1836keV->SetMarkerColor(6);
  detectorresol_Y88_1836keV->Draw("P");
  detectorresol_PuBe_3900keV->SetMarkerStyle(34);
  detectorresol_PuBe_3900keV->SetMarkerColor(8);
  detectorresol_PuBe_3900keV->Draw("P");
  detectorresol_PuBe_4400keV->SetMarkerStyle(33);
  detectorresol_PuBe_4400keV->SetMarkerColor(4);
  detectorresol_PuBe_4400keV->Draw("P");
  detectorresol_Na22_511keV->GetXaxis()->SetTitle("detector number");
  detectorresol_Na22_511keV->GetXaxis()->CenterTitle();
  detectorresol_Na22_511keV->GetYaxis()->SetTitle("resolution");
  detectorresol_Na22_511keV->GetYaxis()->CenterTitle();
  gPad->Update();
  gPad->Modified();
  detectorresol_Na22_511keV->GetXaxis()->SetLimits(0.0,165.0);
  detectorresol_Na22_511keV->SetMinimum(0.03);
  detectorresol_Na22_511keV->SetMaximum(0.32);
  gPad->BuildLegend();

  c10000->cd();

  //resolution vs energy
  //fitting the resolution_vs_energy plot for each detector
  for(Int_t i = 0; i < resolutions_Na22_511keV.size(); i++){
    cout << i << ", 511 = " << resolutions_Na22_511keV[i] << ", 1274 = " << resolutions_Na22_1274keV[i] << ", 898 = " << resolutions_Y88_898keV[i] << ", 1836 = " << resolutions_Y88_1836keV[i] << ", 4400 = " << resolutions_PuBe_4400keV[i] << endl;
  }
  
  Int_t a = 0,h = 0,hh = 0, k = 0, l = 0,m = 0,n = 0, p = 0, q = 0, r = 0, aa = 0, bb = 0, cc = 0, dd = 0, ee = 0, ff = 0, gg = 0, u = 0;
  TF1 *resofitfun = new TF1("resofitfun","1/sqrt(exp([0]+[1]*x))+[2]",450,4500);
  //TF1 *resofitfunEq1 = new TF1("resofitfunEq1",eneresofunc1,450,4500,2); 
  TF1 *resofitfunEq2 = new TF1("resofitfunEq2",eneresofunc2,500,4400,3);

  for(int i = 0; i < resolutions_Na22_511keV.size(); i++){ 
    r = 0;
    //if(i != 0){
    if(i != 76){ //77
      if(i != 86){ //87
	detresolution[i]->cd();
	//cout << i << endl;
	for(int j = 0; j < LitEnergies.size(); j++){
	  if(j == 0){
	    detectorresolution[i].SetPoint(r, LitEnergies.at(j), resolutions_Na22_511keV.at(i));
	    detectorresolution[i].SetPointError(r, 0, resolutions_Na22_1274keVerr.at(i));
	    //detectorresolution[i].TGraphErrors(r,&(LitEnergies[j]), &(resolutions_Na22_511keV[i]), 0, &(resolutions_Na22_511keVerr[i]));
	  }
	  if(j == 1){
	    detectorresolution[i].SetPoint(r, LitEnergies.at(j), resolutions_Na22_1274keV.at(i));
	    detectorresolution[i].SetPointError(r, 0, resolutions_Na22_1274keVerr.at(i));
	  }
	  if(j == 2){
	    detectorresolution[i].SetPoint(r, LitEnergies.at(j), resolutions_Y88_898keV.at(i));
	    detectorresolution[i].SetPointError(r, 0, resolutions_Y88_898keVerr.at(i));
	  }
	  if(j == 3){
	    detectorresolution[i].SetPoint(r, LitEnergies.at(j), resolutions_Y88_1836keV.at(i));
	    detectorresolution[i].SetPointError(r, 0, resolutions_Y88_1836keVerr.at(i));
	  }
	  /*if(j == 4){
	    detectorresolution[i].SetPoint(r, LitEnergies.at(j), resolutions_PuBe_3900keV.at(i));
	    detectorresolution[i].SetPointError(r, 0, resolutions_PuBe_3900keVerr.at(i));
	    }*/
	  if(j == 5){
	    detectorresolution[i].SetPoint(r, LitEnergies.at(j), resolutions_PuBe_4400keV.at(i));
	    detectorresolution[i].SetPointError(r, 0, resolutions_PuBe_4400keVerr.at(i));
	  }
	  r = r + 1;
	}
	//}

	detectorresolution[i].SetMarkerStyle(20);
	detectorresolution[i].Draw("AP");
	detectorresolution[i].SetMinimum(0.04);
	detectorresolution[i].SetMaximum(0.20);
	detectorresolution[i].GetXaxis()->SetTitle("Lit energy (keV)");
	detectorresolution[i].GetXaxis()->CenterTitle();
	detectorresolution[i].GetYaxis()->SetTitle("Resolution (%)");
	detectorresolution[i].GetYaxis()->CenterTitle();
	detectorresolution[i].SetTitle(Form("Detector_num_%d",i)); 
	//fit
	resofitfun->SetLineColor(kRed);
	resofitfunEq2->SetLineColor(kViolet);
	resofitfunEq2->SetParameters(0.002,-0.00050,0.0016);//(0.050,-4.0e-5,1.0e-8);
	detectorresolution[i].Fit(resofitfunEq2,"MQR");
	detectorresolution[i].Fit(resofitfun,"MRQ");
	resofitfunEq2->Draw("same");
	  
	output_file4 << i << "\t" << resofitfun->GetParameter(0) << "  " << resofitfun->GetParameter(1) << "  " << resofitfun->GetParameter(2) << endl;
      }  
    } 
  }
  c10000->cd();
  c10000->cd();

  //resolution in terms of sigma
  cout << endl << endl;
  for(Int_t i = 0; i < resNa22_511keV.size(); i++){
    cout << i << ", Sig 511 = " << resNa22_511keV[i] << ", 1274 = " << resNa22_1274keV[i] << ", 898 = " << resY88_898keV[i] << ", 1836 = " << resY88_1836keV[i] << ", 4400 = " << resPuBe_4400keV[i] << endl;
  }
  cout << endl << "size of vector = " << resNa22_511keV.size() << endl;

  //read 2018 resolution file
  string line;
  vector<Double_t> vdetnum,vpar0,vpar1,vpar2;
  ifstream resolu2018("/home/kta38/lansce/Analysis/Resolution2018.txt");
  if(resolu2018.is_open()){
    int linecount = 0;
    while(getline(resolu2018,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount >= 0){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string detnumb;
	  string offterm;
	  string linterm;
	  string quaterm;
	  iss >> detnumb;
	  iss >> offterm;
	  iss >> linterm;
	  iss >> quaterm;
	  vdetnum.push_back(atof(detnumb.c_str()));
	  vpar0.push_back(atof(offterm.c_str()));
	  vpar1.push_back(atof(linterm.c_str()));
	  vpar2.push_back(atof(quaterm.c_str()));
	}
      }
    }
  }
  TF1 **resolutionfunc2018 = new TF1*[162]; 
  for(Int_t i = 0; i < vdetnum.size(); i++){
    reso2018plot[i]->cd();
    resolutionfunc2018[i] = new TF1(Form("resolutionfunc2018_det_%d",i),eneresofunc3,450,4400,3);
    resolutionfunc2018[i]->SetParameters(vpar0[i],vpar1[i],vpar2[i]);
    resolutionfunc2018[i]->Draw();
  }
  
  c10000->cd();

  //TF1 *resofitfunEq3 = new TF1("resofitfunEq3",eneresofunc2,450,4400,3);
  TF1 *resofitfunEq4 = new TF1("resofitfunEq4",eneresofunc2,450,4550,3); 
  resofitfunEq4->SetParameters(0.00125029,-0.000272409,0.000001);
  TF1 *detreslutionfunc_noerror = new TF1("detreslutionfunc_noerror",eneresofunc2,450,4550,3); 
  detreslutionfunc_noerror->SetParameters(0.00125029,-0.000272409,0.000001);

  Double_t detres[162][5];
  Double_t detreserror[162][5];
  Double_t detres_FWHM[162][5];
  Double_t detreserror_FWHM[162][5];
  Double_t litEn[5];
  Double_t Empty[5] ={0,0,0,0,0};
  
  for(Int_t i = 0; i < resNa22_511keV.size(); i++){
    //u = 0;
    //if(i != 0){
    if(i != 76){ 
      if(i != 86){ 
	detresolutionsig[i]->cd();
	for(int j = 0; j < LitEnergies.size(); j++){
	  if(j == 0){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resNa22_511keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resNa22_511keVErr.at(i));
	    detres[i][j]=resNa22_511keV.at(i);
	    detreserror[i][j]=resNa22_511keVErr.at(i);
	    litEn[j] = LitEnergies.at(j);
	  }
	  if(j == 1){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resNa22_1274keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resNa22_1274keVErr.at(i));
	    detres[i][j]=resNa22_1274keV.at(i);
	    detreserror[i][j]=resNa22_1274keVErr.at(i);
	    litEn[j] = LitEnergies.at(j);
	  }
	  if(j == 2){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resY88_898keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resY88_898keVErr.at(i));
	    detres[i][j]=resY88_898keV.at(i);
	    detreserror[i][j]=resY88_898keVErr.at(i);
	    litEn[j] = LitEnergies.at(j);
	  }
	  if(j == 3){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resY88_1836keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resY88_1836keVErr.at(i));
	    detres[i][j]=resY88_1836keV.at(i);
	    detreserror[i][j]=resY88_1836keVErr.at(i);
	    litEn[j] = LitEnergies.at(j);
	  }
	  //if(j == 4){
	  //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resPuBe_3900keV.at(i));
	  //detectorresolutionsig[i].SetPointError(tt, 0, resPuBe_3900keVErr.at(i));
	  //}
	  if(j == 4){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resPuBe_4400keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resPuBe_4400keVErr.at(i));
	    detres[i][j]=resPuBe_4400keV.at(i);
	    detreserror[i][j]=resPuBe_4400keVErr.at(i);
	    litEn[j] = LitEnergies.at(j+1);
	  }
	  //u = u + 1;
	  //u++;
	}
	detectorresolutionsig[i] = new TGraphErrors(5,litEn,detres[i],Empty,detreserror[i]);
	detectorresolution_noerror[i] = new TGraph(5,litEn,detres[i]);              //draw TGraph without errors
	
	detectorresolutionsig[i]->SetMarkerStyle(20);
	detectorresolutionsig[i]->Draw("AP");
	detectorresolutionsig[i]->GetXaxis()->SetTitle("Lit energy (keV)");
	detectorresolutionsig[i]->GetXaxis()->CenterTitle();
	detectorresolutionsig[i]->GetYaxis()->SetTitle("Sigma (MeV)");
	detectorresolutionsig[i]->GetYaxis()->CenterTitle();
	detectorresolutionsig[i]->SetTitle(Form("Detector_num_%d",i));       
	detectorresolution_noerror[i]->Draw("same");
	detreslutionfunc_noerror->SetLineColor(kGreen);                //added 
	//fit
	detectorresolutionsig[i]->Fit(resofitfunEq4,"MRQ");
	detectorresolution_noerror[i]->Fit(detreslutionfunc_noerror,"MQR");
	//draw
	resolutionfunc2018[i] = new TF1(Form("resolutionfunc2018_detnum_%d",i),eneresofunc3,450,4550,3);
	resolutionfunc2018[i]->SetParameters(vpar0[i],vpar1[i],vpar2[i]);
	resolutionfunc2018[i]->SetLineColor(kBlue);
	resolutionfunc2018[i]->Draw("same");
	
	output_file5 << i << "\t" << resofitfunEq4->GetParameter(0) << "  " << resofitfunEq4->GetParameter(1) << "  " << resofitfunEq4->GetParameter(2) << endl;
	output_file6 << i << "\t" << detreslutionfunc_noerror->GetParameter(0) << "  " << detreslutionfunc_noerror->GetParameter(1) << "  " << detreslutionfunc_noerror->GetParameter(2) << endl;
      }
    }
  }
  
  c10000->cd();
  c10000->cd();

  //fwhm resolution fit
  //TF1 *detresolution_FWHM = new TF1("detresolution_FWHM",eneresofunc4,450,4550,2);
  //detresolution_FWHM->SetParameters(0.01089,0.190);
  //TF1 *detresolution_FWHM = new TF1("detresolu_FWHM","(0.01089*x + 0.190*sqrt(x))",450,4550);
  Double_t mfactor = 0.001;
  for(Int_t i = 0; i < resNa22_511keV.size(); i++){
    if(i != 76){ 
      if(i != 86){ 
	detresolutionFWHM[i]->cd();
	for(int j = 0; j < LitEnergies.size(); j++){
	  if(j == 0){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resNa22_511keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resNa22_511keVErr.at(i));
	    detres_FWHM[i][j]=2.355*resNa22_511keV.at(i);
	    detreserror_FWHM[i][j]=2.355*resNa22_511keVErr.at(i);
	    litEn[j] = mfactor*LitEnergies.at(j);
	  }
	  if(j == 1){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resNa22_1274keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resNa22_1274keVErr.at(i));
	    detres_FWHM[i][j]=2.355*resNa22_1274keV.at(i);
	    detreserror_FWHM[i][j]=2.355*resNa22_1274keVErr.at(i);
	    litEn[j] = mfactor*LitEnergies.at(j);
	  }
	  if(j == 2){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resY88_898keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resY88_898keVErr.at(i));
	    detres_FWHM[i][j]=2.355*resY88_898keV.at(i);
	    detreserror_FWHM[i][j]=2.355*resY88_898keVErr.at(i);
	    litEn[j] = mfactor*LitEnergies.at(j);
	  }
	  if(j == 3){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resY88_1836keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resY88_1836keVErr.at(i));
	    detres_FWHM[i][j]=2.355*resY88_1836keV.at(i);
	    detreserror_FWHM[i][j]=2.355*resY88_1836keVErr.at(i);
	    litEn[j] = mfactor*LitEnergies.at(j);
	  }
	  //if(j == 4){
	  //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resPuBe_3900keV.at(i));
	  //detectorresolutionsig[i].SetPointError(tt, 0, resPuBe_3900keVErr.at(i));
	  //}
	  if(j == 4){
	    //detectorresolutionsig[i].SetPoint(u, LitEnergies.at(j), resPuBe_4400keV.at(i));
	    //detectorresolutionsig[i].SetPointError(u, 0, resPuBe_4400keVErr.at(i));
	    detres_FWHM[i][j]=2.355*resPuBe_4400keV.at(i);
	    detreserror_FWHM[i][j]=2.355*resPuBe_4400keVErr.at(i);
	    litEn[j] = mfactor*LitEnergies.at(j+1);
	  }
	  //u = u + 1;
	  //u++;
	}
	detectorresolutionFWHM[i] = new TGraph(5,litEn,detres_FWHM[i]);              //draw TGraph without errors
	
	detectorresolutionFWHM[i]->SetMarkerStyle(20);
	detectorresolutionFWHM[i]->GetXaxis()->SetLimits(0.0,8.0); //SetLimits(0.0,8000.0);
	detectorresolutionFWHM[i]->GetHistogram()->SetMinimum(0.0);
	detectorresolutionFWHM[i]->GetHistogram()->SetMaximum(0.7);
	detectorresolutionFWHM[i]->Draw("AP");
	detectorresolutionFWHM[i]->GetXaxis()->SetTitle("Lit energy (MeV)");
	detectorresolutionFWHM[i]->GetXaxis()->CenterTitle();
	detectorresolutionFWHM[i]->GetYaxis()->SetTitle("FWHM (MeV)");
	detectorresolutionFWHM[i]->GetYaxis()->CenterTitle();
	detectorresolutionFWHM[i]->SetTitle(Form("Detector_num_%d",i));
	//fit
	TF1 *detresolution_FWHM = new TF1("detresolution_FWHM",eneresofunc4,0,8,2); 
	detresolution_FWHM->SetParameters(0.01089,0.190);
	detectorresolutionFWHM[i]->Fit(detresolution_FWHM,"MRQ");
	detresolution_FWHM->SetLineColor(kCyan);
	
	TF1 *detresolution_FWHM_146 = new TF1("detresolution_FWHM_146",eneresofunc4,0,8,2); 
	detresolution_FWHM_146->FixParameter(0,0.01089);
	detresolution_FWHM_146->FixParameter(1,0.146);
	detresolution_FWHM_146->SetLineColor(kBlack);
	TF1 *detresolution_FWHM_190 = new TF1("detresolution_FWHM_190",eneresofunc4,0,8,2); 
	detresolution_FWHM_190->FixParameter(0,0.01089);
	detresolution_FWHM_190->FixParameter(1,0.190);
	detresolution_FWHM_190->SetLineColor(kRed);
	TF1 *detresolution_FWHM_240 = new TF1("detresolution_FWHM_240",eneresofunc4,0,8,2); 
	detresolution_FWHM_240->FixParameter(0,0.01089);
	detresolution_FWHM_240->FixParameter(1,0.240);
	detresolution_FWHM_240->SetLineColor(kViolet);

	detresolution_FWHM->Draw("same");
	detresolution_FWHM_146->Draw("same");
	detresolution_FWHM_190->Draw("same");
	detresolution_FWHM_240->Draw("same");

	outputfile7 << i << "\t" << detresolution_FWHM->GetParameter(0) << "    " << detresolution_FWHM->GetParameter(1) <<  endl;
      }
    }
  }

  c10000->cd();
  c10000->cd();

  c44->cd();
  TF1 *detresolution_FWHM_146 = new TF1("detresolution_FWHM_146",eneresofunc4,0,8,2); 
  detresolution_FWHM_146->FixParameter(0,0.01089);
  detresolution_FWHM_146->FixParameter(1,0.146);
  detresolution_FWHM_146->SetLineColor(kBlack);
  //detresolution_FWHM_146->GetYaxis()->SetRangeUser(0.0,0.7);
  //detresolution_FWHM_146->GetHistogram()->SetMinimum(0.0);
  //detresolution_FWHM_146->GetHistogram()->SetMaximum(0.7);
  TF1 *detresolution_FWHM_190 = new TF1("detresolution_FWHM_190",eneresofunc4,0,8,2); 
  detresolution_FWHM_190->FixParameter(0,0.01089);
  detresolution_FWHM_190->FixParameter(1,0.190);
  detresolution_FWHM_190->SetLineColor(kRed);
  TF1 *detresolution_FWHM_240 = new TF1("detresolution_FWHM_240",eneresofunc4,0,8,2); 
  detresolution_FWHM_240->FixParameter(0,0.01089);
  detresolution_FWHM_240->FixParameter(1,0.240);
  detresolution_FWHM_240->SetLineColor(kViolet);
  
  TF1 *detresolution_FWHM_Cr0 = new TF1("detresolution_FWHM_Cr0",eneresofunc4,0,8,2);
  detresolution_FWHM_Cr0->FixParameter(0,0.0436768);
  detresolution_FWHM_Cr0->FixParameter(1,0.0779454);
  detresolution_FWHM_Cr0->SetLineColor(kGreen);
  TF1 *detresolution_FWHM_Cr8 = new TF1("detresolution_FWHM_Cr8",eneresofunc4,0,8,2);
  detresolution_FWHM_Cr8->FixParameter(0,0.0669092);
  detresolution_FWHM_Cr8->FixParameter(1,0.0475699);
  detresolution_FWHM_Cr8->SetLineColor(kBlue);

  detresolution_FWHM_146->Draw();
  detresolution_FWHM_190->Draw("same");
  detresolution_FWHM_240->Draw("same");
  detresolution_FWHM_Cr0->Draw("same");
  detresolution_FWHM_Cr8->Draw("same");

  c10000->cd();
  c10000->cd();
  //plotting 2018 resolution file
  /*string line;
  vector<Double_t> vdetnum,vpar0,vpar1,vpar2;
  ifstream resolu2018("/home/kta38/lansce/Analysis/Resolution2018.txt");
  if(resolu2018.is_open()){
    int linecount = 0;
    while(getline(resolu2018,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount >= 0){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string detnumb;
	  string offterm;
	  string linterm;
	  string quaterm;
	  iss >> detnumb;
	  iss >> offterm;
	  iss >> linterm;
	  iss >> quaterm;
	  vdetnum.push_back(atof(detnumb.c_str()));
	  vpar0.push_back(atof(offterm.c_str()));
	  vpar1.push_back(atof(linterm.c_str()));
	  vpar2.push_back(atof(quaterm.c_str()));
	}
      }
    }
  }
 
  //TF1 **resolutionfunc2018 = new TF1*[162]; 
  for(Int_t i = 0; i < vdetnum.size(); i++){
    reso2018plot[i]->cd();
    //resolutionfunc2018[i] = new TF1("resolutionfunc2018",eneresofunc2,450,4400,3);
    resolutionfunc2018[i] = new TF1(Form("resolutionfunc2018_det_%d",i),eneresofunc2,450,4400,3);
    resolutionfunc2018[i]->SetParameters(vpar0[i],vpar1[i],vpar2[i]);
    resolutionfunc2018[i]->Draw();
    }*/

  c10000->cd();

  /*/fitting the resolution_vs_energy plot for all detectors together
    c11->cd();
    for(int i = 0; i < centroid_511.size(); i++){ 
    a = 0;
    if(i != 0){
    if(i != 77){
    if(i != 87){
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    detector_resolution->SetPoint(a, LitEnergies.at(j),resolutions_Na22_511keV.at(i));
    detector_resolution->SetPointError(a, 0, resolutions_Na22_511keVerr.at(i));
    //detector_resolution->SetPointError(a, LitEnergiesErr.at(j), resolutions_Na22_511keVerr.at(i));
    }
    else if(j == 1){
    detector_resolution->SetPoint(a, LitEnergies.at(j),resolutions_Na22_1274keV.at(i));
    detector_resolution->SetPointError(a, 0, resolutions_Na22_1274keVerr.at(i));
    //detector_resolution->SetPointError(a, LitEnergiesErr.at(j), resolutions_Na22_1274keVerr.at(i));
    }
    else if(j == 2){
    detector_resolution->SetPoint(a, LitEnergies.at(j),resolutions_Y88_898keV.at(i));
    detector_resolution->SetPointError(a, 0, resolutions_Y88_898keVerr.at(i));
    //detector_resolution->SetPointError(a, LitEnergiesErr.at(j), resolutions_Y88_898keVerr.at(i));
    }
    else if(j == 3){
    detector_resolution->SetPoint(a, LitEnergies.at(j), resolutions_Y88_1836keV.at(i));
    detector_resolution->SetPointError(a, 0, resolutions_Y88_1836keVerr.at(i));
    //detector_resolution->SetPointError(a, LitEnergiesErr.at(j), resolutions_Y88_1836keVerr.at(i));
    }
    else if(j == 4){
    detector_resolution->SetPoint(a, LitEnergies.at(j), resolutions_PuBe_3900keV.at(i));
    detector_resolution->SetPointError(a, 0, resolutions_PuBe_3900keVerr.at(i));
    //detector_resolution->SetPointError(a, LitEnergiesErr.at(j), resolutions_PuBe_3900keVerr.at(i));
    }
    else if(j == 5){
    detector_resolution->SetPoint(a, LitEnergies.at(j), resolutions_PuBe_4400keV.at(i));
    detector_resolution->SetPointError(a, 0, resolutions_PuBe_4400keVerr.at(i));
    //detector_resolution->SetPointError(a, LitEnergiesErr.at(j), resolutions_PuBe_4400keVerr.at(i));
    }
    a = a + 1;
    }
    }
    }
    }
    }
    //c11->cd();
    detector_resolution->SetMarkerStyle(20);
    detector_resolution->Draw("AP");
    detector_resolution->GetXaxis()->SetTitle("Literature Energy values (keV)");
    detector_resolution->GetXaxis()->CenterTitle();
    detector_resolution->GetYaxis()->SetTitle("Resolution");
    detector_resolution->GetYaxis()->CenterTitle();
    //fit
    detector_resolution->Fit(resofitfunf, "MRQ");
    //resofitfunf->Draw("same");
    gPad->Update();
    gPad->Modified();*/
  //gSystem->ProcessEvents();

  /*for(Int_t i = 0; i < centroid_511.size(); i++){
    cout << "centroid_511 = " << centroid_511[i] << ", 511_Err = " << centerr_511[i] << ", centroid_4400 = " << centroid_4400[i] << ", 4400_Err = " << centerr_4400[i] << endl;
    }
    cout << "size of vector " << centroid_511.size() << ", Lit E = " << LitEnergies.size() <<endl;*/

  c10000->cd();

  //calibration
  /*/linear fit detectors individually
    TF1 *tgraphblinfit = new TF1("tgraphblinfit",linearbkgnd, 40,470,2);     //linear fit
    tgraphblinfit->SetParameters(-35.4,10.4);
    TF1 *tgraphbqfit = new TF1("tgraphbqfit", quadraticbkgnd, 40,470,3);     //quad fit
    //tgraphbqfit->SetParameters(0.526,9.951,0.0003224);
  
    for(int i = 0; i < centroid_511.size(); i++){ 
    h = 0;
    if(i != 0){
    if(i != 77){
    if(i != 87){
    calibvector[i]->cd();
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    detectorcalibs[i].SetPoint(h, centroid_511.at(i),LitEnergies.at(j));
    detectorcalibs[i].SetPointError(h, centerr_511.at(i), LitEnergiesErr.at(j));
    //detectorcalibs[i] = new TGraphErrors(h, cent511, LitEnergiesarray, centerror511, LitEnergiesErrarray); 
    //detectorcalibs[i] = TGraphErrors(h, cent511, LitEnergiesarray, centerror511, LitEnergiesErrarray); 
    }
    if(j == 1){
    detectorcalibs[i].SetPoint(h, centroid_1274.at(i),LitEnergies.at(j));
    detectorcalibs[i].SetPointError(h, centerr_1274.at(i), LitEnergiesErr.at(j));
    //detectorcalibs[i] = TGraphErrors(h, cent1274, LitEnergiesarray, centerror1274, LitEnergiesErrarray);
    }
    if(j == 2){
    detectorcalibs[i].SetPoint(h, centroid_898.at(i),LitEnergies.at(j));
    detectorcalibs[i].SetPointError(h, centerr_898.at(i), LitEnergiesErr.at(j));
    //detectorcalibs[i] = TGraphErrors(h, cent898, LitEnergiesarray, centerror898, LitEnergiesErrarray);
    }
    if(j == 3){
    detectorcalibs[i].SetPoint(h, centroid_1836.at(i),LitEnergies.at(j));
    detectorcalibs[i].SetPointError(h, centerr_1836.at(i), LitEnergiesErr.at(j));
    //detectorcalibs[i] = TGraphErrors(h, cent1836, LitEnergiesarray, centerror1836, LitEnergiesErrarray);
    }
    if(j == 4){
    detectorcalibs[i].SetPoint(h, centroid_3900.at(i),LitEnergies.at(j));
    detectorcalibs[i].SetPointError(h, centerr_3900.at(i), LitEnergiesErr.at(j));
    //detectorcalibs[i] = TGraphErrors(h, cent3900, LitEnergiesarray, centerror3900, LitEnergiesErrarray);
    }
    if(j == 5){
    detectorcalibs[i].SetPoint(h, centroid_4400.at(i),LitEnergies.at(j));
    detectorcalibs[i].SetPointError(h, centerr_4400.at(i), LitEnergiesErr.at(j));
    //detectorcalibs[i]= TGraphErrors(h, cent4400, LitEnergiesarray, centerror4400, LitEnergiesErrarray);
    }
    h = h + 1;
    }
    }
    }
    }
    detectorcalibs[i].SetMarkerStyle(20);
    detectorcalibs[i].Draw("AP");
    detectorcalibs[i].GetXaxis()->SetTitle("Channel Number");
    detectorcalibs[i].GetXaxis()->CenterTitle();
    detectorcalibs[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    detectorcalibs[i].GetYaxis()->CenterTitle();
    detectorcalibs[i].SetTitle(Form("Detector_num_%d",i));
    //linear fit
    detectorcalibs[i].Fit(tgraphblinfit,"MRQ");
    linfitp0.push_back(tgraphblinfit->GetParameter(0));
    linfitp1.push_back(tgraphblinfit->GetParameter(1));
    linfitp0err.push_back(tgraphblinfit->GetParError(0));
    linfitp1err.push_back(tgraphblinfit->GetParError(1));
    gPad->Update();
    }

    //*****************quadratic fit detectors individually (Lit E in keV vrs Channels/bins)
    for(int i = 0; i < centroid_3900.size(); i++){ 
    hh = 0;
    //if(i != 0){
    //if(i != 77){
    //if(i != 87){
    calibvectorclone[i]->cd();
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    detectorcalibsq[i].SetPoint(hh, centroid_511.at(i), LitEnergies.at(j));
    detectorcalibsq[i].SetPointError(hh, centerr_511.at(i), LitEnergiesErr.at(j));
    }
    if(j == 1){
    detectorcalibsq[i].SetPoint(hh, centroid_1274.at(i), LitEnergies.at(j));
    detectorcalibsq[i].SetPointError(hh, centerr_511.at(i), LitEnergiesErr.at(j));
    }
    if(j == 2){
    detectorcalibsq[i].SetPoint(hh, centroid_898.at(i), LitEnergies.at(j));
    detectorcalibsq[i].SetPointError(hh, centerr_511.at(i), LitEnergiesErr.at(j));
    }
    if(j == 3){
    detectorcalibsq[i].SetPoint(hh, centroid_1836.at(i), LitEnergies.at(j));
    detectorcalibsq[i].SetPointError(hh, centerr_511.at(i), LitEnergiesErr.at(j));
    }
    if(j == 4){
    detectorcalibsq[i].SetPoint(hh, centroid_3900.at(i), LitEnergies.at(j));
    detectorcalibsq[i].SetPointError(hh, centerr_511.at(i), LitEnergiesErr.at(j));
    }
    if(j == 5){
    detectorcalibsq[i].SetPoint(hh, centroid_4400.at(i), LitEnergies.at(j));
    detectorcalibsq[i].SetPointError(hh, centerr_511.at(i), LitEnergiesErr.at(j));
    }
    hh = hh + 1;
    }
    //}
    //}
    //}
    detectorcalibsq[i].SetMarkerStyle(20);
    detectorcalibsq[i].Draw("AP");
    detectorcalibsq[i].GetXaxis()->SetTitle("Channel Number");
    detectorcalibsq[i].GetXaxis()->CenterTitle();
    detectorcalibsq[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    detectorcalibsq[i].GetYaxis()->CenterTitle();
    detectorcalibsq[i].SetTitle(Form("Detector_num_%d",i));
    //quadratic fit
    detectorcalibsq[i].Fit(tgraphbqfit,"MRQ");
    //tgraphblinfit->SetLineColor("kBlue");
    //tgraphblinfit->Draw("same");
    quadfitp0.push_back(tgraphbqfit->GetParameter(0));
    quadfitp1.push_back(tgraphbqfit->GetParameter(1));
    quadfitp2.push_back(tgraphbqfit->GetParameter(2));
    quadfitp0err.push_back(tgraphbqfit->GetParError(0));
    quadfitp1err.push_back(tgraphbqfit->GetParError(1));
    quadfitp2err.push_back(tgraphbqfit->GetParError(2));
    gPad->Update();
    }
    //write p2 values to file to be used for calibrations
    for(Int_t i = 0; i < quadfitp2.size(); i++){
    if(i == 0){
    quadfitp2[i] = 0.00000;
    }
    if(i == 77){
    quadfitp2[i] = 0.00000;
    }
    if(i == 87){
    quadfitp2[i] = 0.00000;
    }
    //output_file << i << "\t" << quadfitp2[i]  << endl;  //write p2 values to file
    }

    //********************* lit E in keV vs centroids in keV
    for(int i = 0; i < centroid_3900.size(); i++){ 
    aa = 0;
    calibcentroidv[i]->cd();
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    centroidsl[i].SetPoint(aa, e511.at(i), LitEnergies.at(j));
    centroidsl[i].SetPointError(aa, e511er.at(i), LitEnergiesErr.at(j));
    centroidsq[i].SetPoint(aa, e511.at(i), LitEnergies.at(j));
    centroidsq[i].SetPointError(aa, e511er.at(i), LitEnergiesErr.at(j));
    }
    if(j == 1){
    centroidsl[i].SetPoint(aa, e1274.at(i), LitEnergies.at(j));
    centroidsl[i].SetPointError(aa, e1274er.at(i), LitEnergiesErr.at(j));
    centroidsq[i].SetPoint(aa, e1274.at(i), LitEnergies.at(j));
    centroidsq[i].SetPointError(aa, e1274er.at(i), LitEnergiesErr.at(j));
    }
    if(j == 2){
    centroidsl[i].SetPoint(aa, e898.at(i), LitEnergies.at(j));
    centroidsl[i].SetPointError(aa, e898er.at(i), LitEnergiesErr.at(j));
    centroidsq[i].SetPoint(aa, e898.at(i), LitEnergies.at(j));
    centroidsq[i].SetPointError(aa, e898er.at(i), LitEnergiesErr.at(j));
    }
    if(j == 3){
    centroidsl[i].SetPoint(aa, e1836.at(i), LitEnergies.at(j));
    centroidsl[i].SetPointError(aa, e1836er.at(i), LitEnergiesErr.at(j));
    centroidsq[i].SetPoint(aa, e1836.at(i), LitEnergies.at(j));
    centroidsq[i].SetPointError(aa, e1836er.at(i), LitEnergiesErr.at(j));
    }
    if(j == 4){
    centroidsl[i].SetPoint(aa, e3900.at(i), LitEnergies.at(j));
    centroidsl[i].SetPointError(aa, e3900er.at(i), LitEnergiesErr.at(j));
    centroidsq[i].SetPoint(aa, e3900.at(i), LitEnergies.at(j));
    centroidsq[i].SetPointError(aa, e3900er.at(i), LitEnergiesErr.at(j));
    }
    if(j == 5){
    centroidsl[i].SetPoint(aa, e4400.at(i), LitEnergies.at(j));
    centroidsl[i].SetPointError(aa, e4400er.at(i), LitEnergiesErr.at(j));
    centroidsq[i].SetPoint(aa, e4400.at(i), LitEnergies.at(j));
    centroidsq[i].SetPointError(aa, e4400er.at(i), LitEnergiesErr.at(j));
    }
    aa++;
    }
    centroidsl[i].SetMarkerStyle(20);
    centroidsl[i].GetXaxis()->SetLimits(200.0,10000.0); 
    centroidsl[i].GetHistogram()->SetMinimum(200.0);
    centroidsl[i].GetHistogram()->SetMaximum(10000.0);
    centroidsl[i].GetXaxis()->SetTitle("Centroid (keV)");
    centroidsl[i].GetXaxis()->CenterTitle();
    centroidsl[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    centroidsl[i].GetYaxis()->CenterTitle();
    centroidsl[i].SetTitle(Form("Detector_num_%d",i));
   
    TF1 *tglneafit = new TF1("tglneafit","pol1",300,9000); //linear fit
    tglneafit->SetParameter(0,10.0886);
    tglneafit->SetParameter(1,1.00144);
    centroidsl[i].Fit(tglneafit,"MQR");
    tglneafit->SetParameter(10.0876,1.00194);
    centroidsl[i].Fit(tglneafit,"MQR");
    tglneafit->SetLineColor(kRed);
    centroidsl[i].Draw("AP");
    gPad->Modified();
    gPad->Update();

    TPaveText *st = (TPaveText*)centroidsl[i].FindObject("stats");*/
  /*/Double_t hh1 = st->GetX1NDC();
  //Double_t hh2 = st->GetX2NDC();
  //TPaveStats *st = (TPaveStats*)centroidsl[i].GetListOfFunctions()->FindObject("stats");
  if(st == 0){
  //cout << st->GetX1NDC << " " << st->GetY1NDC << " " << st->GetX2NDC << " " << st->GetY2NDC << endl;
  }
  st->SetX1NDC(250.0);
  st->SetX2NDC(3675.0);
  st->SetY1NDC(4750.0);
  st->SetY2NDC(7500.0);
  //cout << "after TPave**" << endl;
  //cout << pt->GetX1NDC() << " " <<  pt->GetY1NDC() << " " << pt->GetX2NDC() << " " <<  pt->GetY2NDC() << endl;*/

  /*TF1 *tqdratfit = new TF1("tqdratfit","pol2",300,9000); //quadratic fit
    tqdratfit->SetParameters(22,0.823,0.000003224);
    tqdratfit->SetLineColor(kBlue);
    centroidsq[i].Fit(tqdratfit,"MRQ");
    centroidsq[i].Draw("*");

    quadcentfitp0.push_back(tqdratfit->GetParameter(0));
    quadcentfitp1.push_back(tqdratfit->GetParameter(1));
    quadcentfitp2.push_back(tqdratfit->GetParameter(2));
    quadcentfitp0err.push_back(tqdratfit->GetParError(0));
    quadcentfitp1err.push_back(tqdratfit->GetParError(1));
    quadcentfitp2err.push_back(tqdratfit->GetParError(2));
    }  
    //write p2 values to file to be used for calibrations
    for(Int_t i = 0; i < quadcentfitp2.size(); i++){
    if(i == 0 || i == 77 || i == 87){
    quadcentfitp2[i] = 0.00000;
    }
    //output_file2 << i << "\t" << quadcentfitp2[i]  << endl;  //write p2 values to file
    }
    c10000->cd();
    c10000->cd();
    c10000->cd();


    //Lit Energy vs channel number ******************************************************************************************************
    for(Int_t i = 0; i < centroid_511channel.size(); i++){
    cout << i << ", 511 = " << centroid_511channel[i] << ", 511error = " << centroid_511channelerr[i] << ", 1274 = " << centroid_1274channel[i] << ", 1274error = " << centroid_1274channelerr[i] << ", 898 = " << centroid_898channel[i] << ", 888error = " << centroid_898channelerr[i] << ", 1836 = " << centroid_1836channel[i] << ", 1836error = " <<  centroid_1836channelerr[i] << ", 3900 = " << centroid_3900channel[i] << ", 3900error = " << centroid_3900channelerr[i] << ", 4400 = " << centroid_4400channel[i] << ", 4400error = " << centroid_4400channelerr[i] << endl;
    }

    for(Int_t i = 0; i < centroid_1836channel.size(); i++){
    dd = 0;
    calibcentroidchannel[i]->cd();
    for(Int_t j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    centroidschannellin[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
    centroidschannellin[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
    centroidschannelquad[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
    centroidschannelquad[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));

    //channellinck[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
    //channellinck[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
    //channelquadck[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
    //channelquadck[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 1){
    centroidschannellin[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
    centroidschannellin[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
    centroidschannelquad[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
    centroidschannelquad[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));

    //channellinck[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
    //channellinck[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
    //channelquadck[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
    //channelquadck[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 2){
    centroidschannellin[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
    centroidschannellin[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
    centroidschannelquad[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
    centroidschannelquad[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));

    //channellinck[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
    //channellinck[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
    //channelquadck[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
    //channelquadck[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 3){
    centroidschannellin[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
    centroidschannellin[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));
    centroidschannelquad[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
    centroidschannelquad[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));

    //channellinck[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
    //channellinck[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));
    //channelquadck[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
    //channelquadck[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));
    }
    //if(j == 4){
    //centroidschannellin[i].SetPoint(dd, centroid_3900channel.at(i), LitEnergies.at(j));
    //centroidschannellin[i].SetPointError(dd,centroid_3900channelerr.at(i), LitEnergiesErr.at(j));
    //centroidschannelquad[i].SetPoint(dd, centroid_3900channel.at(i), LitEnergies.at(j));
    //centroidschannelquad[i].SetPointError(dd,centroid_3900channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 5){
    centroidschannellin[i].SetPoint(dd, centroid_4400channel.at(i), LitEnergies.at(j));
    centroidschannellin[i].SetPointError(dd,centroid_4400channelerr.at(i), LitEnergiesErr.at(j));
    centroidschannelquad[i].SetPoint(dd, centroid_4400channel.at(i), LitEnergies.at(j));
    centroidschannelquad[i].SetPointError(dd,centroid_4400channelerr.at(i), LitEnergiesErr.at(j));

    //channellinck[i].SetPoint(dd, channelcntroids.at(i), LitEnergies.at(j));
    //  channellinck[i].SetPointError(dd,channnelcentroider.at(i), LitEnergiesErr.at(j));
    //channelquadck[i].SetPoint(dd, channelcntroids.at(i), LitEnergies.at(j));
    //channelquadck[i].SetPointError(dd,channnelcentroider.at(i), LitEnergiesErr.at(j));
    }
    dd++;
    }
    centroidschannellin[i].SetMarkerStyle(20);
    centroidschannellin[i].GetXaxis()->SetLimits(200.0,19000.0); 
    centroidschannellin[i].GetHistogram()->SetMinimum(200.0);
    centroidschannellin[i].GetHistogram()->SetMaximum(5200.0);
    centroidschannellin[i].GetXaxis()->SetTitle("Channel Number");
    centroidschannellin[i].GetXaxis()->CenterTitle();
    centroidschannellin[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    centroidschannellin[i].GetYaxis()->CenterTitle();
    centroidschannellin[i].SetTitle(Form("Detectornumber_%d",i));

    TF1 *tglneafit = new TF1("tglneafit","pol1",1500,18000); //linear fit
    tglneafit->SetParameter(0,5.56835);
    tglneafit->SetParameter(1,0.274934);
    centroidschannellin[i].Fit(tglneafit,"MQR");
    tglneafit->SetParameter(tglneafit->GetParameter(0),tglneafit->GetParameter(1));
    centroidschannellin[i].Fit(tglneafit,"MQR");
    centroidschannellin[i].Fit(tglneafit,"MQR");
    centroidschannellin[i].Fit(tglneafit,"MQR");
    tglneafit->SetLineColor(kRed);
    centroidschannellin[i].Draw("AP");
    gPad->Modified();
    gPad->Update();

    TPaveText *st = (TPaveText*)centroidschannellin[i].FindObject("stats"); 
    TF1 *tqdratfit = new TF1("tqdratfit","pol2",1500,18000); //quadratic fit
    tqdratfit->SetParameters(15.67,0.2754,3.595e-7);
    tqdratfit->SetLineColor(kBlue);
    centroidschannelquad[i].Fit(tqdratfit,"MRQ");
    centroidschannelquad[i].Fit(tqdratfit,"MRQ");
    centroidschannelquad[i].Fit(tqdratfit,"MRQ");
    centroidschannelquad[i].Draw("*");

    linchannelfitp0.push_back(tglneafit->GetParameter(0));
    linchannelfitp0err.push_back(tglneafit->GetParError(0));
    linchannelfitp1.push_back(tglneafit->GetParameter(1));
    linchannelfitp1err.push_back(tglneafit->GetParError(1));

    quadchannelfitp0.push_back(tqdratfit->GetParameter(0));
    quadchannelfitp1.push_back(tqdratfit->GetParameter(1));
    quadchannelfitp2.push_back(tqdratfit->GetParameter(2));
    quadchannelfitp0err.push_back(tqdratfit->GetParError(0));
    quadchannelfitp1err.push_back(tqdratfit->GetParError(1));
    quadchannelfitp2err.push_back(tqdratfit->GetParError(2));
    }
    //write p2 values to file to be used for calibrations
    for(Int_t i = 0; i < quadchannelfitp2.size(); i++){
    if(i == 0 || i == 77 || i == 87){
    quadchannelfitp0[i] = 0.00000;
    quadchannelfitp1[i] = 0.00000;
    quadchannelfitp2[i] = 0.00000;
    }
    //output_file2b << i << "\t" << quadchannelfitp2[i]  << endl;  //write p2 values to file
    output_file2b << i << "\t" << quadchannelfitp0[i] << "  " << quadchannelfitp1[i] << "  " << quadchannelfitp2[i]  << endl;  //write p2 values to file
    }
  
    c10000->cd();

    dd = 0;
    for(Int_t i = 0; i < centroid_1836channel.size(); i++){
    dd = 0;
    calibchannelhighE[i]->cd();
    for(Int_t j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    channellinck[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
    channellinck[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
    channelquadck[i].SetPoint(dd, centroid_511channel.at(i), LitEnergies.at(j));
    channelquadck[i].SetPointError(dd,centroid_511channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 1){
    channellinck[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
    channellinck[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
    channelquadck[i].SetPoint(dd, centroid_1274channel.at(i), LitEnergies.at(j));
    channelquadck[i].SetPointError(dd,centroid_1274channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 2){
    channellinck[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
    channellinck[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
    channelquadck[i].SetPoint(dd, centroid_898channel.at(i), LitEnergies.at(j));
    channelquadck[i].SetPointError(dd,centroid_898channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 3){
    channellinck[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
    channellinck[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));
    channelquadck[i].SetPoint(dd, centroid_1836channel.at(i), LitEnergies.at(j));
    channelquadck[i].SetPointError(dd,centroid_1836channelerr.at(i), LitEnergiesErr.at(j));	
    }
    if(j == 4){
    centroidschannellin[i].SetPoint(dd, centroid_3900channel.at(i), LitEnergies.at(j));
    centroidschannellin[i].SetPointError(dd,centroid_3900channelerr.at(i), LitEnergiesErr.at(j));
    centroidschannelquad[i].SetPoint(dd, centroid_3900channel.at(i), LitEnergies.at(j));
    centroidschannelquad[i].SetPointError(dd,centroid_3900channelerr.at(i), LitEnergiesErr.at(j));
    }
    if(j == 5){
    channellinck[i].SetPoint(dd, channelcntroids.at(i), LitEnergies.at(j));
    channellinck[i].SetPointError(dd,channnelcentroider.at(i), LitEnergiesErr.at(j));
    channelquadck[i].SetPoint(dd, channelcntroids.at(i), LitEnergies.at(j));
    channelquadck[i].SetPointError(dd,channnelcentroider.at(i), LitEnergiesErr.at(j));
    }
    dd++;
    }
    channellinck[i].SetMarkerStyle(20);
    channellinck[i].GetXaxis()->SetLimits(200.0,19000.0); 
    channellinck[i].GetHistogram()->SetMinimum(200.0);
    channellinck[i].GetHistogram()->SetMaximum(5200.0);
    channellinck[i].GetXaxis()->SetTitle("Channel Number");
    channellinck[i].GetXaxis()->CenterTitle();
    channellinck[i].GetYaxis()->SetTitle("Literature Energy (keV)");
    channellinck[i].GetYaxis()->CenterTitle();
    channellinck[i].SetTitle(Form("Detectornumber_%d",i));

    TF1 *tglneafit = new TF1("tglneafit","pol1",1500,18000); //linear fit
    tglneafit->SetParameter(0,5.56835);
    tglneafit->SetParameter(1,0.274934);
    channellinck[i].Fit(tglneafit,"MQR");
    tglneafit->SetParameter(tglneafit->GetParameter(0),tglneafit->GetParameter(1));
    channellinck[i].Fit(tglneafit,"MQR");
    channellinck[i].Fit(tglneafit,"MQR");
    channellinck[i].Fit(tglneafit,"MQR");
    tglneafit->SetLineColor(kRed);
    channellinck[i].Draw("AP");
    gPad->Modified();
    gPad->Update();

    TPaveText *st = (TPaveText*)channellinck[i].FindObject("stats"); 
    TF1 *tqdratfit = new TF1("tqdratfit","pol2",1500,18000); //quadratic fit
    tqdratfit->SetParameters(15.67,0.2754,3.595e-7);
    tqdratfit->SetLineColor(kBlue);
    channelquadck[i].Fit(tqdratfit,"MRQ");
    channelquadck[i].Fit(tqdratfit,"MRQ");
    channelquadck[i].Fit(tqdratfit,"MRQ");
    channelquadck[i].Draw("*");

    channelp0.push_back(tqdratfit->GetParameter(0));
    channelp1.push_back(tqdratfit->GetParameter(1));
    channelp2.push_back(tqdratfit->GetParameter(2));
    //cout << i << "  " << tqdratfit->GetParameter(0) << "  " << tqdratfit->GetParameter(1) << "  " << tqdratfit->GetParameter(2) << endl;
    //cout << "params for det " << i << "  " << tqdratfit->GetParameter(0) << "  " << tqdratfit->GetParameter(1) << "  " << tqdratfit->GetParameter(2) << endl;
    }  
    //read and edit calib_ideal 
    vector<Double_t> calibslowoffsetvec,calibslowlinvec,caliboffsetvec,calibfastvec;
    ifstream calibidealfile("/home/kta38/lansce/CJP/DANCE_Analysis_2020/calib_ideal_2018_origcopy.dat");
    string calibline;
    while (getline(calibidealfile,calibline)){
    istringstream ss(calibline);
    string calibslowoffset;
    string calibslowlin;  
    string calibfastoffset;  
    string calibfastlin;
    ss >> calibslowoffset;
    ss >> calibslowoffset;
    ss >> calibslowlin;
    ss >> calibfastoffset;
    ss >> calibfastoffset;
    ss >> calibfastlin;
    calibslowoffsetvec.push_back(atof(calibslowoffset.c_str()));
    calibslowlinvec.push_back(atof(calibslowlin.c_str()));
    caliboffsetvec.push_back(atof(calibfastoffset.c_str()));
    calibfastvec.push_back(atof(calibfastlin.c_str()));
    //cout << "calib_ideal " << calibslowoffset << " " << calibslowlin << " " << calibfastoffset << " " << calibfastlin << endl;
    }*/

  /*for(Int_t i = 0; i < caliboffsetvec.size(); i++){ //************************************************************************ quadratic parameter************
    if(i == 0 || i == 77 || i == 87 || i >= 162){
    channelp0[i] = 0.;
    channelp1[i] = 0.;
    channelp2[i] = 0.;
    }
    output_file2c << i << "\t" << channelp0[i] << " " << channelp1[i] << " " << channelp2[i]  << endl;
    //calibideal_tutu << i << "\t" << channelp0[i] << " " << channelp1[i] << " " << channelp2[i] << " " << caliboffsetvec[i] << " " << calibfastvec[i] << endl;
    //calibideal_tutu << i << " " << channelp0[i] << " " << channelp1[i] << " " << channelp2[i] << " " << caliboffsetvec[i] << " " << calibfastvec[i] << endl;
    //cout << i << " " << channelp0[i] << "  " << channelp1[i] << "  " << channelp2[i] << "  " << caliboffsetvec[i] << " " << calibfastvec[i] << endl;
    calibideal_tutu << i << " " << calibslowoffsetvec[i] << " " << calibslowlinvec[i] << " " << channelp2[i] << " " << caliboffsetvec[i] << " " << calibfastvec[i] << endl;
    cout << i << " " << calibslowoffsetvec[i] << " " << calibslowlinvec[i] << " " << channelp2[i] << " " << caliboffsetvec[i] << " " << calibfastvec[i] << endl;
    }*/  
 
  c10000->cd();
  

  /*/fit detectors linear and quadratic together
    c22->cd();
    for(int i = 0; i < centroid_3900.size(); i++){ 
    cc = 0;
    if(i != 0){
    if(i != 77){
    if(i != 87){
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    CentroidCalibration1->SetPoint(cc, e511.at(i), LitEnergies.at(j));
    //CentroidCalibration1->SetPointError(cc, e511er.at(i), LitEnergiesErr.at(j));
    CentroidCalibration2->SetPoint(cc, e511.at(i), LitEnergies.at(j));
    //CentroidCalibration2->SetPointError(cc, e511er.at(i), LitEnergiesErr.at(j));
    }
    else if(j == 1){
    CentroidCalibration1->SetPoint(cc, e1274.at(i), LitEnergies.at(j));
    //CentroidCalibration1->SetPointError(cc, e1274er.at(i), LitEnergiesErr.at(j));
    CentroidCalibration2->SetPoint(cc, e1274.at(i), LitEnergies.at(j));
    //CentroidCalibration2->SetPointError(cc, e1274er.at(i), LitEnergiesErr.at(j));
    }
    else if(j == 2){
    CentroidCalibration1->SetPoint(cc, e898.at(i), LitEnergies.at(j));
    //CentroidCalibration1->SetPointError(cc, e898er.at(i), LitEnergiesErr.at(j));
    CentroidCalibration2->SetPoint(cc, e898.at(i), LitEnergies.at(j));
    //CentroidCalibration2->SetPointError(cc, e898er.at(i), LitEnergiesErr.at(j));
    }
    else if(j == 3){
    CentroidCalibration1->SetPoint(cc, e1836.at(i), LitEnergies.at(j));
    //CentroidCalibration1->SetPointError(cc, e1836er.at(i), LitEnergiesErr.at(j));
    CentroidCalibration2->SetPoint(cc, e1836.at(i), LitEnergies.at(j));
    //CentroidCalibration2->SetPointError(cc, e1836er.at(i), LitEnergiesErr.at(j));
    }
    else if(j == 4){
    CentroidCalibration1->SetPoint(cc, e3900.at(i), LitEnergies.at(j));
    //CentroidCalibration1->SetPointError(cc, e3900er.at(i), LitEnergiesErr.at(j));
    CentroidCalibration2->SetPoint(cc, e3900.at(i), LitEnergies.at(j));
    //CentroidCalibration2->SetPointError(cc, e3900er.at(i), LitEnergiesErr.at(j));
    }
    else if(j == 5){
    CentroidCalibration1->SetPoint(cc, e4400.at(i), LitEnergies.at(j));
    //CentroidCalibration1->SetPointError(cc, e4400er.at(i), LitEnergiesErr.at(j));
    CentroidCalibration2->SetPoint(cc, e4400.at(i), LitEnergies.at(j));
    //CentroidCalibration2->SetPointError(cc, e4400er.at(i), LitEnergiesErr.at(j));
    }
    cc++;
    }
    }
    }
    }
    }
    //gPad->Modified();
    //CentroidCalibration1->SetMarkerStyle(20);
    CentroidCalibration1->GetXaxis()->SetLimits(200.0,10000.0); 
    CentroidCalibration1->GetHistogram()->SetMinimum(200.0);
    CentroidCalibration1->GetHistogram()->SetMaximum(10000.0);
    CentroidCalibration1->GetXaxis()->SetTitle("Centroid (keV)");
    CentroidCalibration1->GetXaxis()->CenterTitle();
    CentroidCalibration1->GetYaxis()->SetTitle("Literature Energy values (keV)");
    CentroidCalibration1->GetYaxis()->CenterTitle();
    TF1 *tglneafullfit = new TF1("tglneafullfit","pol1",300,9000); //linear fit
    tglneafullfit->SetLineColor(kRed);
    tglneafullfit->SetParameter(0,10.0886);
    tglneafullfit->SetParameter(1,1.00144);
    CentroidCalibration1->Fit(tglneafullfit,"MQR");
    CentroidCalibration1->Draw("AP*"); //
    c22->Update();
    TPaveText *fitstats = (TPaveText*)CentroidCalibration1->FindObject("stats");
    TF1 *tqdratfullfit = new TF1("tqdratfullfit","pol2",300,9000); //quadratic fit
    tqdratfullfit->SetLineColor(kBlue);
    CentroidCalibration2->Fit(tqdratfullfit,"MQR");
    CentroidCalibration2->Draw("");
    gPad->Modified();

    c10000->cd();

    //fit detectors together
    c20->cd();
    for(int i = 0; i < centroid_511.size(); i++){ 
    if(i != 0){
    if(i != 77){
    if(i != 87){
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    TotalCalibration->SetPoint(k, centroid_511.at(i), LitEnergies.at(j));
    //cout << " number of loops " << k << ", centroid = " << centroid_511[i] << endl;
    }
    else if(j == 1){
    TotalCalibration->SetPoint(k, centroid_1274.at(i), LitEnergies.at(j));
    }
    else if(j == 2){
    TotalCalibration->SetPoint(k, centroid_898.at(i), LitEnergies.at(j));
    }
    else if(j == 3){
    TotalCalibration->SetPoint(k, centroid_1836.at(i), LitEnergies.at(j));
    }
    else if(j == 4){
    TotalCalibration->SetPoint(k, centroid_3900.at(i), LitEnergies.at(j));
    }
    else if(j == 5){
    TotalCalibration->SetPoint(k, centroid_4400.at(i), LitEnergies.at(j));
    }
    k = k + 1;
    }
    }
    }
    }
    }
    gPad->Modified();
    TotalCalibration->SetMarkerStyle(20);
    TotalCalibration->Draw("AP");
    TotalCalibration->GetXaxis()->SetTitle("Channel Number");
    TotalCalibration->GetXaxis()->CenterTitle();
    TotalCalibration->GetYaxis()->SetTitle("Literature Energy values (keV)");
    TotalCalibration->GetYaxis()->CenterTitle();
    //fit TGraph linear
    TF1 *tgraphlinfit = new TF1("tgraphlinfit",linearbkgnd, 40,450,2); //linear fit
    TotalCalibration->Fit(tgraphlinfit,"MRQ");
    gPad->Update();

    c21->cd();
    for(int i = 0; i < centroid_511.size(); i++){ 
    if(i != 0){
    if(i != 77){
    if(i != 87){
    for(int j = 0; j < LitEnergies.size(); j++){
    if(j == 0){
    TotalCalibrationclone->SetPoint(l, centroid_511.at(i), LitEnergies.at(j));
    }
    else if(j == 1){
    TotalCalibrationclone->SetPoint(l, centroid_1274.at(i), LitEnergies.at(j));
    }
    else if(j == 2){
    TotalCalibrationclone->SetPoint(l, centroid_898.at(i), LitEnergies.at(j));
    }
    else if(j == 3){
    TotalCalibrationclone->SetPoint(l, centroid_1836.at(i), LitEnergies.at(j));
    }
    else if(j == 4){
    TotalCalibrationclone->SetPoint(l, centroid_3900.at(i), LitEnergies.at(j));
    }
    else if(j == 5){
    TotalCalibrationclone->SetPoint(l, centroid_4400.at(i), LitEnergies.at(j));
    }
    l = l + 1;
    }
    }
    }
    }
    }
    gPad->Modified();
    TotalCalibrationclone->SetMarkerStyle(20);
    TotalCalibrationclone->Draw("AP");
    TotalCalibrationclone->GetXaxis()->SetTitle("Channel Number");
    TotalCalibrationclone->GetXaxis()->CenterTitle();
    TotalCalibrationclone->GetYaxis()->SetTitle("Literature Energy values (keV)");
    TotalCalibrationclone->GetYaxis()->CenterTitle();
    //fit TGraph quadratic
    TF1 * tgraphqfit = new TF1("tgraphqfit", quadraticbkgnd, 40,450,3); //quad fit
    TotalCalibrationclone->Fit(tgraphqfit,"MRQ");
    gPad->Update();

    c10000->cd();

    for(Int_t i = 0; i < centroid4400afquadr.size(); i++){
    cout << "For detector "<< i << ", centroids before = " << centroid4400bfquadr[i] << ", centroids after = " << centroid4400afquadr[i] << endl;
    }

    //before and after quadratic calibration *****************************************************************************************************
    //before quadratic calib 
    c98->cd();
    for(Int_t i = 0; i < centroid511bfquad.size(); i++){
    if(i != 0){
    if(i != 77){
    if(i != 87){
    quadcalib_before511->SetPoint(quadcalib_before511->GetN(), 1000*centroid511bfquad.at(i), i);
    quadcalib_before1274->SetPoint(quadcalib_before1274->GetN(), 1000*centroid1274bfquad.at(i), i);
    quadcalib_before898->SetPoint(quadcalib_before898->GetN(), 1000*centroid898bfquad.at(i), i);
    quadcalib_before1836->SetPoint(quadcalib_before1836->GetN(), 1000*centroid1836bfquad.at(i), i);
    //quadcalib_before3900->SetPoint(quadcalib_before3900->GetN(), 1000*centroid3900bfquad.at(i), i);
    //quadcalib_before4400->SetPoint(quadcalib_before4400->GetN(), 1000*centroid4400bfquad.at(i), i);
    quadcalib_before4400->SetPoint(quadcalib_before4400->GetN(), 1000*centroid4400bfquadr.at(i), i);
    }
    }
    }
    }
    quadcalib_before511->SetMarkerStyle(20);
    quadcalib_before1274->SetMarkerStyle(20);
    quadcalib_before898->SetMarkerStyle(20);
    quadcalib_before1836->SetMarkerStyle(20);
    quadcalib_before3900->SetMarkerStyle(20);
    quadcalib_before4400->SetMarkerStyle(20);
    TMultiGraph  *mf  = new TMultiGraph();
    mf->Add(quadcalib_before511);
    mf->Add(quadcalib_before1274);
    mf->Add(quadcalib_before898);
    mf->Add(quadcalib_before1836);
    //mf->Add(quadcalib_before3900);
    mf->Add(quadcalib_before4400);
    mf->SetTitle("Linear Calibration");
    mf->GetXaxis()->SetTitle("Centroids");
    mf->GetXaxis()->CenterTitle();
    mf->GetYaxis()->SetTitle("Detector Number");
    mf->GetYaxis()->CenterTitle();
    mf->GetXaxis()->SetLimits(200,5000); 
    mf->GetHistogram()->SetMinimum(0);
    mf->GetHistogram()->SetMaximum(165);
    mf->Draw("AP");

    c10000->cd();

    //after quadratic calib
    c99->cd();
    for(Int_t i = 0; i < centroid511quad.size(); i++){
    if(i != 0){
    if(i != 77){
    if(i != 87){
    quadcalib_after511->SetPoint(quadcalib_after511->GetN(), 1000*centroid511quad.at(i), i);
    quadcalib_after1274->SetPoint(quadcalib_after1274->GetN(), 1000*centroid1274quad.at(i), i);
    quadcalib_after898->SetPoint(quadcalib_after898->GetN(), 1000*centroid898quad.at(i), i);
    quadcalib_after1836->SetPoint(quadcalib_after1836->GetN(), 1000*centroid1836quad.at(i), i);
    //quadcalib_after3900->SetPoint(quadcalib_after3900->GetN(), 1000*centroid3900quad.at(i), i);
    //quadcalib_after4400->SetPoint(quadcalib_after4400->GetN(), 1000*centroid4400quad.at(i), i);
    quadcalib_after4400->SetPoint(quadcalib_after4400->GetN(), 1000*centroid4400afquadr.at(i), i);
    }
    }
    }
    }
    quadcalib_after511->SetMarkerStyle(20);
    quadcalib_after1274->SetMarkerStyle(20);
    quadcalib_after898->SetMarkerStyle(20);
    quadcalib_after1836->SetMarkerStyle(20);
    //quadcalib_after3900->SetMarkerStyle(20);
    quadcalib_after4400->SetMarkerStyle(20);
    TMultiGraph  *mg  = new TMultiGraph();
    mg->Add(quadcalib_after511);
    mg->Add(quadcalib_after1274);
    mg->Add(quadcalib_after898);
    mg->Add(quadcalib_after1836);
    //mg->Add(quadcalib_after3900);
    mg->Add(quadcalib_after4400);
    mg->SetTitle("Quadratic Calibration");
    mg->GetXaxis()->SetTitle("Centroids");
    mg->GetXaxis()->CenterTitle();
    mg->GetYaxis()->SetTitle("Detector Number");
    mg->GetYaxis()->CenterTitle();
    mg->GetXaxis()->SetLimits(200,5000); 
    mg->GetHistogram()->SetMinimum(0);
    mg->GetHistogram()->SetMaximum(165);
    mg->Draw("AP");

    //before and after
    c100->cd();
    quadcalib_before511clone = (TGraph*)quadcalib_before511->Clone(); quadcalib_before511clone->SetMarkerColor(kRed);
    quadcalib_before1274clone = (TGraph*)quadcalib_before1274->Clone(); quadcalib_before1274clone->SetMarkerColor(kRed);
    quadcalib_before898clone = (TGraph*)quadcalib_before898->Clone(); quadcalib_before898clone->SetMarkerColor(kRed);
    quadcalib_before1836clone = (TGraph*)quadcalib_before1836->Clone(); quadcalib_before1836clone->SetMarkerColor(kRed);
    //quadcalib_before3900clone = (TGraph*)quadcalib_before3900->Clone(); quadcalib_before3900clone->SetMarkerColor(kRed); //uncommented 11/18/2021
    quadcalib_before4400clone = (TGraph*)quadcalib_before4400->Clone(); quadcalib_before4400clone->SetMarkerColor(kRed);
    TMultiGraph  *mh  = new TMultiGraph();
    mh->Add(quadcalib_before511clone);
    mh->Add(quadcalib_before1274clone);
    mh->Add(quadcalib_before898clone);
    mh->Add(quadcalib_before1836clone);
    //mh->Add(quadcalib_before3900clone);
    mh->Add(quadcalib_before4400clone);
    mh->Add(quadcalib_after511);
    mh->Add(quadcalib_after1274);
    mh->Add(quadcalib_after898);
    mh->Add(quadcalib_after1836);
    //mh->Add(quadcalib_after3900);
    mh->Add(quadcalib_after4400);
    mh->SetTitle("Linear (Red) and Quadratic (Black) Calibrations");
    mh->GetXaxis()->SetTitle("Centroids");
    mh->GetXaxis()->CenterTitle();
    mh->GetYaxis()->SetTitle("Detector Number");
    mh->GetYaxis()->CenterTitle();
    mh->GetXaxis()->SetLimits(200,5000); 
    mh->GetHistogram()->SetMinimum(0);
    mh->GetHistogram()->SetMaximum(165);
    mh->Draw("AP");*/

  //*******************Multi-Step Cascade
  TH3D *Cd114,*Cd113,*Cd112,*Cd111,*Cd110,*Pb208hist;
  vector<TH3D*> Cd114_raw,Cd113_raw,Cd112_raw,Cd111_raw,Cd110_raw,Pb208_raw,Cd114_clean,Cd113_clean,Cd112_clean,Cd111_clean,Cd110_clean;
  TH3D *hEn_Ecl_MPb,*hEn_Ecl_M2Pb,*hEn_Ecl_M3Pb,*hEn_Ecl_M420Pb;
  TH2D *hEcl_En_Pb,*hEcl_En_Pb2,*hEcl_En_Pb3,*hEcl_En_Pb420;
  //vector<TH2D*> Pb208_Ecl_En;
  
  //the scaling factors were obtained from running the Lansce_Analysis code: to get the factors needed to scale say 112 and 113 to 114, we run the code with 114 as the
  //primary nucleus and 112 and 113 as the secondary nucleus, and so on....
  Double_t scaling110to114 = 0.002144290,scaling111to114 = 0.00516102,scaling112to114 = 0.01797200, scaling113to114 = 0.296966000;
  Double_t scaling110to113 = 8.05181e-06,scaling111to113 = 1.5818e-05,scaling112to113 = 0.00118055, scaling114to113 = 0.000473602; 
  Double_t scaling110to112 = 0.000679070,scaling111to112 = 0.00248153,scaling113to112 = 0.07776830, scaling114to112 = 0.001103860;
  Double_t scaling110to111 = 0.006648480,scaling112to111 = 0.02856490,scaling113to111 = 0.09491350, scaling114to111 = 0.001924610;
  Double_t scaling111to110 = 0.010783700,scaling112to110 = 0.01857280,scaling113to110 = 0.06794950, scaling114to110 = 0.001566270;

  vector<Double_t> ba_low = {7.5}, ba_high = {9.5}; //vector<Double_t> ba_low = {7.5,7.5}, ba_high = {9.5,8.6};
  //vector<TH3D*> Cd114_allsub,Pb208_Cd114;
  cout << endl << "Read histograms from root files" << endl;
  //raw Cd histograms
  for(Int_t i = 0; i < 6; i++){
    TH3D *Cd114raw = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));
    //Cd114raw->SetNameTitle(Form("Cd114_En_Ecl_Mcl_esum%d",i),Form("Cd114_En_Ecl_Mcl_esum%d",i));
    Cd114raw->SetName(Form("Cd114_En_Ecl_Mcl_esum%d",i));
    Cd114_raw.push_back(Cd114raw);
  }
  for(Int_t i = 0; i < 6; i++){
    TH3D *Cd113raw = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i));
    //Cd113raw->SetNameTitle(Form("Cd113_En_Ecl_Mcl_esum%d",i),Form("Cd113_En_Ecl_Mcl_esum%d",i));
    Cd113raw->SetName(Form("Cd113_En_Ecl_Mcl_esum%d",i));
    Cd113_raw.push_back(Cd113raw);
  }
  for(Int_t i = 0; i < 6; i++){
    TH3D *Cd112raw = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));
    //Cd112raw->SetNameTitle(Form("Cd112_En_Ecl_Mcl_esum%d",i),Form("Cd112_En_Ecl_Mcl_esum%d",i));
    Cd112raw->SetName(Form("Cd112_En_Ecl_Mcl_esum%d",i));
    Cd112_raw.push_back(Cd112raw);
  }
  for(Int_t i = 0; i < 6; i++){
    TH3D *Cd111raw = (TH3D*)file_Cd111->Get(Form("En_Ecl_Mcl_esum%d",i));     ////
    //Cd111raw->SetNameTitle(Form("Cd111_En_Ecl_Mcl_esum%d",i),Form("Cd111_En_Ecl_Mcl_esum%d",i));
    Cd111raw->SetName(Form("Cd111_En_Ecl_Mcl_esum%d",i));
    Cd111_raw.push_back(Cd111raw);
  }
  for(Int_t i = 0; i < 6; i++){
    TH3D *Cd110raw = (TH3D*)file_Cd110->Get(Form("En_Ecl_Mcl_esum%d",i));     ////
    //Cd110raw->SetNameTitle(Form("Cd110_En_Ecl_Mcl_esum%d",i),Form("Cd110_En_Ecl_Mcl_esum%d",i));
    Cd110raw->SetName(Form("Cd110_En_Ecl_Mcl_esum%d",i));
    Cd110_raw.push_back(Cd110raw);
  }

  //raw Pb 208 histograms
  for(Int_t i = 0; i < 6; i++){
    Pb208hist = (TH3D*)f9->Get(Form("En_Ecl_Mcl_esum%d",i));
    Pb208hist->SetNameTitle(Form("Pb208_En_Ecl_Mcl_esum%d",i),Form("Pb208_En_Ecl_Mcl_esum%d",i));
    Pb208_raw.push_back(Pb208hist);
  }
   
  cout << endl <<"subtract Cd background from MSC (En_Ecl_Mcl_esum gated hists)" << endl;
  //subtracting individual isotopes from "primary" 
  //cleaning 114
  for(Int_t i = 0; i < 6; i++){
    /*Cd114 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));
      Cd114->SetNameTitle(Form("Cd114_En_Ecl_Mcl_esum%d_Cd_bkgd_sub",i),Form("Cd114_En_Ecl_Mcl_esum%d_Cd_bkgd_sub",i));
      Cd113 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i)); 
      Cd112 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));
      //Cd111 = (TH3D*)file_Cd111->Get(Form("En_Ecl_Mcl_esum%d",i));
      //Cd110 = (TH3D*)file_Cd110->Get(Form("En_Ecl_Mcl_esum%d",i));
      Cd114->Add(Cd113, -scaling113to114);
      Cd114->Add(Cd112, -scaling112to114);
      //Cd114->Add(Cd111, -scaling111to114);
      //Cd114->Add(Cd110, -scaling110to114);  
      Cd114_clean.push_back(Cd114);*/

    Cd114 = (TH3D*)Cd114_raw[i]->Clone();
    //Cd114->SetNameTitle(Form("Cd114_En_Ecl_Mcl_esum%d_Cd_bkgd_sub",i),Form("Cd114_En_Ecl_Mcl_esum%d_Cd_bkgd_sub",i));
    Cd114->SetName(Form("Cd114_En_Ecl_Mcl_esum%d_Cd_bkgd_sub",i));
    Cd112 = (TH3D*)Cd112_raw[i]->Clone();
    Cd113 = (TH3D*)Cd113_raw[i]->Clone();

    Cd114->Add(Cd112, -scaling112to114);
    Cd114->Add(Cd113, -scaling113to114);
    Cd114_clean.push_back(Cd114);
  }
  /*/cleaning 113
    for(Int_t i = 0; i < 6; i++){
    Cd114 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd113 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i)); 
    Cd112 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd111 = (TH3D*)file_Cd111->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd110 = (TH3D*)file_Cd110->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd113->Add(Cd114, -scaling114to113);
    Cd113->Add(Cd112, -scaling112to113);
    Cd113->Add(Cd111, -scaling111to113);
    Cd113->Add(Cd110, -scaling110to113);
    Cd113_clean.push_back(Cd113);
    }
    //cleaning 112
    for(Int_t i = 0; i < 6; i++){
    Cd114 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd113 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i)); 
    Cd112 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd111 = (TH3D*)file_Cd111->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd110 = (TH3D*)file_Cd110->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd112->Add(Cd114, -scaling114to112);
    Cd112->Add(Cd113, -scaling113to112);
    Cd112->Add(Cd111, -scaling111to112);
    Cd112->Add(Cd110, -scaling110to112);
    Cd112_clean.push_back(Cd112);
    }
    //cleaning 111
    for(Int_t i = 0; i < 6; i++){
    Cd114 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd113 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i)); 
    Cd112 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd111 = (TH3D*)file_Cd111->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd110 = (TH3D*)file_Cd110->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd111->Add(Cd114, -scaling114to111);
    Cd111->Add(Cd113, -scaling113to111);
    Cd111->Add(Cd112, -scaling112to111);
    Cd111->Add(Cd110, -scaling110to111);
    Cd111_clean.push_back(Cd111);
    }
    //cleaning 110
    for(Int_t i = 0; i < 6; i++){
    Cd114 = (TH3D*)f4->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd113 = (TH3D*)f5->Get(Form("En_Ecl_Mcl_esum%d",i)); 
    Cd112 = (TH3D*)f6->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd111 = (TH3D*)file_Cd111->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd110 = (TH3D*)file_Cd110->Get(Form("En_Ecl_Mcl_esum%d",i));
    Cd110->Add(Cd114, -scaling114to110);
    Cd110->Add(Cd113, -scaling113to110);
    Cd110->Add(Cd112, -scaling112to110);
    Cd110->Add(Cd111, -scaling111to110);
    Cd110_clean.push_back(Cd110);
    }*/
 
  //make vector of 3D hist
  vector<vector<TH3D*>> Cd114_allsub,Pb208_Cd114, Cd114_3Dallmult, Cd114_3Dmult2, Cd114_3Dmult3, Cd114_3Dmult420;
  vector<vector<TH2D*>> Cd114_2Dallmult, Cd114_2Dmult2, Cd114_2Dmult3, Cd114_2Dmult420;
 
  Cd114_allsub.resize(ba_low.size());
  Pb208_Cd114.resize(ba_low.size());

  Cd114_3Dallmult.resize(ba_low.size());
  Cd114_3Dmult2.resize(ba_low.size());
  Cd114_3Dmult3.resize(ba_low.size());
  Cd114_3Dmult420.resize(ba_low.size());

  Cd114_2Dallmult.resize(ba_low.size());
  Cd114_2Dmult2.resize(ba_low.size());
  Cd114_2Dmult3.resize(ba_low.size());
  Cd114_2Dmult420.resize(ba_low.size());
  
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    Cd114_allsub[barange].resize(Cd114_clean.size());
    Pb208_Cd114[barange].resize(Cd114_clean.size());

    Cd114_3Dallmult[barange].resize(Cd114_clean.size());
    Cd114_3Dmult2[barange].resize(Cd114_clean.size());
    Cd114_3Dmult3[barange].resize(Cd114_clean.size());
    Cd114_3Dmult420[barange].resize(Cd114_clean.size());
    
    Cd114_2Dallmult[barange].resize(Cd114_clean.size());
    Cd114_2Dmult2[barange].resize(Cd114_clean.size());
    Cd114_2Dmult3[barange].resize(Cd114_clean.size());
    Cd114_2Dmult420[barange].resize(Cd114_clean.size());
  }
  
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int num = 0; num < Cd114_clean.size(); num++){
      Cd114_allsub[barange][num] = new TH3D();
      Pb208_Cd114[barange][num] = new TH3D();

      Cd114_3Dallmult[barange][num] = new TH3D();
      Cd114_3Dmult2[barange][num] = new TH3D();
      Cd114_3Dmult3[barange][num] = new TH3D();
      Cd114_3Dmult420[barange][num] = new TH3D();

      Cd114_2Dallmult[barange][num] = new TH2D();
      Cd114_2Dmult2[barange][num] = new TH2D();
      Cd114_2Dmult3[barange][num] = new TH2D();
      Cd114_2Dmult420[barange][num] = new TH2D();
    }
  }
 
  cout << "Now subtract scatter background for every neutron energy bin and each multiplicity from MSC (En_Ecl_Mcl_esum gated hists)" << endl;
  //make vector of 3D hist
  /*for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    Double_t lowf = trunc(ba_low[barange]);
    Double_t lowdiff = ba_low[barange] - lowf;
    Double_t lows = 10 * lowdiff;
    Double_t highf = trunc(ba_high[barange]);
    Double_t highdiff = ba_high[barange] - highf;
    Double_t highs = 10 * highdiff;

    for(int num = 0; num < Cd114_clean.size(); num++){
    //Cd114_allsub[barange][num] = (TH3D*)Cd114_clean[num]->Clone(Form("Cd114_En_Ecl_Mcl_esum%d_%gpt%g_%gpt%g_MeV",num,lowf,lows,highf,highs));
    //Pb208_Cd114[barange][num] = (TH3D*)Pb208_raw[num]->Clone(Form("Pb208_En_Ecl_Mcl_esum%d_%gpt%g_%gpt%g_MeV",num,lowf,lows,highf,highs));
    Cd114_allsub[barange][num] = (TH3D*)Cd114_clean[num]->Clone();
    Cd114_allsub[barange][num]->SetName(Form("Cd114_En_Ecl_Mcl_esum%d_%gpt%g_%gpt%g_MeV_all_bkgd_sub",num,lowf,lows,highf,highs));
    Pb208_Cd114[barange][num] = (TH3D*)Pb208_raw[num]->Clone();
    Pb208_Cd114[barange][num]->SetName(Form("Pb208_En_Ecl_Mcl_esum%d_%gpt%g_%gpt%g_MeV",num,lowf,lows,highf,highs));

    for(int mult = 0; mult < Cd114_clean[1]->GetNbinsZ(); mult++){ 
    vector<Double_t> scaling_array = subtractpb(Cd114_allsub[barange][num],Pb208_Cd114[barange][num],mult,mult+1,ba_low[barange],ba_high[barange]);
    for(Int_t k = 0; k < scaling_array.size(); k++){
    if(-10000000 < scaling_array[k] && scaling_array[k] < 10000000 ){
    for(Int_t j = 0; j < Pb208_Cd114[barange][num]->GetNbinsY(); j++){
    Int_t binconttemp = Pb208_Cd114[barange][num]->GetBinContent(k,j,mult+1);
    Pb208_Cd114[barange][num]->SetBinContent(k,j,mult+1,scaling_array[k]*binconttemp);
	      
    //checking a specific bin to see if the scaling is right; is the right bin been scaled with the correct scaling factor?	
    //if(barange == 0 && (mult+1) ==2 && k == 900 && j == 62){
    //Double_t binconcheck = Pb208_Cd114[barange][num]->GetBinContent(k,j,mult+1);
    //	Double_t binconcheckscaled = Pb208_Cd114[barange][num]->GetBinContent(k,j,mult+1);
    //Double_t bincontprim = Cd114_allsub[barange][num]->GetBinContent(k,j,mult+1);
    //cout << "prim_unsub bincont = " << bincontprim <<", unscaled bincont = " <<binconcheck<< ", scaled_bincont = "<<binconcheckscaled<<", scale factor at " << k << " = " << scaling_array[k] << endl;
    //}
    }
    }
    }
    }
    Cd114_allsub[barange][num]->GetZaxis()->SetRangeUser(0,10);
    Pb208_Cd114[barange][num]->GetZaxis()->SetRangeUser(0,10);
    Cd114_allsub[barange][num]->Add(Pb208_Cd114[barange][num],-1);
    }
    }
  
    cout << "make projections for various multiplicities" << endl;
    //make projections for various multiplicities
    for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int num = 0; num < Cd114_clean.size(); num++){
    //hEn_Ecl_M = (TH3D*)Cd114_allsub[barange][num];
    hEn_Ecl_M = (TH3D*)Cd114_allsub[barange][num]->Clone();
    //hEn_Ecl_M2 = (TH3D*)hEn_Ecl_M->Clone();
    hEn_Ecl_M2 = (TH3D*)Cd114_allsub[barange][num]->Clone();
    hEn_Ecl_M3 = (TH3D*)hEn_Ecl_M->Clone();
    hEn_Ecl_M420 = (TH3D*)hEn_Ecl_M->Clone();

    //cout << "Before multiplicity cut, Number of Xbins Cd = " << hEn_Ecl_M->GetNbinsX() << ", Ybins = " << hEn_Ecl_M->GetNbinsY() << ", Zbins = " << hEn_Ecl_M->GetNbinsZ() << endl;

    //Int_t mlt0bin = hEn_Ecl_M->GetZaxis()->FindBin(0);
    Int_t mlt2bin = hEn_Ecl_M->GetZaxis()->FindBin(2);
    Int_t mlt3bin = hEn_Ecl_M->GetZaxis()->FindBin(3);
    Int_t mlt4bin = hEn_Ecl_M->GetZaxis()->FindBin(4);
    Int_t mlt20bin = hEn_Ecl_M->GetZaxis()->FindBin(10);

    //hEn_Ecl_M->GetZaxis()->SetRangeUser(0,20);
    //hEcl_En = (TH2D*)hEn_Ecl_M->Project3D(Form("yx%d_M%d_%d",num,1,20)); /all multiplicities
    hEn_Ecl_M2->GetZaxis()->SetRange(mlt2bin,mlt2bin);                  //multiplicity 2
    hEcl_En2 = (TH2D*)hEn_Ecl_M2->Project3D(Form("yx%d_M%d",num,2));
    hEn_Ecl_M3->GetZaxis()->SetRange(mlt3bin,mlt3bin);                  //multiplicity 3
    hEcl_En3 = (TH2D*)hEn_Ecl_M3->Project3D(Form("yx%d_M%d",num,3));
    hEn_Ecl_M420->GetZaxis()->SetRange(mlt4bin,mlt20bin);               //multiplicities 4 to 20
    hEcl_En420 = (TH2D*)hEn_Ecl_M420->Project3D(Form("yx%d_M%d_%d",num,4,10));
    hEn_Ecl_M->GetZaxis()->SetRangeUser(0,10);
    hEcl_En = (TH2D*)hEn_Ecl_M->Project3D(Form("yx%d_M%d_%d",num,1,10)); //all multiplicities

    //Cd114_3Dallmult[barange][num] = hEn_Ecl_M; 
    //Cd114_3Dmult2[barange][num] = hEn_Ecl_M2;
    //Cd114_3Dmult3[barange][num] = hEn_Ecl_M3;
    //Cd114_3Dmult420[barange][num] = hEn_Ecl_M420;

    //Cd114_2Dallmult[barange][num] = hEcl_En; 
    //Cd114_2Dmult2[barange][num] = hEcl_En2;
    //Cd114_3Dmult3[barange][num] = hEcl_En3;
    //Cd114_3Dmult420[barange][num] = hEcl_En420;

    Cd114_En_Ecl_Mcl.push_back(hEn_Ecl_M);
    Cd114_Ecl_En.push_back(hEcl_En);
    Cd114_En_Ecl_Mult2.push_back(hEn_Ecl_M2);
    Cd114_Ecl_En2.push_back(hEcl_En2);
    Cd114_En_Ecl_Mult3.push_back(hEn_Ecl_M3);
    Cd114_Ecl_En3.push_back(hEcl_En3);
    Cd114_En_Ecl_Mult420.push_back(hEn_Ecl_M420);
    Cd114_Ecl_En420.push_back(hEcl_En420);
    }
    }

    TAxis *neutronE_axis = Cd114_Ecl_En[1]->GetXaxis(); 
    //get the bin numbers corresponding to boundaries of resonances in Cd114(n,g) reaction
    for(Int_t i = 0; i < Cd114lowbound.size(); i++){
    Cd114lowbins.push_back(neutronE_axis->FindBin(Cd114lowbound[i]));
    Cd114upbins.push_back(neutronE_axis->FindBin(Cd114upbound[i]));
    }
    //make projections
    for(Int_t i = 0; i < Cd114lowbins.size(); i ++){
    Cd114_ng_all.push_back(Cd114_Ecl_En[0]->ProjectionY(Form("hCd114ng_%deV_allmult",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i]));//esum gated on 5.8 to 6.4, all mult
    Cd114_ng_mult2.push_back(Cd114_Ecl_En2[0]->ProjectionY(Form("hCd114ng_%deV_mult2",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 2
    Cd114_ng_mult3.push_back(Cd114_Ecl_En3[0]->ProjectionY(Form("hCd114ng_%deV_mult3",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i])); //esum gated on 5.8 to 6.4, mult 3
    Cd114_ng_mult420.push_back(Cd114_Ecl_En420[0]->ProjectionY(Form("hCd114ng_%deV_mult4_10",Cd114histEn[i]),Cd114lowbins[i],Cd114upbins[i]));//esum gated on 5.8 to 6.4, mult 4 to 20
    }*/

  /*/get the bin numbers corresponding to boundaries of resonances in Cd113(n,g) reaction
    for(Int_t i = 0; i < Cd113lowbound.size(); i++){
    Cd113lowbins.push_back(neutronE_axis->FindBin(Cd113lowbound[i]));
    Cd113upbins.push_back(neutronE_axis->FindBin(Cd113upbound[i]));
    }
    //make projections
    for(Int_t i = 0; i < Cd113lowbins.size(); i ++){
    Cd113_ng.push_back(Cd113_Ecl_En2[2]->ProjectionY(Form("hCd113ng_%deV_mult2",Cd113histEn[i]),Cd113lowbins[i],Cd113upbins[i])); //esum gated on 8.5 to 9.5, mult 2
    }
  
    //get the bin numbers corresponding to boundaries of resonances in Cd112(n,g) reaction
    for(Int_t i = 0; i < Cd112lowbound.size(); i++){
    Cd112lowbins.push_back(neutronE_axis->FindBin(Cd112lowbound[i]));
    Cd112upbins.push_back(neutronE_axis->FindBin(Cd112upbound[i]));
    }
    //make projections
    for(Int_t i = 0; i < Cd112lowbins.size(); i ++){
    Cd112_ng.push_back(Cd112_Ecl_En2[4]->ProjectionY(Form("hCd112ng_%deV_mult2",Cd112histEn[i]),Cd112lowbins[i],Cd112upbins[i])); //esum gated on 6.1 to 7.0, mult 2
    }*/
  
  //checking esum projections
  /*Double_t neutEnlow = 1.0, neutEnup = 1000000.0;
    Int_t neutEnlowbin = neutronE_axis->FindBin(neutEnlow);
    Int_t neutEnupbin = neutronE_axis->FindBin(neutEnup);

    TH3D *Pb208__3D = (TH3D*)f9->Get("En_Etot_Mcl");
    Pb208__3D->GetZaxis()->SetRangeUser(2,5);
    TH2D *Pb208__2D = (TH2D*)Pb208__3D->Project3D("yx");
    TH1D *Pb208__1D = (TH1D*)Pb208__2D->ProjectionY("Pb208_1D",neutEnlowbin,neutEnupbin);*/


  cout << endl <<"subtract Cd background from En_Etot_Mcl hist" << endl;
  //for En_Etot_Mcl hists
  TH3D *Cd114_Enraw,*Cd113_Enraw,*Cd112_Enraw,*Cd114_En,*Cd113_En,*Cd112_En,*Pb208_Enraw;
  //vector<TH3D*> Cd114Enraw,Cd113Enraw,Cd112Enraw,Cd114En,Cd113En,Cd112En;
  vector<TH3D*> Cd114_3D_clean, Pb208_3Dhists;
 
  //raw Cd En_Etot_Mcl histograms
  Cd114_Enraw = (TH3D*)f4->Get("En_Etot_Mcl");
  Cd114_Enraw->SetName("Cd114_En_Etot_Mcl");

  Cd113_Enraw = (TH3D*)f5->Get("En_Etot_Mcl");
  Cd113_Enraw->SetName("Cd113_En_Etot_Mcl");

  Cd112_Enraw = (TH3D*)f6->Get("En_Etot_Mcl");
  Cd112_Enraw->SetName("Cd112_En_Etot_Mcl");
   
  //subtract Cd background from 114
  Cd114_En = (TH3D*)Cd114_Enraw->Clone();
  Cd114_En->SetName("Cd114_En_Etot_Mcl_Cd_bkgd_sub");  
  Cd113_En = (TH3D*)Cd113_Enraw->Clone();
  Cd113_En->SetName("Cd113_En_Etot_Mcl_for_sub");
  Cd112_En = (TH3D*)Cd112_Enraw->Clone();  
  Cd112_En->SetName("Cd112_En_Etot_Mcl_for_sub");

  Cd114_En->Add(Cd112_En, -scaling112to114);
  Cd114_En->Add(Cd113_En, -scaling113to114);

  //get Pb En_Etot_Mcl hist
  Pb208_Enraw = (TH3D*)f9->Get("En_Etot_Mcl");
  Pb208_Enraw->SetName("Pb208_En_Etot_Mcl");

  cout << "Now subtract scatter background for every neutron energy bin and each multiplicity En_Etot_Mcl hist" << endl << endl;
  //For each Esum range, get scale factor for each multiplicity, scale and subtract
  /*for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    Double_t lowf = trunc(ba_low[barange]);
    Double_t lowdiff = ba_low[barange] - lowf;
    Double_t lows = 10 * lowdiff;
    Double_t highf = trunc(ba_high[barange]);
    Double_t highdiff = ba_high[barange] - highf;
    Double_t highs = 10 * highdiff;
    //cout << "***Ba low first = " << lowf << ", Ba low second = " << lows << ", Ba high first = " << highf << ", Ba high second = " << highs << endl;
    //Cd114_3D_clean.push_back((TH3D*)Cd114_En->Clone(Form("Cd114_En_Etot_Mcl_%gpt%g_%gpt%g_MeV_all_bkgd_sub",lowf,lows,highf,highs)));
    //Pb208_3Dhists.push_back((TH3D*)Pb208_Enraw->Clone(Form("Pb208_En_Etot_Mcl_%gpt%g_%gpt%g_MeV_scaled",lowf,lows,highf,highs)));
    Cd114_3D_clean.push_back((TH3D*)Cd114_En->Clone());
    Cd114_3D_clean[barange]->SetName(Form("Cd114_En_Etot_Mcl_%gpt%g_%gpt%g_MeV_all_bkgd_sub",lowf,lows,highf,highs));
    Pb208_3Dhists.push_back((TH3D*)Pb208_Enraw->Clone());
    Pb208_3Dhists[barange]->SetName((Form("Pb208_En_Etot_Mcl_%gpt%g_%gpt%g_MeV_scaled",lowf,lows,highf,highs)));
	
    for(int mult = 0; mult < Cd114_En->GetNbinsZ(); mult++){ 
    vector<Double_t> scaling_array = subtractpb(Cd114_3D_clean[barange],Pb208_3Dhists[barange],mult,mult+1,ba_low[barange],ba_high[barange]);
    for(Int_t k = 0; k < scaling_array.size(); k++){
    if(-10000000 < scaling_array[k] && scaling_array[k] < 10000000){
    for(Int_t j = 0; j < Pb208_3Dhists[barange]->GetNbinsY(); j++){
    Int_t binconttemp = Pb208_3Dhists[barange]->GetBinContent(k,j,mult+1);
    Pb208_3Dhists[barange]->SetBinContent(k,j,mult+1,scaling_array[k]*binconttemp);
    //checking a specific bin to see if the scaling is right; is the right bin been scaled with the correct scaling factor?	
    //if(barange == 0 && (mult+1) ==2 && k == 900 && j == 62){
    //Double_t binconcheck = Pb208_Enraw->GetBinContent(k,j,mult+1);
    //Double_t binconcheckscaled = Pb208_3Dhists[barange]->GetBinContent(k,j,mult+1);
    //Double_t bincontprim = Cd114_3D_clean[barange]->GetBinContent(k,j,mult+1);
    //cout << "prim_unsub bincont = " << bincontprim <<", unscaled bincont = " <<binconcheck<< ", scaled_bincont = "<<binconcheckscaled<<", scale factor at " << k << " = " << scaling_array[k] << endl;
    //}
    }
    }
    }
    }
    Cd114_3D_clean[barange]->GetZaxis()->SetRangeUser(0,10);
    //Cd114_3D_clean[barange]->GetXaxis()->SetRangeUser(Cd114_En->GetXaxis()->GetMinimum(),Cd114_En->GetXaxis()->GetMaximum());
    Pb208_3Dhists[barange]->GetZaxis()->SetRangeUser(0,10);
    //Pb208_3Dhists[barange]->GetXaxis()->SetRangeUser(Cd114_En->GetXaxis()->GetHistogram()->GetMinimum(),Cd114_En->GetXaxis()->GetHistogram()->GetMaximum());
    Cd114_3D_clean[barange]->Add(Pb208_3Dhists[barange],-1);
    cout << endl;
    }
    cout << endl;*/




  








  cout << "write histograms ***" << endl; 
  fout->cd();
  //cout << "*****writing ..." << endl;
  hGammaCalib_Na22->Write("ESlow_ID_gammaNoPU_Na22");
  //hGamma_Na22->Write("ISlow_ID_gamma_Na22");
  hGammaCalib_Y88->Write("ESlow_ID_gammaNoPU_Y88");
  //hGamma_Y88->Write("ISlow_ID_gamma_Y88");
  hGammaCalib_PuBe->Write("ESlow_ID_gammaNoPU_PuBe");
  //hGamma_PuBe->Write("ISlow_ID_gamma_PuBe");

  for(Int_t i = 0; i < detthresholdfits.size(); i++){
    detthresholdfits[i]->Write();
  }

  for(Int_t i = 0; i < Na22_511keVfits.size(); i++){
    Na22_511keVfits[i]->Write();
    //Na22_511keV_channels[i]->Write();
    //Na22_511quadcalib[i]->Write();
    Na22_1274keVfits[i]->Write();
    //Na22_1274keV_channels[i]->Write();
    //Na22_1274quadcalib[i]->Write();
  }
  
  for(Int_t i = 0; i <  Y88_898keVfits.size(); i++){
    Y88_898keVfits[i]->Write();
    //Y88_898keV_channels[i]->Write();
    //Y88_898quadcalib[i]->Write();
    Y88_1836keVfits[i]->Write();
    //Y88_1836keV_channels[i]->Write();
    //Y88_1836quadcalib[i]->Write();
  }
  
  for(Int_t i = 0; i < PuBe_fits.size(); i++){
    PuBe_fits[i]->Write();
    //PuBe_channels[i]->Write();
    //PuBequadcalib[i]->Write();
  }

  for(Int_t i = 0; i < resolutions_Na22_511keV.size(); i++){
    detresolution[i]->Write();
    //detectorresolution[i].Write();
  }

  for(Int_t i = 0; i < resNa22_511keV.size(); i++){
    detresolutionsig[i]->Write();
  }

  for(Int_t i = 0; i < reso2018plot.size(); i++){
    reso2018plot[i]->Write();
  }

  for(Int_t i = 0; i < detresolutionFWHM.size(); i++){
    detresolutionFWHM[i]->Write();
  }

  c44->Write();
  
  //c6->Write();
  //c10->Write();
  //c11->Write();

  /*for(Int_t i = 0; i < centroid_511.size(); i++){
  //detectorcalibs[i].Write("detectorxx");
  calibvector[i]->Write();
  calibvectorclone[i]->Write();
  //calibcentroidv[i]->Write();
  //calibcentroidchannel[i]->Write();
  calibchannelhighE[i]->Write();
  }
  c22->Write();*/

  /*for(Int_t i = 0; i < calibchannelhighE.size(); i++){
    calibchannelhighE[i]->Write();
    }*/

  /*TotalCalibration->Write("TotalCalibration");
    c20->Write();
    TotalCalibrationclone->Write("TotalCalibrationclone");
    c21->Write();

    for(Int_t i = 0; i < lineff.size(); i++){
    lineff[i]->Write();
    quadeff[i]->Write();    
    }
    TotalEfficiencylin->Write("totalefficiencyfit_linear");
    c32->Write();
    TotalEfficiencyquad->Write("totalefficiencyfit_quadratic");
    c33->Write();*/

  //calibration checks not used
  /*hGammaCalib_Na22_calibrated->Write("ESlow_ID_gammaNoPU_Na22_calibrated");
    hGammaCalib_Y88_calibrated->Write("ESlow_ID_gammaNoPU_Y88_calibrated");
    hGammaCalib_PuBe_calibrated->Write("ESlow_ID_gammaNoPU_PuBe_calibrated");
    for(Int_t i = 0; i < calicheck511.size(); i++){ //Na22
    calicheck511[i]->Write();
    calicheck1274[i]->Write();
    }
    for(Int_t i = 0; i < calicheck898.size(); i++){ //Y88
    calicheck898[i]->Write();
    calicheck1836[i]->Write();
    }
    for(Int_t i = 0; i <  calicheckPuBe.size(); i++){//PuBe
    calicheckPuBe[i]->Write();
    }
 
    for(Int_t i = 0; i < checkofp2calib.size(); i++){
    checkofp2calib[i]->Write();
    }*/
  
  /*c98->Write();
    c99->Write();
    c100->Write();*/
  /*for(Int_t i = 0; i < quadraticcalibafter.size(); i++){
    quadraticcalibafter[i]->Write();
    }*/

  //write original Cd essum-gated histograms  
  for(Int_t i = 0; i < Cd114_raw.size(); i++){
    //Cd114_raw[i]->Write(Form("Cd114_En_Ecl_Mcl_esum%d",i));
    Cd114_raw[i]->Write();
  }
  /*for(Int_t i = 0; i < Cd113_raw.size(); i++){
    Cd113_raw[i]->Write(Form("Cd113_En_Ecl_Mcl_esum%d",i));
    }
    for(Int_t i = 0; i < Cd112_raw.size(); i++){
    Cd112_raw[i]->Write(Form("Cd112_En_Ecl_Mcl_esum%d",i));
    }
    //raw Pb 208 histograms
    for(Int_t i = 0; i < Pb208_raw.size(); i++){
    Pb208_raw[i]->Write(Form("Pb208_En_Ecl_Mcl_esum%d",i));
    }*/
  
  //histograms after Cd subtractions
  for(Int_t i = 0; i < Cd114_clean.size(); i++){
    //Cd114_clean[i]->Write("Cd114_clean");
    Cd114_clean[i]->Write();
    //Cd113_clean[i]->Write("Cd113_clean");
    //Cd112_clean[i]->Write("Cd112_clean");
  }

  //histograms after Cd and Pb subtractions
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int num = 0; num < Cd114_clean.size(); num++){
      Cd114_allsub[barange][num]->Write();
    }
  }

  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
    //Cd114_En_Ecl_Mult2[i]->Write("Cd114_En_Ecl_M2_3D");
    Cd114_Ecl_En2[i]->Write("Cd114_Ecl_En_M2");
    //Cd114_En_Ecl_Mult3[i]->Write("Cd114_En_Ecl_M3_3D");
    Cd114_Ecl_En3[i]->Write("Cd114_Ecl_En_M3");
    //Cd114_En_Ecl_Mult420[i]->Write("Cd114_En_Ecl_M4_20_3D");
    Cd114_Ecl_En420[i]->Write("Cd114_Ecl_En_M4_10");
    //Cd114_En_Ecl_Mcl[i]->Write("Cd114_En_Ecl_All_Mcl_3D");
    Cd114_Ecl_En[i]->Write("Cd114_Ecl_En_All_Mcl");
  }
  for(Int_t i = 0; i < Cd114_ng_mult2.size(); i++){
    Cd114_ng_mult2[i]->Write();
    Cd114_ng_mult3[i]->Write();
    Cd114_ng_mult420[i]->Write();
    Cd114_ng_all[i]->Write();
  }

  /*for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
  //Cd113_En_Ecl_Mcl[i]->Write("Cd113_En_Ecl_All_Mcl_3D");
  Cd113_Ecl_En[i]->Write("Cd113_Ecl_En_All_Mcl");
  //Cd113_En_Ecl_Mult2[i]->Write("Cd113_En_Ecl_M2_3D");
  Cd113_Ecl_En2[i]->Write("Cd113_Ecl_En_M2");
  //Cd113_En_Ecl_Mult3[i]->Write("Cd113_En_Ecl_M3_3D");
  Cd113_Ecl_En3[i]->Write("Cd113_Ecl_En_M3");
  //Cd113_En_Ecl_Mult420[i]->Write("Cd113_En_Ecl_M4_20_3D");
  Cd113_Ecl_En420[i]->Write("Cd113_Ecl_En_M4_20");
  }
  for(Int_t i = 0; i < Cd113_ng.size(); i++){
  Cd113_ng[i]->Write();
  }
  
  for(Int_t i = 0; i < Cd114_Ecl_En420.size(); i++){
  //Cd112_En_Ecl_Mcl[i]->Write("Cd112_En_Ecl_All_Mcl_3D");
  Cd112_Ecl_En[i]->Write("Cd112_Ecl_En_All_Mcl");
  //Cd112_En_Ecl_Mult2[i]->Write("Cd112_En_Ecl_M2_3D");
  Cd112_Ecl_En2[i]->Write("Cd112_Ecl_En_M2");
  //Cd112_En_Ecl_Mult3[i]->Write("Cd112_En_Ecl_M3_3D");
  Cd112_Ecl_En3[i]->Write("Cd112_Ecl_En_M3");
  //Cd112_En_Ecl_Mult420[i]->Write("Cd112_En_Ecl_M4_20_3D");
  Cd112_Ecl_En420[i]->Write("Cd112_Ecl_En_M4_20");
  }
  for(Int_t i = 0; i < Cd112_ng.size(); i++){
  Cd112_ng[i]->Write();
  }

  for(Int_t i = 0; i < Pb208_Ecl_En.size(); i++){
  Pb208_Ecl_En[i]->Write("Pb208_Ecl_En_All_Mcl");
  }*/

  //ubsubtracted En_Etot_Mcl histogram
  Cd114_Enraw->Write(); 
  //Cd isotopes-subtracted En_Etot_Mcl histogram   
  Cd114_En->Write();
  //Cd isotopes- and Pb-subtracted En_Etot_Mcl histogram  
  for(Int_t i = 0; i < Cd114_3D_clean.size(); i++){
    Cd114_3D_clean[i]->Write();
  }

  
  fout->Write();
}
