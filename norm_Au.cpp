#include "norm_Au.h"
#include "subtract3D.h"

using namespace std;

//************************Functions for converting between TOF and Neutron Energy******************************
//convert TOF to En
Double_t tof2En(Double_t tof1){
  //En = (0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/((tof1)/1e9)/((tof1)/1e9)/(speedoflight * speedoflight);
  return (0.5 * 939.565413e6 * 20.234 * 20.234)/((tof1)/1e9)/((tof1)/1e9)/(2.99792458e8 * 2.99792458e8);
}

//convert En to TOF
Double_t En2tof(Double_t En1){
  //TOF = sqrt((0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/(En1 * speedoflight * speedoflight))*1e9;
  return sqrt((0.5 * 939.565413e6 * 20.234 * 20.234)/(En1 * 2.99792458e8 * 2.99792458e8))*1e9;
}

//***********************************Function for fitting TOF and En backgrounds***************************************
//boundaries for background and capture regions in TOF
Int_t backgrnd1low = 554500;     //time in ns coresponding to bin 1110
Int_t backgrnd1high = 590512;    //time in ns corresponding to bin 1182       capture lower bound
Int_t backgrnd2low = 734579;     //time in ns corresponding to bin 1470       capture upper bound
Int_t backgrnd2high = 770596;    //time in ns corresponding to bin 1542

Bool_t reject;
Double_t fit_func(Double_t *x, Double_t *par){
  if(reject && x[0] > backgrnd1high && x[0] < backgrnd2low){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1]*x[0];
}

//boundaries for background and capture regions in En
Double_t Enbckgnd1low = 3.60384, Enbckgnd1high = 3.96590, Enbckgnd2low = 6.13708, Enbckgnd2high = 6.96011;
Double_t fit_funcEn(Double_t *x, Double_t *par){
  if(reject && x[0] > Enbckgnd1high && x[0] < Enbckgnd2low){ 
    TF1::RejectPoint();
    return 0;
  }
  return 1/sqrt(exp(par[0] + par[1]*x[0]));
}

//***********************************Functions for fitting endf to 4.9eV Au peak**************************
//fit function for Au peak obtained in binbybin (0-7MeV) linear TOF background subtraction
TH1D* hAu_yield4;
Double_t ftotalbbb(Double_t *x, Double_t *par){
  Double_t xx = x[0];
  Int_t bin = hAu_yield4->GetXaxis()->FindBin(xx);
  Double_t Au_bincontent = hAu_yield4->GetBinContent(bin);
  return par[0] * Au_bincontent;
}

//fit function for Au peak obtained in 0-7MeV linear TOF background subtraction
TH1D* hAu_fullyield4;
Double_t ftotalfull(Double_t *x, Double_t *par){
  Double_t xx = x[0];
  Int_t bin = hAu_fullyield4->GetXaxis()->FindBin(xx);
  Double_t Au_bincontent = hAu_fullyield4->GetBinContent(bin);
  return par[0] * Au_bincontent;
}

//fit bin by bin in En
TH1D *hEn_yield4;
Double_t ftotalbbbEn(Double_t *x, Double_t *par){
  Double_t xx = x[0];
  Int_t bin = hEn_yield4->GetXaxis()->FindBin(xx);
  Double_t Au_bincontent = hEn_yield4->GetBinContent(bin);
  return par[0] * Au_bincontent;
}

//fit full in En
TH1D *hEn_fullyield4;
Double_t ftotalfullEn(Double_t *x, Double_t *par){
  Double_t xx = x[0];
  Int_t bin = hEn_fullyield4->GetXaxis()->FindBin(xx);
  Double_t Au_bincontent = hEn_fullyield4->GetBinContent(bin);
  return par[0] * Au_bincontent;
}

//**************************************Au analysis code *************************************************

void norm_Au(TH3D* &hsecondary_Pb208_Au, Double_t &kappacopy, Double_t &kappacopy_uncertainty, Double_t &numofatomsCd114, Double_t &numofatomsCd114uncertainty){      

  //Histograms
  TH3D *hAu_En3D,*hAu_TOF3D;
  TH2D *hAu_Esum_vs_En,*hAu_Esum_vs_TOF;
  TH1D *hbackground1,*hbackground2,*hbackground,*htotal,*hcapture,*htof_sum,*hAu_yield,*hAu_yield2,*htof_fullunclean,*htof_fullclean,*htof_full_fitcheck,*hAu_fullyield,*hAu_fullyield2,*hAu_yield3,*hAu_yield5,*hAu_fullyield3,*hAu_fullyield5,*hbackground1_En,*hbackground2_En,*hbackground_En,*htotal_En,*hcapture_En;  
  TH1D *htof_diagnostic,*hEn_diagnostic,*hcapture_clone,*htotal_clone,*hbackground_clone,*hcapture_En_clone,*htotal_En_clone,*hbackground_En_clone;
  
  //Canvases
  TCanvas *c10000 = new TCanvas("temp1000");                    //canvas for resetting display & writing path
  TCanvas *c2 = new TCanvas("tof_backgrnd_fit_binbybin");
  TCanvas *c3 = new TCanvas("fitted_and_calculated_bgnds");
  TCanvas *c4 = new TCanvas();                                  //used to fill TCanvas vector
  TCanvas *c5 = new TCanvas("tof_backgrnd_fit_full");
  TCanvas *c6 = new TCanvas("hcross_section_vs_En_endfsammy");  
  TCanvas *c7 = new TCanvas("comparing_endfsammy_and_Au_data_bin_by_bin");   
  TCanvas *c8 = new TCanvas("Fitting_Au_data_to_endfsammy_bin_by_bin");
  TCanvas *c9 = new TCanvas("Fit_result_bin_by_bin");
  TCanvas *c10 = new TCanvas("comparing_endfsammy_and_Au_data_full"); 
  TCanvas *c11 = new TCanvas("Fitting_Au_data_to_endfsammy_full");
  TCanvas *c12 = new TCanvas("Fit_result_full");
  TCanvas *c13 = new TCanvas();
  TCanvas *c14 = new TCanvas("comparing_endfsammy_and_Au_data_Enbinbybin");
  TCanvas *c15 = new TCanvas("Fitting_Au_data_to_endfsammy_Enbinbybin");
  TCanvas *c16 = new TCanvas("Fit_result_Enbinbybin");
  TCanvas *c17 = new TCanvas("comparing_endfsammy_and_Au_data_En_full");
  TCanvas *c18 = new TCanvas("Fitting_Au_data_to_endfsammy_En_full");
  TCanvas *c19 = new TCanvas("Fit_result_En_full");

  TCanvas *c100 = new TCanvas("Regions_in_TOF");
  TCanvas *c101 = new TCanvas("Regions_in_En");
  TCanvas *c102 = new TCanvas("Total__background__capture_TOF");
  TCanvas *c103 = new TCanvas("Total__background__capture_En");
  TCanvas *c104 = new TCanvas("Comparing_of_Blocking_Times");

  //TGraphs
  TGraph *endf_Au197_sammy = new TGraph();
  TGraph *endf_Au197_sammyclone = new TGraph();
  TGraph *endf_Au197_sammyclone2 = new TGraph();
  TGraph *endf_Au197_sammyclone3 = new TGraph();
  TGraph *endf_Au197_sammyclone4 = new TGraph();
  TGraph *endf_Au197_sammyclone5 = new TGraph();
  TGraph *endf_Au197_sammyclone6 = new TGraph();
  TGraph *endf_Au197_sammyclone7 = new TGraph();
  TGraph *endf_Au197_sammyclone8 = new TGraph();
  TGraph *endf_Au197_sammyclone9 = new TGraph();
  TGraph *endf_Au197_sammyclone10 = new TGraph();
  TGraph *endf_Au197_sammyclone11 = new TGraph();
  TGraph *endf_Au197_sammyclone12 = new TGraph();

  //Variables
  Double_t Au_low = 0.0, Au_high = 7.0;  //esum projection window 7 MeV = 0.201 atoms/barn
  Int_t loweresumbin,upperesumbin; //bins for esum projection window
  Double_t nlow = 4.0, nhigh = 6.0;      //neutron energy range to show Au resonance peak, was 3.5 to 7.0
  Double_t countlow = 10.0,counthigh = 500000.0;
  Int_t backgrnd1low = 554500,backgrnd1high = 590512,backgrnd2low = 734579,backgrnd2high = 770596; //background regions in TOFs in ns
  Int_t back1lowbin,back1highbin,back2lowbin,back2highbin; //bins corresponding TOFs above (1110,1182,1470,1542 respectively)
  Double_t Enbckgnd1low, Enbckgnd1high, Enbckgnd2low,Enbckgnd2high;     //background regions in En in eV
  Int_t Enbckgnd1lowbin, Enbckgnd1highbin, Enbckgnd2lowbin, Enbckgnd2highbin;  //bins corresponding to En background regions
  Double_t Enlowfitrange = 4.7, Enupfitrange = 5.2,toflowfitrange,tofupfitrange,enft2yield_param,enft2yield_param_error,enft2yield_param2,enft2yield_param2_error;  //Fit range for Au peak and fit parameters
  Int_t Enlowfitrangebin,Enupfitrangebin,toflowfitrangebin,tofupfitrangebin;                                         //bins of fit range
  Double_t bincontent = 0.0, En = 0.0, bincenterval = 0.0, calculated_bgnd = 0.0;
  Double_t backgroundp0full,backgroundp1full;                                     //full projection fit parameters
  
  Double_t density_Au = 19.32, thickness_Au = 4.925e-5, radius_Au = 0.2, molarmass_Au = 196.96656879, AvogadroNumber = 6.02214076e23, N_Au = 0.0, N_Au_error = 0.0, kappa = 0.0, kappa_error = 0.0, mass_Cd114 = 0.098, error_mass_Cd114 = 1e-4, molarmass_Cd114 = 113.90336509, assay_Cd114in114 = 0.9869, assay_Cd114in114_error = 0.0002, N_Cd114 = 0.0, N_Cd114_error = 0.0, kappaN_Cd114 = 0.0;   //assay_Cd114in114_error = 0.01*0.9869       //kN_Au and kN_Cd
  
  //Vectors
  vector<TH1D*> vector_of_uncleantofs,vector_of_intertofs,vector_of_cleantofs,vector_of_cal_bgnd;
  vector<Double_t> backgroundp0, backgroundp1;                                    //bin by bin fit parameters
  vector<Double_t> Au197_nt_Energy_sammy,Au197_nt_CS_sammy;                       //TGraph vectors
  vector<TF1*> vector_of_leftfit,vector_of_rightfit;
  vector<TCanvas*> bgnd_fit_check;

  cout << endl << endl << "********************STARTING AU ANALYSIS*************************" << endl << endl;
  
  //fileout
  TFile *fileout = new TFile("/data/lansce/analysis/yields/hAu_all.root","RECREATE");  
  
  //open Au file
  //TFile *file_Au = new TFile("/data/lansce/analysis/summed_files/Sum_All_2020_197Au_10ns_CW_0ns_CBT_0ns_DEBT_04152021.root");
  //TFile *file_Au = new TFile("/data/lansce/analysis/summed_files/Sum_197Au_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root");
  TFile *file_Au = new TFile("/data/lansce/analysis/summed_files/Sum_197Au_all_2018_threshold_180keV.root");
  //TFile *file_Au = new TFile("/data/lansce/analysis/summed_files/Sum_all_197Au_5ns_CW_0ns_CBT_0ns_DEBT_threshold_180keV_03242023.root");
  
  //Get En_Etot_Mcl 3D hist and make a 2D projection
  hAu_En3D = (TH3D*)file_Au->Get("En_Etot_Mcl");
  hAu_Esum_vs_En = (TH2D*)hAu_En3D->Project3D("yx");
 
  //Get TOF_Etot_Mcl 3D hist and make a 2D projection
  hAu_TOF3D = (TH3D*)file_Au->Get("TOF_Etot_Mcl");
  hAu_Esum_vs_TOF = (TH2D*)hAu_TOF3D->Project3D("yx");
  hAu_Esum_vs_TOF->SetTitle("Esum vs TOF; Time-of-Flight [ns]; Esum [MeV]");
  hAu_Esum_vs_TOF->GetXaxis()->CenterTitle(true);
  hAu_Esum_vs_TOF->GetYaxis()->CenterTitle(true);
 
  //axes
  TAxis *esum_axis = hAu_Esum_vs_En->GetYaxis();
  TAxis *tof_axis = hAu_Esum_vs_TOF->GetXaxis();
  TAxis *neutronenergy_axis = hAu_Esum_vs_En->GetXaxis();
  
  //esum projection window
  loweresumbin = esum_axis->FindBin(Au_low);
  upperesumbin = esum_axis->FindBin(Au_high);
  cout << "Esum lower projection window = " << loweresumbin << ", and upper projection window = " << upperesumbin << endl;

  //bin numbers corresponding to background regions in TOF
  back1lowbin = tof_axis->FindBin(backgrnd1low);
  back1highbin = tof_axis->FindBin(backgrnd1high);
  back2lowbin = tof_axis->FindBin(backgrnd2low);
  back2highbin = tof_axis->FindBin(backgrnd2high);
  cout <<"In TOF: Background regions are from "<< backgrnd1low <<" ns (bin "<< back1lowbin <<")" << " to " << backgrnd1high << " ns (bin "<< back1highbin <<")" <<", and from " << backgrnd2low << " ns (bin "<< back2lowbin <<")" <<" to " << backgrnd2high << " ns (bin "<< back2highbin<<")" <<endl;

  //background regions in neutron energy corresponding to the TOF background regions and their corresponding bins
  Enbckgnd1low = tof2En(backgrnd2high);
  Enbckgnd1high = tof2En(backgrnd2low);
  Enbckgnd2low = tof2En(backgrnd1high);
  Enbckgnd2high = tof2En(backgrnd1low);
  
  Enbckgnd1lowbin = neutronenergy_axis->FindBin(Enbckgnd1low);
  Enbckgnd1highbin = neutronenergy_axis->FindBin(Enbckgnd1high);
  Enbckgnd2lowbin = neutronenergy_axis->FindBin(Enbckgnd2low);
  Enbckgnd2highbin = neutronenergy_axis->FindBin(Enbckgnd2high);
  cout <<"In En: Background regions are from "<<Enbckgnd1low<<" eV (bin "<<Enbckgnd1lowbin<<")" << " to " << Enbckgnd1high << " eV (bin "<<Enbckgnd1highbin<<")" <<", and from " << Enbckgnd2low << " eV (bin "<<Enbckgnd2lowbin<<")" <<" to " << Enbckgnd2high << " eV (bin "<<Enbckgnd2highbin<<")" <<endl;

  //fit range and bins of Au peak in both En and TOF
  Enlowfitrangebin = neutronenergy_axis->FindBin(Enlowfitrange);
  Enupfitrangebin = neutronenergy_axis->FindBin(Enupfitrange);
  cout << "Fit range in En is from = " << Enlowfitrange << " eV (" << Enlowfitrangebin << ")" << " to " << Enupfitrange << " eV (" << Enupfitrangebin << ")" << endl;

  toflowfitrange = En2tof(Enupfitrange);
  tofupfitrange = En2tof(Enlowfitrange);
  toflowfitrangebin = tof_axis->FindBin(toflowfitrange);
  tofupfitrangebin = tof_axis->FindBin(tofupfitrange);
  cout << "Fit range in TOF is from = " << toflowfitrange << " ns (" << toflowfitrangebin << ")" << " to " << tofupfitrange << " ns (" << tofupfitrangebin << ")" << endl << endl;

  //projections to get diagnostic backgroud, total, and capture histograms in TOF to check if bin by bin approach is needed
  hbackground1 = hAu_Esum_vs_TOF->ProjectionY("hbackground1",back1lowbin,back1highbin);
  hbackground2 = hAu_Esum_vs_TOF->ProjectionY("hbackground2",back2lowbin,back2highbin);
  hbackground = (TH1D*)hbackground1->Clone("hbackground");
  hbackground->Add(hbackground2);
  hbackground->Scale(2);
  htotal = hAu_Esum_vs_TOF->ProjectionY("htotal",back1highbin,back2lowbin);
  hcapture = (TH1D*)htotal->Clone("hcapture");
  hcapture->Add(hbackground,-1);
  //cout <<"No of bins in backrgound region 1 = " <<hbackground1->GetNbinsX() << ", No of bins in background region 2 = " << hbackground2->GetNbinsX() << ", No of bins in scaled background = " << hbackground->GetNbinsX() << ", No of bins in total region = " << htotal->GetNbinsX() << ", bins in capture = " << hcapture->GetNbinsX() << endl;

  cout << endl << "Analysis in Time of Flight (TOF)... " << endl << endl;
  cout << "Looking at bin by bin projections... " << endl << endl;
  //cout << endl << "Looking at bin by bin projections... " << endl << endl;
  cout << "Histogram for 100keV bin by bin projection is " << "(" << hAu_Esum_vs_TOF->GetName() << ")" << endl;
  cout << "Working with Esum bins " << loweresumbin << " to " << upperesumbin << endl;
  //make bin by bin esum projections to get TOF hists
  for(Int_t i = loweresumbin; i < upperesumbin; i++){
    Double_t lowedge = hAu_Esum_vs_TOF->GetYaxis()->GetBinLowEdge(i);
    Double_t upedge = hAu_Esum_vs_TOF->GetYaxis()->GetBinUpEdge(i);
    //cout <<"lowedge = " << lowedge << ", upedge = " << upedge << endl;  
    vector_of_uncleantofs.push_back(hAu_Esum_vs_TOF->ProjectionX(Form("hcount_vs_tof_unclean_%d_bin_%d_%d_value_%f_%f",i,i,i,lowedge,upedge),i,i));
    vector_of_intertofs.push_back(hAu_Esum_vs_TOF->ProjectionX(Form("hcount_vs_tof_inter_%d_bin_%_%d_value_%f_%f",i,i,i,lowedge,upedge),i,i));
    vector_of_cal_bgnd.push_back(hAu_Esum_vs_TOF->ProjectionX(Form("hcount_vs_tof_bgnd_%d_bin_%d_%d_value_%f_%f",i,i,i,lowedge,upedge),i,i));
  }
  cout << "Bin by bin projection from bin number " << loweresumbin << " to bin number " << upperesumbin << ", number of projected histograms = " << vector_of_uncleantofs.size() << endl;

  //fit backgrounds of bin by bin TOF histograms and draw histograms and fits on canvas
  c2->Divide(9,8);
  //make the fit function a pointer
  TF1 *tofbgnd = new TF1("tofbgnd",fit_func,backgrnd1low,backgrnd2high,2);                       // backgrnd1low = 554500 ns, backgrnd2high = 770596 ns        
  tofbgnd->SetParameters(50,-0.00001);
  //fit only the linear background, excluding the peak
  for(size_t i = 0; i < vector_of_uncleantofs.size(); i++){
    reject = kTRUE;
    vector_of_uncleantofs[i]->Fit(tofbgnd,"EFR0Q");
    reject = kFALSE;
    backgroundp0.push_back(tofbgnd->GetParameter(0));
    backgroundp1.push_back(tofbgnd->GetParameter(1));
    //cout << "p0 = " << tofbgnd->GetParameter(0)<< ", p1 = " << tofbgnd->GetParameter(1) << endl;
    
    TF1 *fleft = new TF1("fleft",fit_func,backgrnd1low,backgrnd1high,2);
    fleft->SetParameters(tofbgnd->GetParameters());
    vector_of_uncleantofs[i]->GetListOfFunctions()->Add(fleft);
    gROOT->GetListOfFunctions()->Remove(fleft);
    vector_of_leftfit.push_back(fleft);
    TF1 *fright = new TF1("fright",fit_func,backgrnd2low,backgrnd2high,2);
    fright->SetParameters(tofbgnd->GetParameters());
    vector_of_uncleantofs[i]->GetListOfFunctions()->Add(fright);
    gROOT->GetListOfFunctions()->Remove(fright);
    vector_of_rightfit.push_back(fright);
    //draw all fits on a single canvas
    c2->cd(i);
    gPad->SetLogy();
    vector_of_uncleantofs[i]->Draw("histsame");
    vector_of_uncleantofs[i]->GetXaxis()->SetRangeUser(500000,800000);
    fleft->Draw("same");
    fright->Draw("same");
  }
  c10000->cd();
  
  //calcualte and subtraction background from bin by bin TOF hists using fit parameters obtained from above 
  for(Int_t j = 0; j < vector_of_uncleantofs.size(); j++){ 
    vector_of_intertofs[j]->Reset();
    vector_of_cal_bgnd[j]->Reset();
    for(int i = 0; i < vector_of_uncleantofs[j]->GetNbinsX(); i++){
      bincontent = vector_of_uncleantofs[j]->GetBinContent(i); 
      bincenterval = vector_of_uncleantofs[j]->GetBinCenter(i);
      calculated_bgnd = backgroundp1[j] * bincenterval + backgroundp0[j];
      bincontent = bincontent - calculated_bgnd;
      vector_of_intertofs[j]->SetBinContent(i,bincontent);
      vector_of_cal_bgnd[j]->SetBinContent(i,calculated_bgnd);
    } 
    vector_of_cleantofs.push_back(vector_of_intertofs[j]);
  }
  //check if fitted and calculated backgrounds agree
  c3->Divide(9,8);
  for(size_t i = 0; i < vector_of_rightfit.size(); i++){
    c3->cd(i);
    gPad->SetLogy();
    vector_of_cal_bgnd[i]->SetLineColor(kGreen);
    vector_of_cal_bgnd[i]->Draw("histsame");
    vector_of_cal_bgnd[i]->GetXaxis()->SetRangeUser(500000,800000);
    vector_of_leftfit[i]->SetLineColor(kBlue); 
    vector_of_leftfit[i]->Draw("same");
    vector_of_rightfit[i]->SetLineColor(kBlue); 
    vector_of_rightfit[i]->Draw("same");
  }
  c10000->cd();

  cout << "Fitting and subtraction of backgrounds of bin by bin projections is complete... now checking for effectiveness of fit and subtraction... " << endl << endl;
  //draw unclean tofs, clean tofs, and fitted and calculated backgrounds on canvas
  for(Int_t i = 0; i < vector_of_cleantofs.size(); i++){
    c4 = new TCanvas(Form("clean_unclean_fitted_calculated_%d",i));
    bgnd_fit_check.push_back(c4);
  }
  for(Int_t i = 0; i < vector_of_cleantofs.size(); i++){
    bgnd_fit_check[i]->cd();
    gPad->SetLogy(); 
    vector_of_cleantofs[i]->Draw("histsame");
    vector_of_cleantofs[i]->GetXaxis()->SetRangeUser(500000,800000);

    vector_of_uncleantofs[i]->SetLineColor(kRed);
    vector_of_uncleantofs[i]->Draw("histsame");
    vector_of_uncleantofs[i]->GetXaxis()->SetRangeUser(500000,800000);

    vector_of_leftfit[i]->SetLineColor(kBlue); 
    vector_of_leftfit[i]->Draw("same");
    vector_of_rightfit[i]->SetLineColor(kBlue); 
    vector_of_rightfit[i]->Draw("same");
    vector_of_cal_bgnd[i]->SetLineColor(kGreen);
    vector_of_cal_bgnd[i]->Draw("same");
  }
  c10000->cd();

  //sum clean tof hists
  htof_sum = hAu_Esum_vs_TOF->ProjectionX("htof_sum",loweresumbin,upperesumbin);
  htof_sum->Reset();
  for(size_t i = 0; i < vector_of_cleantofs.size(); i++){
    htof_sum->Add(vector_of_cleantofs[i]);
  }
  //conversion from tof to En
  hAu_yield = hAu_Esum_vs_En->ProjectionX("hEn_yield",loweresumbin,upperesumbin);
  hAu_yield->Reset();
  for(Int_t i = 0; i < htof_sum->GetNbinsX(); i++){
    bincontent =  htof_sum->GetBinContent(i);
    bincenterval = htof_sum->GetXaxis()->GetBinCenter(i);
    En = tof2En(bincenterval);
    hAu_yield->Fill(En,bincontent);
  }
  /*//check for counts in regions of interest in both TOF and En
  cout << "In TOF: Counts in peak region (" << backgrnd1high  << " ns to " << backgrnd2low << " ns) of summed tof histogram obtained from bin by bin projection = " << htof_sum->Integral(back1highbin,back2lowbin) << endl;
  cout << "In TOF: Counts in fit region (" << toflowfitrange << " ns to " << tofupfitrange << " ns) of summed tof histogram obtained from bin by bin projection = " << htof_sum->Integral(toflowfitrangebin,tofupfitrangebin) << endl;

  cout << "In En: Counts in peak region (" << Enbckgnd1high << " eV to " << Enbckgnd2low << " eV) of Neutron energy histogram obtained from bin by bin projection = " << hAu_yield->Integral(Enbckgnd1highbin,Enbckgnd2lowbin) << endl;
  cout << "In En: Counts in fit region (" << Enlowfitrange << " eV to " <<  Enupfitrange << " eV) of Neutron energy histogram obtained from bin by bin projection = " <<  hAu_yield->Integral(Enlowfitrangebin,Enupfitrangebin) << endl;

   for(Int_t i = 0; i < hAu_yield->GetNbinsX(); i++){
    bincontent = hAu_yield->GetBinContent(i);
    bincenterval = hAu_yield->GetXaxis()->GetBinCenter(i);
    if(i == 0 || i == 1190 || i == 1191||i==1192||i==1200||i==1201||i==1207||i==1208||i==1300||i == hAu_yield->GetNbinsX() -1){
      cout << "For binbybin bin "<< i <<" En = " << bincenterval << ", counts = " << bincontent << endl;
    }
    }*/
  //clone neutron enegry histogram and set range to the resonance peak of interest
  hAu_yield2 = (TH1D*)hAu_yield->Clone("hEn_yield__count_vs_En_bin_by_bin");
  hAu_yield2->GetXaxis()->SetRangeUser(nlow,nhigh);
  hAu_yield2->GetYaxis()->SetRangeUser(countlow,counthigh);


  cout << endl << "Now looking at full projection... " << endl << endl;
  //Full 0-7MeV projection
  cout << "Histogram for 0-7MeV projection is " << "(" << hAu_Esum_vs_TOF->GetName() << ")" << endl; 
  cout << "Working with Esum bins " << loweresumbin << " to " << upperesumbin << endl;
  //make 0-7MeV esum projection
  htof_fullunclean = hAu_Esum_vs_TOF->ProjectionX("htof_fullunclean",loweresumbin,upperesumbin);
  htof_fullclean = hAu_Esum_vs_TOF->ProjectionX("htof_fullclean",loweresumbin,upperesumbin);
  htof_fullclean->Reset();
  cout << "0-7MeV projection from bin number " << loweresumbin << " to bin number " << upperesumbin << ", to make 1 TOF histogram " <<  endl;

  //perform fit of full TOF histogram
  tofbgnd->SetParameters(50,-0.00001);
  reject = kTRUE;
  htof_fullunclean->Fit(tofbgnd,"EFR0Q");
  reject = kFALSE;
  backgroundp0full = tofbgnd->GetParameter(0);
  backgroundp1full = tofbgnd->GetParameter(1);
  cout << "par[0] for 0-7MeV in TOF = " << backgroundp0full << ", par[1] for 0-7MeV in TOF = " << backgroundp1full << endl;
  //calculate and subtract the background for each bin using fit parameters obtained from the full TOF hist fit above
  for(int i = 0; i < htof_fullunclean->GetNbinsX(); i++){
    bincontent = htof_fullunclean->GetBinContent(i);
    bincenterval = htof_fullunclean->GetBinCenter(i);
    calculated_bgnd = backgroundp1full * bincenterval + backgroundp0full;
    bincontent = bincontent - calculated_bgnd;
    htof_fullclean->SetBinContent(i,bincontent);
  }
  cout << "Fitting and subtraction of background of 0-7MeV projection is complete... now checking for effectiveness of fit and subtraction... " << endl << endl;
  //check quality of background fit of full projection
  htof_full_fitcheck = hAu_Esum_vs_TOF->ProjectionX("htof_full_fitcheck",loweresumbin,upperesumbin); 
  htof_full_fitcheck->SetTitle("Full background fit in TOF; Time-of-Flight [ns]; Counts");
  htof_full_fitcheck->GetXaxis()->CenterTitle(true);
  htof_full_fitcheck->GetYaxis()->CenterTitle(true);
  //TF1 *fullfitcheck = new TF1("fullfitcheck","backgroundp1full * x + backgroundp0full",backgrnd1low,backgrnd2high); //backgrnd1low = 554500 ns,backgrnd2high = 770596 ns
  //TF1 *fullfitcheck = new TF1("fullfitcheck","-0.000993969 * x + 5934.66",backgrnd1low,backgrnd2high);  //used in thesis plot
  TF1 *fullfitcheck = new TF1("fullfitcheck","-0.000993969 * x + 5450.66",backgrnd1low,backgrnd2high);
  c5->cd();
  gPad->SetLogy();
  htof_full_fitcheck->Draw();
  fullfitcheck->Draw("same");
  
  c10000->cd();

  //conversion from tof to En
  hAu_fullyield = hAu_Esum_vs_En->ProjectionX("hEn_fullyield",loweresumbin,upperesumbin);
  hAu_fullyield->Reset();
  for(Int_t i = 0; i < htof_fullclean->GetNbinsX(); i++){
    bincontent = htof_fullclean->GetBinContent(i);
    bincenterval = htof_fullclean->GetXaxis()->GetBinCenter(i);
    En = tof2En(bincenterval);
    hAu_fullyield->Fill(En,bincontent);
  }
  /*//check for counts in regions of interest in both TOF and En
  cout << "In TOF: Counts in peak region (" << backgrnd1high  << " ns to " << backgrnd2low << " ns) of tof histogram obtained from 0-7MeV projection = " << htof_fullclean->Integral(back1highbin,back2lowbin) << endl;
  cout << "In TOF: Counts in fit region (" << toflowfitrange << " ns to " << tofupfitrange << " ns) of tof histogram obtained from 0-7MeV projection = " << htof_fullclean->Integral(toflowfitrangebin,tofupfitrangebin) << endl;

  cout << "In En: Counts in peak region (" << Enbckgnd1high << " eV to " << Enbckgnd2low << " eV) of Neutron energy histogram obtained from 0-7MeV projection = " << hAu_fullyield->Integral(Enbckgnd1highbin,Enbckgnd2lowbin) << endl;
  cout << "In En: Counts in fit region (" << Enlowfitrange << " eV to " <<  Enupfitrange << " eV) of Neutron energy histogram obtained from 0-7MeV projection = " << hAu_fullyield->Integral(Enlowfitrangebin,Enupfitrangebin) << endl;

  for(Int_t i = 0; i < hAu_fullyield->GetNbinsX(); i++){
    bincontent = hAu_fullyield->GetBinContent(i);
    bincenterval = hAu_fullyield->GetXaxis()->GetBinCenter(i);
    if(i == 0 || i == 1190 || i == 1191||i==1192||i==1200||i==1201||i==1207||i==1208||i==1300||i == hAu_fullyield->GetNbinsX() -1){
      cout << "For full bin "<< i <<" En = " << bincenterval << ", counts = " << bincontent << endl;
    }
    }*/

  //clone En histogram and set range to resonance peak of interest
  hAu_fullyield2 =   (TH1D*)hAu_fullyield->Clone("hEn_yield__count_vs_En_full");
  hAu_fullyield2->GetXaxis()->SetRangeUser(nlow,nhigh);
  hAu_fullyield2->GetYaxis()->SetRangeUser(countlow,counthigh);

  cout << endl << "Reading in endf data... " << endl;
  //read sammy-broadened endf data
  string line2; 
  //ifstream text197Au_sammy("/home/kta38/lansce/Analysis/ENDF_Au197_capture_broadened.txt"); //this is Au197(n,g) 
  ifstream text197Au_sammy("/home/kta38/lansce/Analysis/ENDF8_Au197_capture_broadened.txt");
  if(text197Au_sammy.is_open()){
    int linecount = 0;
    while (getline(text197Au_sammy,line2)){
      //cout << "line: " << line2 << endl;
      if(strcmp(line2.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 6){
	  //each line has 2 numbers separated by a space
	  stringstream iss(line2);
	  string temp_e1;
 	  string temp_cs1;
 	  iss >> temp_e1;
 	  iss >> temp_cs1;
 	  Au197_nt_Energy_sammy.push_back(atof(temp_e1.c_str()));
 	  Au197_nt_CS_sammy.push_back(atof(temp_cs1.c_str()));
 	}
      }
    }
  }  
  //fill endf_sammy in a TGraph one point at a time
  for(Size_t i = 0; i < Au197_nt_Energy_sammy.size(); i++){
    endf_Au197_sammy->SetPoint(endf_Au197_sammy->GetN(),Au197_nt_Energy_sammy.at(i),Au197_nt_CS_sammy.at(i));
  }
  c6->cd();
  endf_Au197_sammy->SetLineColor(kBlue); 
  endf_Au197_sammy->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Au197_sammy->Draw("AC");  
  //endf_Au197_sammy->SetTitle("endf7_Au197(n,g)_sammy_broadened; Neutron Energy [eV]; Cross Section [b]");
  endf_Au197_sammy->SetTitle("endf8_Au197(n,g)_sammy_broadened; Neutron Energy [eV]; Cross Section [b]");
  endf_Au197_sammy->GetXaxis()->CenterTitle(true);
  endf_Au197_sammy->GetYaxis()->CenterTitle(true);
  c6->Update();

  c10000->cd();

  //fitting endf to Au peak obtained from bin by bin projection
  //comparing bin by bin Au yield to endf sammy
  hAu_yield3 = (TH1D*)hAu_yield2->Clone("Au_yield_endf_comparison_bin_by_bin");
  endf_Au197_sammyclone = (TGraph*)endf_Au197_sammy->Clone();
  c7->cd();
  gPad->SetLogy();
  TAxis *endf_sammyaxis = endf_Au197_sammyclone->GetXaxis();
  endf_sammyaxis->SetLimits(3.0,7.5);
  hAu_yield3->SetLineColor(kRed);
  hAu_yield3->Draw();
  endf_Au197_sammyclone->Draw("same");

  c10000->cd();

  //fitting data to endf_sammy
  hAu_yield4 = (TH1D*)hAu_yield2->Clone("Au_endf_fit_bin_by_bin");
  endf_Au197_sammyclone2 = (TGraph*)endf_Au197_sammyclone->Clone();
  c8->cd();
  gPad->SetLogy();
  hAu_yield4->SetLineColor(kRed);
  hAu_yield4->Draw();
  endf_Au197_sammyclone2->Draw("same");

  TF1 *endf2yieldfunc = new TF1("endf2yieldfunc",ftotalbbb,4.8,5.3,1);//Enlowfitrange,Enupfitrange=0.201553;4.8,5.2=0.200129,4.80,5.25=0.200114,4.8,5.3=0.200099
  endf2yieldfunc->SetParameter(0,0.28);
  endf_Au197_sammyclone2->Fit("endf2yieldfunc","MRQ");
  endf2yieldfunc->Draw("same");
  enft2yield_param = endf2yieldfunc->GetParameter(0);
  enft2yield_param_error = endf2yieldfunc->GetParError(0);
  cout << "Fit parameter from fit of endf to Au yield (bin by bin projection in TOF)  = " << enft2yield_param << ", error = " << enft2yield_param_error << endl;

  //scale data with fit parameter
  hAu_yield5 = (TH1D*)hAu_yield2->Clone("Au_endf_fit_result_bin_by_bin");
  hAu_yield5->SetTitle("Au data scaled to ENDF cross section; Neutron Energy [eV]; Cross Section [b]");
  hAu_yield5->GetXaxis()->CenterTitle(true);
  hAu_yield5->GetYaxis()->CenterTitle(true);
  endf_Au197_sammyclone3 = (TGraph*)endf_Au197_sammyclone->Clone();
  c9->cd();
  gPad->SetLogy();
  hAu_yield5->Scale(enft2yield_param);
  //hAu_yield5->GetYaxis()->SetRangeUser(countlow,counthigh);
  hAu_yield5->GetYaxis()->SetRangeUser(30.0,50000.0);
  hAu_yield5->SetLineColor(kBlack);
  hAu_yield5->SetMarkerStyle(kFullSquare);
  hAu_yield5->Draw();
  endf_Au197_sammyclone3->SetLineColor(kRed);
  endf_Au197_sammyclone3->Draw("same");

  c10000->cd();

  //comparing 0-7MeV full projection Au yield to endf sammy
  hAu_fullyield3 = (TH1D*)hAu_fullyield2->Clone("Au_endf_comparison_full");
  endf_Au197_sammyclone4 = (TGraph*)endf_Au197_sammyclone->Clone();
  c10->cd();
  gPad->SetLogy();
  hAu_fullyield3->SetLineColor(kRed);
  hAu_fullyield3->Draw();
  endf_Au197_sammyclone4->Draw("same");

  c10000->cd();

  //fitting data to endf_sammy
  hAu_fullyield4 = (TH1D*)hAu_fullyield2->Clone("Au_endf_fit_full");
  endf_Au197_sammyclone5 = (TGraph*)endf_Au197_sammyclone->Clone();
  c11->cd();
  gPad->SetLogy();
  hAu_fullyield4->SetLineColor(kRed);
  hAu_fullyield4->Draw();
  endf_Au197_sammyclone5->Draw("same");

  TF1 *endf2yieldfunc2 = new TF1("endf2yieldfunc2",ftotalfull,Enlowfitrange,Enupfitrange,1);
  endf2yieldfunc2->SetParameter(0,0.29);
  endf_Au197_sammyclone5->Fit("endf2yieldfunc2","MRQ");
  endf2yieldfunc2->Draw("same");
  enft2yield_param2 = endf2yieldfunc2->GetParameter(0);
  enft2yield_param2_error = endf2yieldfunc2->GetParError(0);
  cout << "Fit parameter from fit of endf to Au yield (0-7MeV projection in TOF)  = " << enft2yield_param2 << ", error = " << enft2yield_param2_error << endl << endl;

  c10000->cd();

  //scale data with fit parameter
  hAu_fullyield5 = (TH1D*)hAu_fullyield2->Clone("Au_endf_fit_result_full");
  hAu_fullyield5->SetTitle("Au data scaled to ENDF cross section; Neutron Energy [eV]; Cross Section [b]");
  hAu_fullyield5->GetXaxis()->CenterTitle(true);
  hAu_fullyield5->GetYaxis()->CenterTitle(true);
  endf_Au197_sammyclone6 = (TGraph*)endf_Au197_sammyclone->Clone();
  c12->cd();
  gPad->SetLogy();
  hAu_fullyield5->Scale(enft2yield_param2);
  //hAu_fullyield5->GetYaxis()->SetRangeUser(countlow,counthigh);
  hAu_fullyield5->GetYaxis()->SetRangeUser(30.0,50000.0);
  //hAu_fullyield5->SetLineColor(kRed);
  hAu_fullyield5->SetLineColor(kBlack);
  //hAu_fullyield5->SetMarkerStyle(kFullSquare);
  hAu_fullyield5->SetMarkerStyle(21);
  hAu_fullyield5->SetMarkerSize(0.5);
  hAu_fullyield5->Draw();
  //endf_Au197_sammyclone6->SetLineColor(kBlue);
  endf_Au197_sammyclone6->SetLineColor(kRed);
  endf_Au197_sammyclone6->Draw("same");

  c10000->cd();

  //En
  //projections to get diagnostic backgroud, total, and capture histograms in En
  hbackground1_En = hAu_Esum_vs_En->ProjectionY("hbackground1_En",Enbckgnd1lowbin,Enbckgnd1highbin);
  hbackground2_En = hAu_Esum_vs_En->ProjectionY("hbackground2_En",Enbckgnd2lowbin,Enbckgnd2highbin);
  hbackground_En = (TH1D*)hbackground1_En->Clone("hbackground_En");
  hbackground_En->Add(hbackground2_En);
  hbackground_En->Scale(2);
  htotal_En = hAu_Esum_vs_En->ProjectionY("htotal_En",Enbckgnd1highbin,Enbckgnd2lowbin);
  hcapture_En = (TH1D*)htotal_En->Clone("hcapture_En");
  hcapture_En->Add(hbackground_En,-1);

  c10000->cd();
  
  cout << endl << "Analysis in Neutron Energy (En)... " << endl;
  cout << endl << "Looking at bin by bin and full projections... " << endl << endl;
  cout << "Histogram for 100keV bin by bin and full projections is " << "(" << hAu_Esum_vs_En->GetName() << ")" << endl;
  cout << "Working with Esum bins " << loweresumbin << " to " << upperesumbin << endl;
  //make bin by bin esum projections to get En hists
  vector<TH1D*> vector_of_uncleanEns,vector_of_interEns,vector_of_cleanEns;
  TH1D *hEn_sum,*hEn_yield2,*hEn_yield3,*hEn_yield5,*hEn_fullunclean,*hEn_fullclean,*hEn_fullyield2,*hEn_fullyield3,*hEn_fullyield5;
  vector<Double_t> backgroundp0En,backgroundp1En;
  Double_t enft2yield_param3,enft2yield_param4,backgroundp0Enfull,backgroundp1Enfull;
  vector<TCanvas*> bgnd_fit_check_En;
  for(Int_t i = loweresumbin; i < upperesumbin; i++){
    vector_of_uncleanEns.push_back(hAu_Esum_vs_En->ProjectionX(Form("hcount_vs_En_unclean_%d",i),i,i));
    vector_of_interEns.push_back(hAu_Esum_vs_En->ProjectionX(Form("hcount_vs_En_inter_%d",i),i,i));
  }
  cout << "Bin by bin projection from bin number " << loweresumbin << " to bin number " << upperesumbin << ", number of projected histograms = " << vector_of_uncleantofs.size() << endl;
  
  //fit backgrounds of bin by bin En histograms and draw histograms and fits on canvas
  //c13->Divide(9,8);
  for(Int_t i = 0; i < vector_of_uncleanEns.size(); i++){
    c13 = new TCanvas(Form("En_backgrnd_fit_binbybin_%d",i));
    bgnd_fit_check_En.push_back(c13);
  }
  //make the fit function a pointer
  TF1 *Enbgnd = new TF1("Enbgnd",fit_funcEn,Enbckgnd1low,Enbckgnd2high,2);
  Enbgnd->SetParameters(-14.4,0.27);
  //fit background exponential background, excluding the peak
  for(Int_t i = 0; i < vector_of_uncleanEns.size(); i++){
    reject = kTRUE;
    vector_of_uncleanEns[i]->Fit(Enbgnd,"EFR0Q");
    reject = kFALSE;
    backgroundp0En.push_back(Enbgnd->GetParameter(0));
    backgroundp1En.push_back(Enbgnd->GetParameter(1));

    TF1 *fleft = new TF1("fleft",fit_funcEn,Enbckgnd1low,Enbckgnd1high,2);
    fleft->SetParameters(Enbgnd->GetParameters());
    vector_of_uncleanEns[i]->GetListOfFunctions()->Add(fleft);
    gROOT->GetListOfFunctions()->Remove(fleft);
    //vector_of_leftfit.push_back(fleft);
    TF1 *fright = new TF1("fright",fit_funcEn,Enbckgnd2low,Enbckgnd2high,2);
    fright->SetParameters(Enbgnd->GetParameters());
    vector_of_uncleanEns[i]->GetListOfFunctions()->Add(fright);
    gROOT->GetListOfFunctions()->Remove(fright);
    //vector_of_rightfit.push_back(fright);
    //c13->cd(i);
    bgnd_fit_check_En[i]->cd();
    gPad->SetLogx();
    gPad->SetLogy();
    vector_of_uncleanEns[i]->Draw("histsame");
    vector_of_uncleanEns[i]->GetXaxis()->SetRangeUser(2,10);
    fleft->Draw("same");
    fright->Draw("same");
  }

  c10000->cd();

  //calcualte and subtraction background from bin by bin En hists using fit parameters obtained from above 
  for(Int_t j = 0; j < vector_of_uncleanEns.size(); j++){
    vector_of_interEns[j]->Reset();
    for(Int_t i = 0; i < vector_of_uncleanEns[j]->GetNbinsX(); i++){
      bincontent = vector_of_uncleanEns[j]->GetBinContent(i); 
      bincenterval = vector_of_uncleanEns[j]->GetBinCenter(i);
      calculated_bgnd = 1/sqrt(exp(backgroundp1En[j] * bincenterval + backgroundp0En[j]));
      bincontent = bincontent - calculated_bgnd;
      vector_of_interEns[j]->SetBinContent(i,bincontent);
    }
    vector_of_cleanEns.push_back(vector_of_interEns[j]);
  }
  
  //sum clean En hists
  hEn_sum = hAu_Esum_vs_En->ProjectionX("hEn_sum",loweresumbin,upperesumbin);
  hEn_sum->Reset();
  for(Int_t i = 0; i < vector_of_cleanEns.size(); i++){
    hEn_sum->Add(vector_of_cleanEns[i]);
  }

  c10000->cd();

  //clone neutron enegry histogram and set range to the resonance peak of interest
  hEn_yield2 = (TH1D*)hEn_sum->Clone("hEn_yield__counts_vs_En_binbybin");
  hEn_yield2->GetXaxis()->SetRangeUser(nlow,nhigh);
  //hEn_yield2->GetYaxis()->SetRangeUser(countlow,counthigh);

  //fitting endf to Au peak obtained from bin by bin projection
  //comparing bin by bin Au yield to endf sammy
  hEn_yield3 = (TH1D*)hEn_yield2->Clone("Au_yield_endf_comparison_Enbinbybin"); 
  //hEn_yield3->GetYaxis()->SetRangeUser(countlow,counthigh);
  endf_Au197_sammyclone7 = (TGraph*)endf_Au197_sammyclone->Clone();
  c14->cd();
  gPad->SetLogy();
  hEn_yield3->SetLineColor(kRed);
  hEn_yield3->Draw();
  endf_Au197_sammyclone7->Draw("same");

  //fitting data to endf
  hEn_yield4 = (TH1D*)hEn_yield2->Clone("Au_endf_fit_Enbinbybin");
  endf_Au197_sammyclone8 = (TGraph*)endf_Au197_sammyclone->Clone();
  c15->cd();
  gPad->SetLogy();
  hEn_yield4->SetLineColor(kRed);
  hEn_yield4->Draw();
  endf_Au197_sammyclone8->Draw("same");
  
  //TF1 *endf2yieldfuncEn = new TF1("endf2yieldfuncEn",ftotalbbbEn,Enlowfitrange,Enupfitrange,1);
  TF1 *endf2yieldfuncEn = new TF1("endf2yieldfuncEn",ftotalbbbEn,4.6,Enupfitrange,1);
  endf2yieldfuncEn->SetParameter(0,0.29);
  endf_Au197_sammyclone8->Fit("endf2yieldfuncEn","MRQ");
  endf2yieldfuncEn->Draw("same");
  enft2yield_param3 = endf2yieldfuncEn->GetParameter(0);
  cout << endl << "Fit parameter from fit of endf to Au yield (bin by bin projection in En)  = " << enft2yield_param3 << endl;

  //scale data with fit parameter
  hEn_yield5 = (TH1D*)hEn_yield2->Clone("Au_endf_fit_result_Enbinbybin");
  hEn_yield5->SetTitle("Au data scaled to ENDF cross section; Neutron Energy [eV]; Cross Section [b]");
  hEn_yield5->GetXaxis()->CenterTitle(true);
  hEn_yield5->GetYaxis()->CenterTitle(true);
  endf_Au197_sammyclone9 = (TGraph*)endf_Au197_sammyclone->Clone();
  c16->cd();
  gPad->SetLogy();
  hEn_yield5->Scale(enft2yield_param3);
  //hEn_yield5->SetLineColor(kRed);
  hEn_yield5->SetLineColor(kBlack);
  hEn_yield5->SetMarkerStyle(kFullSquare);
  hEn_yield5->Draw();
  //endf_Au197_sammyclone9->SetLineColor(kBlue);
  endf_Au197_sammyclone9->SetLineColor(kRed);
  endf_Au197_sammyclone9->Draw("same");

  c10000->cd();

  //full projection
  hEn_fullunclean = hAu_Esum_vs_En->ProjectionX("hEn_fullunclean",loweresumbin,upperesumbin);
  hEn_fullclean = hAu_Esum_vs_En->ProjectionX("hEn_fullclean",loweresumbin,upperesumbin);
  hEn_fullclean->Reset();
  //perform a fit of full En histogram
  Enbgnd->SetParameters(-27,0.40);
  reject = kTRUE;
  hEn_fullunclean->Fit(Enbgnd,"ERQ");
  reject = kFALSE;
  backgroundp0Enfull = Enbgnd->GetParameter(0);
  backgroundp1Enfull = Enbgnd->GetParameter(1);
  //cout << "par[0] for 0-7MeV En fit = " << backgroundp0Enfull << ", par[1] for 0-7MeV En fit = " << backgroundp1Enfull << endl;
  //calculate and subtract the background for each bin using fit parameters obtained from the full En hist fit above
  for(Int_t i = 0; i < hEn_fullunclean->GetNbinsX(); i++){
    bincontent = hEn_fullunclean->GetBinContent(i);
    bincenterval = hEn_fullunclean->GetBinCenter(i);
    calculated_bgnd = 1/sqrt(exp(backgroundp1Enfull * bincenterval + backgroundp0Enfull));
    bincontent = bincontent - calculated_bgnd;
    hEn_fullclean->SetBinContent(i,bincontent);
  }
  //clone neutron enegry histogram and set range to the resonance peak of interest
  hEn_fullyield2 = (TH1D*)hEn_fullclean->Clone("hEn_fullyield__counts_vs_En_full");
  hEn_fullyield2->GetXaxis()->SetRangeUser(nlow,nhigh);

  //fitting endf to Au peak obtained from full projection
  //comparing full Au yield to endf sammy
  hEn_fullyield3 = (TH1D*)hEn_fullyield2->Clone("Au_yield_endf_comparison_En_full");
  endf_Au197_sammyclone10 = (TGraph*)endf_Au197_sammyclone->Clone();
  c17->cd();
  gPad->SetLogy();
  hEn_fullyield3->SetLineColor(kRed);
  hEn_fullyield3->Draw();
  endf_Au197_sammyclone10->Draw("same");

  //fitting data
  hEn_fullyield4 = (TH1D*)hEn_fullyield2->Clone("Au_endf_fit_En_full");
  endf_Au197_sammyclone11 = (TGraph*)endf_Au197_sammyclone->Clone();
  c18->cd();
  gPad->SetLogy();
  hEn_fullyield4->SetLineColor(kRed);
  hEn_fullyield4->Draw();
  endf_Au197_sammyclone11->Draw("same");

  //TF1 *endf2yieldfuncEnfull = new TF1("endf2yieldfuncEnfull",ftotalfullEn,Enlowfitrange,Enupfitrange,1); 
  TF1 *endf2yieldfuncEnfull = new TF1("endf2yieldfuncEnfull",ftotalfullEn,4.6,Enupfitrange,1); 
  endf2yieldfuncEnfull->SetParameter(0,0.29);
  endf_Au197_sammyclone11->Fit("endf2yieldfuncEnfull","MRQ");
  endf2yieldfuncEnfull->Draw("same");
  enft2yield_param4 = endf2yieldfuncEnfull->GetParameter(0);
  cout << "Fit parameter from fit of endf to Au yield (full projection in En)  = " << enft2yield_param4 << endl;

  //scale data with fit parameter
  hEn_fullyield5 = (TH1D*)hEn_fullyield2->Clone("Au_endf_fit_result_En_full");
  hEn_fullyield5->SetTitle("Au data scaled to ENDF cross section; Neutron Energy [eV]; Cross Section [b]"); 
  hEn_fullyield5->GetXaxis()->CenterTitle(true); 
  hEn_fullyield5->GetYaxis()->CenterTitle(true); 
  endf_Au197_sammyclone12 = (TGraph*)endf_Au197_sammyclone->Clone();
  c19->cd();
  gPad->SetLogy();
  hEn_fullyield5->Scale(enft2yield_param4);
  //hEn_fullyield5->SetLineColor(kRed);
  hEn_fullyield5->SetLineColor(kBlack);
  hEn_fullyield5->SetMarkerStyle(kFullSquare);
  hEn_fullyield5->Draw();
  //endf_Au197_sammyclone12->SetLineColor(kBlue);
  endf_Au197_sammyclone12->SetLineColor(kRed);
  endf_Au197_sammyclone12->Draw("same");

  
  cout << endl << "Calculating N_Au, k, N_Cd and kN_Cd...." << endl;
  //calculate kappa and then kN_Cd from kN_Au (i.e., the fit parameter)
  /*N_Au = (((density_Au * TMath::Pi() * radius_Au * radius_Au * thickness_Au)/molarmass_Au) *  AvogadroNumber);
  N_Au_error = 0.04 * N_Au;
  kappa = enft2yield_param2/N_Au; 
  kappa_error = kappa * sqrt(pow((enft2yield_param2_error/enft2yield_param2),2) + pow((N_Au_error/N_Au),2)); //kappa_error = enft2yield_param2_error/N_Au_error; 

  N_Cd114 = ((mass_Cd114/molarmass_Cd114) * AvogadroNumber) * assay_Cd114in114;
  cout << "N_Cd114 = ((mass_Cd114/molarmass_Cd114) * AvogadroNumber) * assay_Cd114in114;" << endl;
  cout << "N_Cd114 = ((" << mass_Cd114 << "/" << molarmass_Cd114 << ") * " << AvogadroNumber << ") * " << assay_Cd114in114 << " = " << N_Cd114 << endl << endl;

  N_Cd114_error = N_Cd114 * sqrt(pow((assay_Cd114in114_error/assay_Cd114in114),2) + pow((error_mass_Cd114/mass_Cd114),2));
  cout << "N_Cd114_error = N_Cd114 * sqrt(pow((assay_Cd114in114_error/assay_Cd114in114),2) + pow((error_mass_Cd114/mass_Cd114),2));" << endl;
  cout << "N_Cd114_error = "<<N_Cd114<<" * sqrt(pow(("<<assay_Cd114in114_error<<"/"<<assay_Cd114in114<<"),2) + pow(("<<error_mass_Cd114<<"/"<<mass_Cd114<<"),2))" << " = "<< N_Cd114_error << endl << endl; 
  kappaN_Cd114 = kappa * N_Cd114;
  
  //cout <<"kN_Au = " << enft2yield_param2 << ", N_Au = " << N_Au << ", kappa = " << kappa << ", N_Cd = " << N_Cd114 << ", kN_Cd = " << kappaN_Cd114 << endl << endl;
  cout <<"kN_Au = " << enft2yield_param2 << ", kN_Au error = " << enft2yield_param2_error << ", N_Au = " << N_Au << ", N_Au_error = " << N_Au_error << ", kappa = " << kappa << ", kappa_error = " << kappa_error << ", N_Cd = " << N_Cd114 << ", N_Cd114 error = " << N_Cd114_error << ", % uncertainty = " << (N_Cd114_error/N_Cd114)* 100 << ", kN_Cd = " << kappaN_Cd114 << endl << endl;*/

  
  N_Au = (((density_Au * TMath::Pi() * radius_Au * radius_Au * thickness_Au)/molarmass_Au) *  AvogadroNumber);
  N_Au_error = 0.04 * N_Au;
  kappa = enft2yield_param/N_Au; 
  kappa_error = kappa * sqrt(pow((enft2yield_param_error/enft2yield_param),2) + pow((N_Au_error/N_Au),2)); //kappa_error = enft2yield_param2_error/N_Au_error; 
  cout << "N_Au = (((density_Au * TMath::Pi() * radius_Au * radius_Au * thickness_Au)/molarmass_Au) *  AvogadroNumber);" << endl;
  cout << "N_Au = (((" << density_Au << "*" << TMath::Pi() << "*" << radius_Au << "*" << radius_Au << "*"<<thickness_Au << ")/" << molarmass_Au << ")*"<<AvogadroNumber << ");" << endl;  
  cout << "N_Au_error = 0.04 * N_Au; = " << N_Au_error << endl << endl;

  N_Cd114 = ((mass_Cd114/molarmass_Cd114) * AvogadroNumber) * assay_Cd114in114;
  cout << "N_Cd114 = ((mass_Cd114/molarmass_Cd114) * AvogadroNumber) * assay_Cd114in114;" << endl;
  cout << "N_Cd114 = ((" << mass_Cd114 << "/" << molarmass_Cd114 << ") * " << AvogadroNumber << ") * " << assay_Cd114in114 << " = " << N_Cd114 << endl << endl;

  N_Cd114_error = N_Cd114 * sqrt(pow((assay_Cd114in114_error/assay_Cd114in114),2) + pow((error_mass_Cd114/mass_Cd114),2));
  cout << "N_Cd114_error = N_Cd114 * sqrt(pow((assay_Cd114in114_error/assay_Cd114in114),2) + pow((error_mass_Cd114/mass_Cd114),2));" << endl;
  cout << "N_Cd114_error = "<<N_Cd114<<" * sqrt(pow(("<<assay_Cd114in114_error<<"/"<<assay_Cd114in114<<"),2) + pow(("<<error_mass_Cd114<<"/"<<mass_Cd114<<"),2))" << " = "<< N_Cd114_error << endl << endl; 
  kappaN_Cd114 = kappa * N_Cd114;
  
  cout <<"kN_Au = " << enft2yield_param << ", kN_Au error = " << enft2yield_param_error << ", N_Au = " << N_Au << ", N_Au_error = " << N_Au_error << ", kappa = " << kappa << ", kappa_error = " << kappa_error << ", N_Cd = " << N_Cd114 << ", N_Cd114 error = " << N_Cd114_error << ", % uncertainty = " << (N_Cd114_error/N_Cd114)* 100 << ", kN_Cd = " << kappaN_Cd114 << endl << endl;

  //pass kappa and number of atoms to subtract3D to be passed to main
  kappacopy = kappa;
  kappacopy_uncertainty = kappa_error; //kappacopy_uncertainty = 0.00001; // kappa uncertainty not yet determined
  numofatomsCd114 = N_Cd114;
  numofatomsCd114uncertainty = N_Cd114_error; //numofatomsCd114uncertainty = 0.00005; //N_Cd114 not determined


  
 







  //diagnostics
  //canvas showing background and peak regions in TOF
  htof_diagnostic = hAu_Esum_vs_TOF->ProjectionX("htof_counts_vs_tof",loweresumbin,upperesumbin);
  htof_diagnostic->SetTitle("Background and Peaks Regions in TOF; Time-of-Flight [ns]; Counts");
  htof_diagnostic->GetXaxis()->CenterTitle(true);
  htof_diagnostic->GetYaxis()->CenterTitle(true);
  htof_diagnostic->GetXaxis()->SetRangeUser(500000,850000);
  c100->cd();
  htof_diagnostic->Draw();
  c100->Update();
  Double_t yMin = 3606;   //4042
  Double_t yMax = 4862;   //5500
  TLine *lyn1 = new TLine(backgrnd1low,yMin,backgrnd1low,yMax);
  TLine *lyn2 = new TLine(backgrnd1high,yMin,backgrnd1high,yMax);
  TLine *lyn3 = new TLine(backgrnd2low,yMin,backgrnd2low,yMax);
  TLine *lyn4 = new TLine(backgrnd2high,yMin,backgrnd2high,yMax);
  lyn1->SetLineColor(kRed);
  lyn2->SetLineColor(kRed);
  lyn3->SetLineColor(kRed);
  lyn4->SetLineColor(kRed);
  lyn1->SetLineWidth(2);
  lyn2->SetLineWidth(2);
  lyn3->SetLineWidth(2);
  lyn4->SetLineWidth(2);
  lyn1->Draw();
  lyn2->Draw();
  lyn3->Draw();
  lyn4->Draw();

  //canvas showing background and peak regions in En
  hEn_diagnostic = hAu_Esum_vs_En->ProjectionX("hEn_counts_vs_En",loweresumbin,upperesumbin);
  hEn_diagnostic->GetXaxis()->SetRangeUser(1.3,35.0);
  c101->cd();
  hEn_diagnostic->Draw();
  gPad->SetLogx();
  c101->Update();
  Double_t yMin2 = 23000;   
  Double_t yMax2 = 5500;
  TLine *lynn1 = new TLine(Enbckgnd1low,yMin2,Enbckgnd1low,yMax2);
  TLine *lynn2 = new TLine(Enbckgnd1high,yMin2,Enbckgnd1high,yMax2);
  TLine *lynn3 = new TLine(Enbckgnd2low,yMin2,Enbckgnd2low,yMax2);
  TLine *lynn4 = new TLine(Enbckgnd2high,yMin2,Enbckgnd2high,yMax2);
  lynn1->SetLineColor(kRed);
  lynn2->SetLineColor(kRed);
  lynn3->SetLineColor(kRed);
  lynn4->SetLineColor(kRed);
  lynn1->SetLineWidth(2);
  lynn2->SetLineWidth(2);
  lynn3->SetLineWidth(2);
  lynn4->SetLineWidth(2);
  lynn1->Draw();
  lynn2->Draw();
  lynn3->Draw();
  lynn4->Draw();

  //canvas showing total, capture and background in TOF
  hcapture_clone = (TH1D*)hcapture->Clone("hcapture_clone");
  hcapture_clone->GetYaxis()->SetRangeUser(5,700000);
  htotal_clone = (TH1D*)htotal->Clone("htotal_clone");
  hbackground_clone = (TH1D*)hbackground->Clone("hbackground_clone");
  hcapture_clone->SetTitle("Background Diagnostics; Esum [MeV]; Counts");
  hcapture_clone->GetXaxis()->CenterTitle(true);
  hcapture_clone->GetYaxis()->CenterTitle(true);
  c102->cd();
  hcapture_clone->SetLineColor(kRed);
  hcapture_clone->SetLineWidth(2);
  hcapture_clone->Draw("hist");
  htotal_clone->SetLineColor(kBlue);  //kYellow kCyan
  htotal_clone->SetLineWidth(2);
  htotal_clone->Draw("histsame");
  hbackground_clone->SetLineColor(kViolet);
  hbackground_clone->SetLineWidth(2);
  hbackground_clone->Draw("histsame");

  //canvas showing total, capture and background in En
  hcapture_En_clone = (TH1D*)hcapture_En->Clone("hcapture_En_clone");
  hcapture_En_clone->GetYaxis()->SetRangeUser(5,700000);
  htotal_En_clone = (TH1D*)htotal_En->Clone("htotal_En_clone");
  hbackground_En_clone = (TH1D*)hbackground_En->Clone("hbackground_En_clone");
  c103->cd();
  hcapture_En_clone->SetLineColor(kRed);
  hcapture_En_clone->Draw("hist");
  htotal_En_clone->SetLineColor(kYellow);  
  htotal_En_clone->Draw("histsame");
  hbackground_En_clone->SetLineColor(kViolet);
  hbackground_En_clone->Draw("histsame");
    
  //comparing blocking times
  /*TFile *file_0ns = new TFile("/data/lansce/analysis/summed_files/Sum_Stage1_Histograms_Au_108569_108579_10ns_CW_0ns_CBT_0ns_DEBT.root");
  TH3D *hEsum_0ns = (TH3D*)file_0ns->Get("En_Etot_Mcl");
  TH2D *hEsum_0ns_yx = (TH2D*)hEsum_0ns->Project3D("yx2");
  TH1D *hEsum_0ns_yx_back1 = hEsum_0ns_yx->ProjectionY("0ns_blocking_back1",Enbckgnd1lowbin,Enbckgnd1highbin);
  TH1D *hEsum_0ns_yx_back2 = hEsum_0ns_yx->ProjectionY("0ns_blocking_back2",Enbckgnd2lowbin,Enbckgnd2highbin);
  TH1D *hEsum_0ns_yx_back = (TH1D*)hEsum_0ns_yx_back1->Clone("0ns_yx_back");
  hEsum_0ns_yx_back->Add(hEsum_0ns_yx_back2);                                                                     
  hEsum_0ns_yx_back->Scale(2);                                                                                          //total background
  TH1D *hEsum_0ns_yx_total = hEsum_0ns_yx->ProjectionY("0ns_blocking_total",Enbckgnd1highbin,Enbckgnd2lowbin);          //total
  TH1D *hEsum_0ns_yx_capture = (TH1D*)hEsum_0ns_yx_total->Clone("0ns_yx_capture");
  hEsum_0ns_yx_capture->Add(hEsum_0ns_yx_back,-1);                                                                      //capture

  TFile *file_50ns = new TFile("/data/lansce/analysis/summed_files/Sum_Stage1_Histograms_Au_108569_108579_10ns_CW_50ns_CBT_0ns_DEBT.root");
  TH3D *hEsum_50ns = (TH3D*)file_50ns->Get("En_Etot_Mcl");
  TH2D *hEsum_50ns_yx = (TH2D*)hEsum_50ns->Project3D("yx3");
  TH1D *hEsum_50ns_yx_back1 = hEsum_50ns_yx->ProjectionY("50ns_blocking_back1",Enbckgnd1lowbin,Enbckgnd1highbin);
  TH1D *hEsum_50ns_yx_back2 = hEsum_50ns_yx->ProjectionY("50ns_blocking_back2",Enbckgnd2lowbin,Enbckgnd2highbin);
  TH1D *hEsum_50ns_yx_back = (TH1D*)hEsum_50ns_yx_back1->Clone("50ns_yx_back");
  hEsum_50ns_yx_back->Add(hEsum_50ns_yx_back2);                                                                     
  hEsum_50ns_yx_back->Scale(2);                                                                                         //total background
  TH1D *hEsum_50ns_yx_total = hEsum_50ns_yx->ProjectionY("50ns_blocking_total",Enbckgnd1highbin,Enbckgnd2lowbin);       //total
  TH1D *hEsum_50ns_yx_capture = (TH1D*)hEsum_50ns_yx_total->Clone("50ns_yx_capture");
  hEsum_50ns_yx_capture->Add(hEsum_50ns_yx_back,-1);                                                                    //capture

  TFile *file_100ns = new TFile("/data/lansce/analysis/summed_files/Sum_Stage1_Histograms_Au_108569_108579_10ns_CW_100ns_CBT_0ns_DEBT.root");
  TH3D *hEsum_100ns = (TH3D*)file_100ns->Get("En_Etot_Mcl");
  TH2D *hEsum_100ns_yx = (TH2D*)hEsum_100ns->Project3D("yx4");
  TH1D *hEsum_100ns_yx_back1 = hEsum_100ns_yx->ProjectionY("100ns_blocking_back1",Enbckgnd1lowbin,Enbckgnd1highbin);
  TH1D *hEsum_100ns_yx_back2 = hEsum_100ns_yx->ProjectionY("100ns_blocking_back2",Enbckgnd2lowbin,Enbckgnd2highbin);
  TH1D *hEsum_100ns_yx_back = (TH1D*)hEsum_100ns_yx_back1->Clone("100ns_yx_back");
  hEsum_100ns_yx_back->Add(hEsum_100ns_yx_back2);                                                                     
  hEsum_100ns_yx_back->Scale(2);                                                                                         //total background
  TH1D *hEsum_100ns_yx_total = hEsum_100ns_yx->ProjectionY("100ns_blocking_total",Enbckgnd1highbin,Enbckgnd2lowbin);     //total
  TH1D *hEsum_100ns_yx_capture = (TH1D*)hEsum_100ns_yx_total->Clone("100ns_yx_capture");
  hEsum_100ns_yx_capture->Add(hEsum_100ns_yx_back,-1);                                                                   //capture

  TFile *file_200ns = new TFile("/data/lansce/analysis/summed_files/Sum_Stage1_Histograms_Au_108569_108579_10ns_CW_200ns_CBT_0ns_DEBT.root");
  TH3D *hEsum_200ns = (TH3D*)file_200ns->Get("En_Etot_Mcl");
  TH2D *hEsum_200ns_yx = (TH2D*)hEsum_200ns->Project3D("yx5");
  TH1D *hEsum_200ns_yx_back1 = hEsum_200ns_yx->ProjectionY("200ns_blocking_back1",Enbckgnd1lowbin,Enbckgnd1highbin);
  TH1D *hEsum_200ns_yx_back2 = hEsum_200ns_yx->ProjectionY("200ns_blocking_back2",Enbckgnd2lowbin,Enbckgnd2highbin);
  TH1D *hEsum_200ns_yx_back = (TH1D*)hEsum_200ns_yx_back1->Clone("200ns_yx_back");
  hEsum_200ns_yx_back->Add(hEsum_200ns_yx_back2);                                                                     
  hEsum_200ns_yx_back->Scale(2);                                                                                         //total background
  TH1D *hEsum_200ns_yx_total = hEsum_200ns_yx->ProjectionY("200ns_blocking_total",Enbckgnd1highbin,Enbckgnd2lowbin);     //total
  TH1D *hEsum_200ns_yx_capture = (TH1D*)hEsum_200ns_yx_total->Clone("200ns_yx_capture");
  hEsum_200ns_yx_capture->Add(hEsum_200ns_yx_back,-1);                                                                   //capture

  TFile *file_300ns = new TFile("/data/lansce/analysis/summed_files/Sum_Stage1_Histograms_Au_108569_108579_10ns_CW_300ns_CBT_0ns_DEBT.root");
  TH3D *hEsum_300ns = (TH3D*)file_300ns->Get("En_Etot_Mcl");
  TH2D *hEsum_300ns_yx = (TH2D*)hEsum_300ns->Project3D("yx6");
  TH1D *hEsum_300ns_yx_back1 = hEsum_300ns_yx->ProjectionY("300ns_blocking_back1",Enbckgnd1lowbin,Enbckgnd1highbin);
  TH1D *hEsum_300ns_yx_back2 = hEsum_300ns_yx->ProjectionY("300ns_blocking_back2",Enbckgnd2lowbin,Enbckgnd2highbin);
  TH1D *hEsum_300ns_yx_back = (TH1D*)hEsum_300ns_yx_back1->Clone("300ns_yx_back");
  hEsum_300ns_yx_back->Add(hEsum_300ns_yx_back2);                                                                     
  hEsum_300ns_yx_back->Scale(2);                                                                                         //total background
  TH1D *hEsum_300ns_yx_total = hEsum_300ns_yx->ProjectionY("300ns_blocking_total",Enbckgnd1highbin,Enbckgnd2lowbin);     //total
  TH1D *hEsum_300ns_yx_capture = (TH1D*)hEsum_300ns_yx_total->Clone("300ns_yx_capture");
  hEsum_300ns_yx_capture->Add(hEsum_300ns_yx_back,-1);                                                                   //capture

  TFile *file_1000ns = new TFile("/data/lansce/analysis/summed_files/Sum_Stage1_Histograms_Au_108569_108579_10ns_CW_1000ns_CBT_0ns_DEBT.root");
  TH3D *hEsum_1000ns = (TH3D*)file_1000ns->Get("En_Etot_Mcl");
  TH2D *hEsum_1000ns_yx = (TH2D*)hEsum_1000ns->Project3D("yx7");
  TH1D *hEsum_1000ns_yx_back1 = hEsum_1000ns_yx->ProjectionY("1000ns_blocking_back1",Enbckgnd1lowbin,Enbckgnd1highbin);
  TH1D *hEsum_1000ns_yx_back2 = hEsum_1000ns_yx->ProjectionY("1000ns_blocking_back2",Enbckgnd2lowbin,Enbckgnd2highbin);
  TH1D *hEsum_1000ns_yx_back = (TH1D*)hEsum_1000ns_yx_back1->Clone("1000ns_yx_back");
  hEsum_1000ns_yx_back->Add(hEsum_1000ns_yx_back2);                                                                     
  hEsum_1000ns_yx_back->Scale(2);                                                                                         //total background
  TH1D *hEsum_1000ns_yx_total = hEsum_1000ns_yx->ProjectionY("1000ns_blocking_total",Enbckgnd1highbin,Enbckgnd2lowbin);       //total
  TH1D *hEsum_1000ns_yx_capture = (TH1D*)hEsum_1000ns_yx_total->Clone("1000ns_yx_capture");
  hEsum_1000ns_yx_capture->Add(hEsum_1000ns_yx_back,-1);                                                                  //capture

  c104->cd();
  hEsum_0ns_yx_capture->SetLineColor(kYellow);
  hEsum_0ns_yx_capture->Draw("hist");
  hEsum_50ns_yx_capture->SetLineColor(kOrange);
  hEsum_50ns_yx_capture->Draw("histsame");
  hEsum_100ns_yx_capture->SetLineColor(48);
  hEsum_100ns_yx_capture->Draw("histsame");
  hEsum_200ns_yx_capture->SetLineColor(54);
  hEsum_200ns_yx_capture->Draw("histsame");
  hEsum_300ns_yx_capture->SetLineColor(28);
  hEsum_300ns_yx_capture->Draw("histsame");
  hEsum_1000ns_yx_capture->SetLineColor(1);
  hEsum_1000ns_yx_capture->Draw("histsame");
  c104->Update();*/
  

  fileout->cd();
  //write histograms and canvases
  hAu_En3D->Write();
  hAu_Esum_vs_En->Write();
  hAu_TOF3D->Write();
  hAu_Esum_vs_TOF->Write();
  
  hbackground1->Write();
  hbackground2->Write();
  hbackground->Write();
  htotal->Write();
  hcapture->Write();

  for(size_t i = 0; i <  vector_of_uncleantofs.size(); i++){  //unclean bin by bin tof hists
    vector_of_uncleantofs[i]->Write("hcount_vs_tof_unclean"); 
  } 
  c2->Write();
  for(size_t i = 0; i < vector_of_cleantofs.size(); i++){    //clean bin by bin tof hists
    vector_of_cleantofs[i]->Write("hcount_vs_tof_clean");
  }
  c3->Write();
  for(Int_t i = 0; i < bgnd_fit_check.size(); i++){            //fit checks
    bgnd_fit_check[i]->Write();
  }
  htof_sum->Write();                                         //sum of clean bin by bin hists (TOF)
  hAu_yield->Write();
  hAu_yield2->Write();                                       //zoom in to 4.9eV peak

  htof_fullunclean->Write();                                 //unclean
  c5->Write();                                               //fit checks
  htof_fullclean->Write();                                   //clean (equivalent to sum of clean bin by bin hists) (TOF)
  hAu_fullyield->Write();
  hAu_fullyield2->Write();                                   //zoom in to 4.9eV peak

  c6->Write();
  c7->Write();
  c8->Write();
  c9->Write();

  c10->Write();
  c11->Write();
  c12->Write();

  //c13->Write();
  for(Int_t i = 0; i < bgnd_fit_check_En.size(); i++){
    bgnd_fit_check_En[i]->Write();
  }
  hEn_sum->Write();
  hEn_yield2->Write();
  c14->Write();
  c15->Write();
  c16->Write();

  hEn_fullunclean->Write();
  hEn_fullclean->Write();
  hEn_fullyield2->Write();
  c17->Write();
  c18->Write();
  c19->Write();

  //write diagnostic canvases
  c100->Write();
  c101->Write();
  c102->Write();
  c103->Write();
  c104->Write();


  fileout->Write();
}
