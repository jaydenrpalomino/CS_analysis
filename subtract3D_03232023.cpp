#include "subtract3D.h"
#include "protonscalers.h"
#include "normfactor.h"
#include "subtractpb.h"
#include "norm_Au.h"

using namespace std;



//convert En (eV) to TOF (ns)
Double_t En22tof(Double_t En1){
  //TOF = sqrt((0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/(En1 * speedoflight * speedoflight))*1e9;
  //return sqrt((0.5 * 939.565413e6 * 20.234 * 20.234)/(En1 * 2.99792458e8 * 2.99792458e8))*1e9;
  return (20.234*sqrt((939.565379e6)/(2*En1*pow(2.997924589e8,2)))*(1e9));
}

//convert TOF (ns) to En (eV)
Double_t tof22En(Double_t tof1){
  //En = (0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/((tof1)/1e9)/((tof1)/1e9)/(speedoflight * speedoflight);
  //return (0.5 * 939.565413e6 * 20.234 * 20.234)/((tof1)/1e9)/((tof1)/1e9)/(2.99792458e8 * 2.99792458e8);
  //return 0.5*(939.565379e6/pow(2.997924589e8,2))*pow(((20.234*1e9)/(tof1)),2)*pow(1e9,2);
  //return 0.5*(939.565379e6/pow(2.997924589e8,2))*pow(((20.234)/(tof1*1e9)),2);
  return (0.5 * 939.565379e6 * 20.234 * 20.234)/((tof1)/1e9)/((tof1)/1e9)/(2.99792458e8 * 2.99792458e8);
}


void subtract3D(TH3D* &hist3D_primary, vector<TH3D*> &hist3D_secondary, int primary, vector<int> secondary, vector<Double_t> ratios, vector<Double_t> normfactors, TH1D* &histofyield,vector<vector<vector<TH1D*>>> &vhprim_yield,TH1D* &histofrawprim1D,TH1D* &histofyield_rebinned,vector<vector<vector<TH1D*>>> &vhprim_yield_rebinned,TH1D* &histofrawprim1D_rebinned,Double_t &kappa, Double_t &kappa_uncertainty, Double_t &numofatoms_Cd114, Double_t &numofatoms_Cd114uncertainty,vector<Double_t> &Cd114qvaluewinlow,vector<Double_t> &Cd114qvaluewinhigh,vector<Double_t> &Bariumrangelow,vector<Double_t> &Bariumrangehigh,vector<Int_t> &Multcutlow, vector<Int_t> &Multcuthigh){ 

  //output file path
  TFile *fileout = new TFile("/data/lansce/analysis/yields/hCd114_all.root","RECREATE");
  
  //define histograms
  TH3D *hprimary,*hprimary_sub,*hsecondary_Pb208_Au,*hsecondary_Pb208_Au_rebinned,*hprimaryn,*hscalefactors,*hprimary_rebinned,*hprimary_sub_rebinned;
  TH2D *hprimary_yx,*hprimary_sub_yx,*hsecondary_yx;
  TH1D *hprimary_yx_projx,*hprimary_yx_projy,*hprimary_sub_yx_projx,*hprimary_sub_yx_projy;
  TH1D *hsecondary_yx_projx,*hsecondary_yx_projy,*hsecondary_112_yx_projx,*hsecondary_113_yx_projx;
   
  vector<TH3D*> vprimary_hists,vsecondary_hists,vprimary_histsbbb,vsecondary_histsbbb,vscalefactors;
  vector<TH2D*> secondary2D;
  vector<TH1D*> secondary1D_projx,secondary1D_projy,vprimary_bfPb,vprimary_afPb,vpb_scaled;

  TCanvas *c10000 = new TCanvas();                     // for changing canvas paths

  //target props
  Double_t mass_Cd114_target = 98.0, err_mass_Cd114_target = 0.1, err_mass_sec = 0.1;  //in mg
  vector<Double_t> mass_sec_targets = {95.7,10.7,16.3};                                //in mg
  
  //q value windows
  vector<Double_t> Cd114_low = {5.1,5.1}, Cd114_high = {6.85,6.80};
  //vector<Double_t> Cd114_low = {5.1,5.1,5.1}, Cd114_high = {6.50,6.80,6.85};
  //vector<Double_t> Cd114_low = {5.1,5.1,5.4,5.4,5.5}, Cd114_high = {6.5,6.8,6.5,6.8,6.8}; 
  //vector<Double_t> Cd114_low = {5.1,5.1,5.5,5.4,5.4}, Cd114_high = {6.5,6.8,6.8,6.5,6.8}; 
  //old: vector<Double_t> Cd114_low = {5.5,5.4,5.4}, Cd114_high = {6.8,6.5,6.8};
  vector<Int_t> Cd114lowbin, Cd114highbin;  

  //Ba integation ranges
  //vector<Double_t> ba_low = {7.50,7.50,7.50,7.50,7.50}, ba_high = {9.50,9.25,9.00,8.75,8.50};
  //vector<Double_t> ba_low = {7.50,7.50,7.50}, ba_high = {9.50,9.00,8.50};
  vector<Double_t> ba_low = {7.50,7.50}, ba_high = {9.50,9.00};
  //vector<Double_t> ba_low = {7.5,9.1}, ba_high = {9.5,9.5};//vector<Double_t> ba_low = {7.5}, ba_high = {9.5};  
  //vector<Double_t> ba_low = {7.5,7.5,8.6,8.6}, ba_high = {9.5,8.6,9.3,9.5}; //vector<Double_t> ba_low = {7.5,7.5,7.9,4.2}, ba_high = {9.5,8.6,8.6,5.2}; 
  
  //Ba peaks projection boundaries
  //Double_t lower_bound = 5.0, upper_bound = 400000.0; 

  //vector of multiplicities
  //vector<int> low_mult = {3,3,4,4}, high_mult = {6,7,6,7};                                  //list is bin numbers: bin3 corresponds to multiplicity 2  
  vector<Int_t> vmultlow = {3,3}, vmulthigh = {6,7};      //mult range for diagnostic and yield determination (list is bin numbers: bin3 corresponds to multiplicity 2)
  //vector<Int_t> vmultlow = {3}, vmulthigh = {7};

  vector<Int_t> checkbins = {661,756,842,910,1160,1515};                         //bin numbers at which scaling factors are checked
  vector<Double_t> vEnlow = {35.0, 56.098, 121.323,461.0,232.0,537.0,666.739};   //1st & 4nd non-res regions,2nd and 3rd on resonance 5th edge of big res, 6th small res
  vector<Double_t> vEnhigh = {45.0, 56.7471, 122.713, 490.0,242.0,574.0,674.437};
  //vector<Double_t> vEnlow = {35.0,461.0,232.0,537.0};           
  //vector<Double_t> vEnhigh = {45.0, 490.0,242.0,574.0};
  vector<Int_t> Enlowbin,Enhighbin;  

  //rebin: vrebinfactor = {1,2,4,10,20}, binsperdec = {200,100,50,20,10};         
  /*hist3D_primary->RebinX(20);
    for(Int_t i = 0; i < hist3D_secondary.size(); i++){
    hist3D_secondary[i]->RebinX(20);
    }*/
  
  //Get histogram to be subtracted; hprimary is be used as a check of subtractions
  hprimary = (TH3D*)hist3D_primary->Clone("hprimary");
  hprimary_sub = (TH3D*)hist3D_primary->Clone("hprimary_sub"); 
  //hist for axes setting
  hprimaryn = (TH3D*)hist3D_primary->Clone("hprimarynn");   //set axis and vector sizes
  TAxis *EnAxis = hprimaryn->GetXaxis();
  TAxis *EsumAxis = hprimaryn->GetYaxis();
  TAxis *MultAxis = hprimaryn->GetZaxis();

  //Cd114 window bins
  for(Int_t qvwindow = 0; qvwindow < Cd114_low.size(); qvwindow++){
    Cd114lowbin.push_back(EsumAxis->FindBin(Cd114_low[qvwindow]));
    Cd114highbin.push_back(EsumAxis->FindBin(Cd114_high[qvwindow]));
  }

  //En gates over which scatter subtraction is checked  
  for(Int_t Engate = 0; Engate < vEnlow.size(); Engate++){
    Enlowbin.push_back(EnAxis->FindBin(vEnlow[Engate]));
    Enhighbin.push_back(EnAxis->FindBin(vEnhigh[Engate]));
  }
 
  //2d vector for checking scale factor as a function of mult
  vector<vector<TGraph*>> vgraph;
  vgraph.resize(ba_low.size(),vector<TGraph*>(checkbins.size(),new TGraph()));
  
  vector<vector<TCanvas*>> vscalefactorsgraphs;
  vscalefactorsgraphs.resize(ba_low.size(),vector<TCanvas*>(checkbins.size(),new TCanvas()));

  for(Int_t barange = 0; barange < ba_low.size(); barange++){
    for(Int_t binnum = 0; binnum < checkbins.size(); binnum++){
      vgraph[barange][binnum] = new TGraph();
      //vgraph[barange][binnum]->SetNameTitle(Form("Esum_%g_%g_MeV_%d_bin",ba_low[barange],ba_high[barange],checkbins[binnum]),Form("Esum_%g_%g_MeV_%d_bin",ba_low[barange],ba_high[barange],checkbins[binnum]));
      vgraph[barange][binnum]->SetNameTitle(Form("tgraph_%g_%g_MeV_%d_bin",ba_low[barange],ba_high[barange],checkbins[binnum]),Form("Esum_%g_%g_MeV_%d_bin",ba_low[barange],ba_high[barange],checkbins[binnum]));
      vgraph[barange][binnum]->GetXaxis()->SetTitle("Multiplicity");
      vgraph[barange][binnum]->GetYaxis()->SetTitle("Scale Factor");
      vgraph[barange][binnum]->GetXaxis()->CenterTitle(true);
      vgraph[barange][binnum]->GetYaxis()->CenterTitle(true);

      vscalefactorsgraphs[barange][binnum] = new TCanvas(Form("ctgraph_%g_%g_MeV_%d_bin",ba_low[barange],ba_high[barange],checkbins[binnum]),Form("Esum_%g_%g_MeV_%d_bin",ba_low[barange],ba_high[barange],checkbins[binnum]));
    }
  }
 
  //3d vector of 1D hists  and canvas for checking subtraction check
  vector<vector<vector<TH1D*>>> vprimbf;
  vector<vector<vector<TH1D*>>> vprimaf;
  vector<vector<vector<TH1D*>>> vpbscaled;
  vector<vector<vector<TCanvas*>>> subdiagnostics;   //canvas
  vector<vector<vector<TCanvas*>>> yielddiagnostics; //canvas

  vprimbf.resize(ba_low.size());
  vprimaf.resize(ba_low.size());
  vpbscaled.resize(ba_low.size());
  //subdiagnostics.resize(ba_low.size());
  subdiagnostics.resize(ba_low.size(),vector<vector<TCanvas*>>(hprimaryn->GetNbinsZ(),vector<TCanvas*>(vEnlow.size())));
  yielddiagnostics.resize(ba_low.size(),vector<vector<TCanvas*>>(hprimaryn->GetNbinsZ(),vector<TCanvas*>(vEnlow.size())));
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    vprimbf[barange].resize(hprimaryn->GetNbinsZ());
    vprimaf[barange].resize(hprimaryn->GetNbinsZ());
    vpbscaled[barange].resize(hprimaryn->GetNbinsZ());
    //subdiagnostics.resize(hprimaryn->GetNbinsZ());
    for(int mult = 0; mult < hprimaryn->GetNbinsZ(); mult++){
      vprimbf[barange][mult].resize(vEnlow.size());
      vprimaf[barange][mult].resize(vEnlow.size());
      vpbscaled[barange][mult].resize(vEnlow.size());
      //subdiagnostics[barange][mult].resize(vEnlow.size());
    }
  }
  //constructing individual 1D hist
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int mult = 0; mult < hprimaryn->GetNbinsZ(); mult++){
      for(Int_t Engate = 0; Engate < vEnlow.size(); Engate++){	
	vprimbf[barange][mult][Engate] = new TH1D();
	vprimaf[barange][mult][Engate] = new TH1D();
	vpbscaled[barange][mult][Engate] = new TH1D();
	//subdiagnostics[barange][mult][Engate] = new TCanvas(Form("subdiag_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));
	//yielddiagnostics[barange][mult][Engate] = new TCanvas(Form("yield_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));
	subdiagnostics[barange][mult][Engate] = new TCanvas(Form("subdiag_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]),Form("subdiag_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));
	yielddiagnostics[barange][mult][Engate] = new TCanvas(Form("yield_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]),Form("yield_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));
      }
    }
  }

  //vector for slide show
  vector<vector<vector<TH1D*>>> vprimaf_slides;      // for slides
  vprimaf_slides.resize(ba_low.size());
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    vprimaf_slides[barange].resize(hprimaryn->GetNbinsZ());
    for(Int_t mult = 0; mult < hprimaryn->GetNbinsZ(); mult++){
      vprimaf_slides[barange][mult].resize(hprimaryn->GetNbinsX());
    }
  }
  //constructing individual 1D hist
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int mult = 0; mult < hprimaryn->GetNbinsZ(); mult++){
      for(Int_t Engate = 0; Engate < hprimaryn->GetNbinsX(); Engate++){
	vprimaf_slides[barange][mult][Engate] = new TH1D();
      }
    }
  }

  cout << endl;  
  //output file path
  //TFile *fileout = new TFile("/data/lansce/analysis/yields/hCd114_all.root","RECREATE");
  cout << endl << "******************** SUBTRACTING CONTAMINANTS TO GET YIELD *************************" << endl << endl;
  
  //read assay info for Cd isotopes via assay.txt
  int row = 8;
  int column = 8;
  Double_t assay[8][8];
  //in assay_all.txt
  //lines: line 1 = Cd114 line 2 = Cd113 line 3 = Cd112 line 4 = Cd111 line 5 = Cd110 line 6 = Cd108 line 7 = Cd106 line 8 = Pb208
  //columns: %114Cd %113Cd %112Cd %111Cd %110Cd %108Cd %106Cd %208Pb  
  ifstream assay_file("/home/kta38/lansce/Analysis/lansce_analysis/assay.txt");
  for(int i = 0; i < row; i ++){
    for(int j = 0; j < column; j++){
      assay_file >> assay[i][j];
      //cout << assay[i][j] << endl;
    }
  }

  Double_t assay_error[8][8];
  ifstream assay_error_file("/home/kta38/lansce/Analysis/lansce_analysis/assay_errors.txt");
  for(int i = 0; i < row; i ++){
    for(int j = 0; j < column; j++){
      assay_error_file >> assay_error[i][j];
      //cout << assay_error[i][j] << endl;
    }
  }
  
  //assignment of assay lines to the input primary and secondary isotopes
  //we will be accessing the relevant info with the assay[][] array via:
  //assay[primary_assay][secondary_assay[i]]
  int primary_assay = -1;
  vector<Int_t> secondary_assay;
  if(primary == 114){
    primary_assay = 0;
  }else if(primary == 113){
    primary_assay = 1;
  }else if(primary == 112){
    primary_assay = 2;
  }else if(primary == 111){
    primary_assay = 3;
  }else if(primary == 110){
    primary_assay = 4;
  }else{
    primary_assay = 5;
  }

  for(Int_t i = 0; i < secondary.size(); i++){
    if(secondary[i] == 114){
      secondary_assay.push_back(0);
    }else if(secondary[i] == 113){
      secondary_assay.push_back(1);
    }else if(secondary[i] == 112){
      secondary_assay.push_back(2);
    }else if(secondary[i] == 111){
      secondary_assay.push_back(3);
    }else if(secondary[i] == 110){
      secondary_assay.push_back(4);
    }else if(secondary[i] == 108){
      secondary_assay.push_back(5);
    }else if(secondary[i] == 106){
      secondary_assay.push_back(6);
    }else if(secondary[i] == 208){
      secondary_assay.push_back(7);
    }
  } 
  
  //mass of targets
  Double_t primary_mass;
  vector<Double_t> secondary_mass;
  if(primary == 114){
    primary_mass = 98.0;
  }else if(primary == 113){
    primary_mass = 10.7;
  }else if(primary == 112){
    primary_mass = 95.7;
  }else if(primary == 111){
    primary_mass = 95.8;
  }else if(primary == 110){
    primary_mass = 96.4;
  }else{
    cout << "Invalid primary nucleus!!! Currently we support 114, 113, or 112" << endl;
    exit(1);
  }
  
  for(Int_t i = 0; i < secondary.size(); i++){
    if(secondary[i] == 114){
      secondary_mass.push_back(98.0);
    }else if(secondary[i] == 113){
      secondary_mass.push_back(10.7);
    }else if(secondary[i] == 112){
      secondary_mass.push_back(95.7);
    }else if(secondary[i] == 111){
      secondary_mass.push_back(95.8);
    }else if(secondary[i] == 110){
      secondary_mass.push_back(96.4);
    }else if(secondary[i] == 108){ 
      secondary_mass.push_back(0.0);    
    }else if(secondary[i] == 106){       
      secondary_mass.push_back(0.0);  
    }else if(secondary[i] == 208){
      secondary_mass.push_back(158.2);
    }
  }

  //Relative atomic masses of Cd isotopes; published by M. Wang, G. Audi, A.H. Wapstra, F.G. Kondev, M. MacCormick, X. Xu1, and B. Pfeiffer in The AME2012 Atomic Mass Evaluation
  Double_t primary_molar_mass;
  vector<Double_t> secondary_molar_mass;
  if(primary == 114){
    primary_molar_mass = 113.90336509;
  }else if(primary == 113){
    primary_molar_mass = 112.90440813;
  }else if(primary == 112){
    primary_molar_mass = 111.90276287;
  }else if(primary == 111){
    primary_molar_mass = 110.90418287;
  }else if(primary == 110){
    primary_molar_mass = 109.90300661;
  }

  for(Int_t i = 0; i < secondary.size(); i++){
    if(secondary[i] == 114){
      secondary_molar_mass.push_back(113.90336509);
    }else if(secondary[i] == 113){
      secondary_molar_mass.push_back(112.90440813);
    }else if(secondary[i] == 112){
      secondary_molar_mass.push_back(111.90276287);
    }else if(secondary[i] == 111){
      secondary_molar_mass.push_back(110.90418287);
    }else if(secondary[i] == 110){
      secondary_molar_mass.push_back(109.90300661);
    }else if(secondary[i] == 108){ 
      secondary_molar_mass.push_back(107.9041834);
    }else if(secondary[i] == 106){       
      secondary_molar_mass.push_back(105.9064599); 
    }else if(secondary[i] == 208){
      secondary_molar_mass.push_back(207.9766525);
    }
  }
  
  //get ratios  
  //ratios will be calculated based on proton scalers such that
  //the first element of ratios will be primary/secondary[0], 
  //the second element of ratios will be primary/secondary[1], ...
  //Ratios of protonscalers
  for(int i = 0; i < ratios.size(); i++){
    cout << "ratio of proton scalers " << primary << "/" << secondary[i] << " = "  << ratios[i] << endl;
  } 
  
  //Normalize secondary isotopes to primary and subtract using calculated scale factor
  for(int i = 0; i < ratios.size(); i++){
    Double_t Scalefactor = 0;
    cout << "check on scale factors: " << endl;
    cout << "primary = " << primary << " " << ", primary_assay = " << primary_assay << endl;
    cout << "secondary[" << i << "] = " << secondary[i] << " " << ", secondary_assay[" << i << "] = " << secondary_assay[i] << endl;
    
    //***calculate scale factor from proton scalers and target compositions and masses
    cout << "calculating Scalefactor:" << endl;
    cout << "Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]])/assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i])/(secondary_mass[i] * primary_molar_mass);" << endl;
    Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]])/assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i])/(secondary_mass[i] * primary_molar_mass);
    cout << "Scalefactor = ((" << ratios[i] << " * " << assay[primary_assay][secondary_assay[i]] << ")/" << assay[secondary_assay[i]][secondary_assay[i]] << ")" << " * (" << primary_mass << " * " << secondary_molar_mass[i] << ")/(" << secondary_mass[i] << " * " <<  primary_molar_mass << ")" << endl;
    cout << "Scalefactor for " << secondary[i] << " = " <<  Scalefactor << endl << endl;

    //***scale factor uncertainty
    Double_t Scalefactor_error = 0;
    Double_t ScalefactorforbinUncertainty = 0;
    cout << "calculating Scalefactor uncertainty:" << endl;
    
    /*Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((0.01*assay[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((0.01*assay[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2)));
      cout << "Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((0.01*assay[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((0.01*assay[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2)));" << endl;
      cout << "Scalefactor_uncertainty = sqrt(pow(" << Scalefactor << ",2) * " << "(pow((0.01*" << assay[primary_assay][secondary_assay[i]] << "/" << assay[primary_assay][secondary_assay[i]] << "),2)" << " + pow((0.01*" <<assay[secondary_assay[i]][secondary_assay[i]]<< "/" << assay[secondary_assay[i]][secondary_assay[i]] << "),2))" << endl;
      cout << "Scalefactor uncertainty for " << secondary[i] << " = " <<  Scalefactor_error << endl;
      ScalefactorforbinUncertainty = 1 + Scalefactor_error/Scalefactor;
      cout << "Scalefactor for bin uncertainty = " << ScalefactorforbinUncertainty << "%" << endl << endl;*/


    Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((assay_error[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((assay_error[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2) + pow((err_mass_Cd114_target/mass_Cd114_target),2) + pow((err_mass_sec/mass_sec_targets[i]),2)));
    cout << "Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((assay_error[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((assay_error[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2) + pow((err_mass_Cd114_target/mass_Cd114_target),2) + pow((err_mass_sec/mass_sec_targets[i]),2)));" << endl;
    cout << "Scalefactor_error = sqrt(pow(" << Scalefactor << ",2) * (pow((" << assay_error[primary_assay][secondary_assay[i]]<< "/" << assay[primary_assay][secondary_assay[i]] << "),2) + pow((" << assay_error[secondary_assay[i]][secondary_assay[i]] << "/" << assay[secondary_assay[i]][secondary_assay[i]] << "),2) + pow((" << err_mass_Cd114_target << "/" << mass_Cd114_target << "),2) + pow((" << err_mass_sec << "/" << mass_sec_targets[i] << "),2)))" << endl;
    cout << "Scalefactor uncertainty for " << secondary[i] << " = " <<  Scalefactor_error << endl;
    ScalefactorforbinUncertainty = 1 + Scalefactor_error/Scalefactor;
    cout << "Scalefactor for bin uncertainty = " << ScalefactorforbinUncertainty << "%" << endl << endl;


    //***call sumw2()
    hprimary_sub->Sumw2();
    hist3D_secondary[i]->Sumw2();

    //***check the errors before Cd scaling and subtractions
    ofstream output_file,output_file2;
   
    TH3D *hprim_con_n_Err = new TH3D(Form("hprim_con_n_Err_sub_%d",secondary[i]),Form("hprim_con_n_Err_sub_%d",secondary[i]),hprimary_sub->GetNbinsX(),0.005,5e6,hprimary_sub->GetNbinsY(),0,20,hprimary_sub->GetNbinsZ(),0,20);
    hprim_con_n_Err->Reset();
    TH3D *hsec_con_n_Err_unsc = new TH3D(Form("hsec_con_n_Err_unsc_%d",secondary[i]),Form("hsec_con_n_Err_unsc_%d",secondary[i]),hprimary_sub->GetNbinsX(),0.005,5e6,hprimary_sub->GetNbinsY(),0,20,hprimary_sub->GetNbinsZ(),0,20);
    hsec_con_n_Err_unsc->Reset();
    TH3D *hsec_con_n_Err_scaled = new TH3D(Form("hsec_con_n_Err_scaled_%d",secondary[i]),Form("hsec_con_n_Err_scaled_%d",secondary[i]),hprimary_sub->GetNbinsX(),0.005,5e6,hprimary_sub->GetNbinsY(),0,20,hprimary_sub->GetNbinsZ(),0,20);
    hsec_con_n_Err_scaled->Reset();

    Double_t primbincontraw = 0, primbinconterrorraw = 0, secbincontraw = 0, secbinconterrorraw = 0, secbincontscaled = 0, secbinconterrorscaled = 0, secbinconterrorscaled_corr = 0, prop_uncertainty = 0;  
    if(secondary[i] != 208){ 
      //cout << "*secondary is = " << secondary[i] << endl;  
      output_file.open(Form("/data/lansce/analysis/yields/errortracking_before_%dCd_sub.txt",secondary[i]),ofstream::out);
      output_file2.open(Form("/data/lansce/analysis/yields/errortracking_after_%dCd_sub.txt",secondary[i]),ofstream::out);
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub->GetNbinsX(); numofbinsx++){	
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub->GetNbinsZ(); numofbinsz++){
	    
	    primbincontraw =  hprimary_sub->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprimary_sub->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbincontraw =   hist3D_secondary[i]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorraw = hist3D_secondary[i]->GetBinError(numofbinsx,numofbinsy,numofbinsz);

	    hprim_con_n_Err->SetBinContent(numofbinsx,numofbinsy,numofbinsz,primbincontraw);
	    hprim_con_n_Err->SetBinError(numofbinsx,numofbinsy,numofbinsz,primbinconterrorraw);
	    hsec_con_n_Err_unsc->SetBinContent(numofbinsx,numofbinsy,numofbinsz,secbincontraw);
	    hsec_con_n_Err_unsc->SetBinError(numofbinsx,numofbinsy,numofbinsz,secbinconterrorraw);
	    /*if(primbincontraw > 0 && numofbinsx <= 0  && numofbinsy <= 3){
	      cout << "*bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", %error = " << (primbinconterrorraw/primbincontraw)*100 << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << " bincont = " << secbincontraw << ", error raw = " << secbinconterrorraw << ", error cal = " << sqrt(secbincontraw) << endl;
	      }*/
	  }
	}
      }       
      //***scale contaminant 3D by scalefactor
      hist3D_secondary[i]->Scale(Scalefactor);

      //***scale the uncertainties by the scalefactor uncertainty
      //cout << "**secondary is = " << secondary[i] << endl; 
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub->GetNbinsX(); numofbinsx++){
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub->GetNbinsZ(); numofbinsz++){
	    //info before scaling   
	    primbincontraw = hprim_con_n_Err->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprim_con_n_Err->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbincontraw = hsec_con_n_Err_unsc->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorraw = hsec_con_n_Err_unsc->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    
	    //info after scaling
	    secbincontscaled = hist3D_secondary[i]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorscaled = hist3D_secondary[i]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorscaled_corr = secbinconterrorscaled * ScalefactorforbinUncertainty;

	    hsec_con_n_Err_scaled->SetBinContent(numofbinsx,numofbinsy,numofbinsz,secbincontscaled);
	    hsec_con_n_Err_scaled->SetBinError(numofbinsx,numofbinsy,numofbinsz,secbinconterrorscaled_corr);

	    /*if(primbincontraw > 0 && numofbinsx <= 0  && numofbinsy <= 3){ //few lines to check scaling ...
	      cout << "**check scaling..." << endl;
	      //cout << "**bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << secbinconterrorscaled << ", scaled sec error corrected = " << secbinconterrorscaled_corr << endl;
	      cout << "**bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", %error = " << (primbinconterrorraw/primbincontraw)*100 << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << secbinconterrorscaled << ", scaled sec error corrected = " << secbinconterrorscaled_corr << endl;
	      }*/
	    /*if(primbincontraw > 0){  //text file 
	      output_file << "bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << secbinconterrorscaled << ", scaled sec error corrected = " << secbinconterrorscaled_corr << endl;
	      }*/
	    hist3D_secondary[i]->SetBinContent(numofbinsx,numofbinsy,numofbinsz,secbincontscaled);
	    hist3D_secondary[i]->SetBinError(numofbinsx,numofbinsy,numofbinsz,secbinconterrorscaled_corr);
	  }
	}
      }
      //now propagate the uncertainty: new prim = old prim - scaled secondary ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
      cout << "***secondary is = " << secondary[i] << endl;
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub->GetNbinsX(); numofbinsx++){
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub->GetNbinsZ(); numofbinsz++){
	    //to check to be sure hist info hasn't changed
	    Double_t primbincont = hprimary_sub->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    Double_t primbinconterr = hprimary_sub->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    Double_t secbincont = hist3D_secondary[i]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    Double_t secbinconterr = hist3D_secondary[i]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    Double_t prop_uncer = sqrt(pow(primbinconterr,2) + pow(secbinconterr,2));

	    //info before scaling
	    primbincontraw = hprim_con_n_Err->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprim_con_n_Err->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbincontraw = hsec_con_n_Err_unsc->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorraw = hsec_con_n_Err_unsc->GetBinError(numofbinsx,numofbinsy,numofbinsz);	    
	    //info after scaling
	    secbincontscaled = hsec_con_n_Err_scaled->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorscaled_corr = hsec_con_n_Err_scaled->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    //***propagating uncertainty
	    //approach 1: total error = sqrt((del 114Cd)^2 + (del 112Cd)^2)
	    Double_t prim_minus_sec = primbincontraw - secbincontscaled;
	    prop_uncertainty = sqrt(pow(primbinconterrorraw,2) + pow(secbinconterrorscaled_corr,2));
	    //approach 2: scaling error = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor))
	    //            total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
	    Double_t error_scaling_sec = secbincontscaled*sqrt(pow((secbinconterrorscaled_corr/ScalefactorforbinUncertainty/secbincontscaled),2) + pow((Scalefactor_error/Scalefactor),2));
	    Double_t prop_uncert_total = sqrt(pow(primbinconterrorraw,2) + pow(error_scaling_sec,2));
	    
	    //subtract and set error
	    if(primbincontraw > 0 && secbincontraw > 0){
	      hprimary_sub->SetBinContent(numofbinsx,numofbinsy,numofbinsz,prim_minus_sec);
	      //hprimary_sub->SetBinError(numofbinsx,numofbinsy,numofbinsz,prop_uncertainty);
	      hprimary_sub->SetBinError(numofbinsx,numofbinsy,numofbinsz,prop_uncert_total);
	      hprimary_sub->SetDrawOption("box");
	    }

	    /*if(numofbinsx >= 400 && numofbinsx <= 440){
	    //if(primbincontraw != 0 && secbincontraw != 0){
	    cout << "$$$$***bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << (secbinconterrorscaled_corr/ScalefactorforbinUncertainty) << ", total scaling error (scalef err + bincont err) = " << error_scaling_sec << ", bincont of 114 af " << secondary[i] << " sub = " << prim_minus_sec << ", error (prop_uncert) = " << prop_uncert_total << endl;
	    }*/

	    if(primbincontraw > 0 && numofbinsx <= 0  && numofbinsy <= 3){ //few lines to check scaling ...
	      //cout << "***check subtraction..." << endl;
	      //cout << "***bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << (secbinconterrorscaled_corr/ScalefactorforbinUncertainty) << ", scaled sec error corrected = " << secbinconterrorscaled_corr << ", bincont of 114 af " << secondary[i] << " sub = " << prim_minus_sec << ", prop uncert approach 1 = " << prop_uncertainty << ", scaling error = " << error_scaling_sec << ", prop_uncert approach 2 = " << prop_uncert_total << endl;
	      
	      cout << "***bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", %error = " << (primbinconterrorraw/primbincontraw)*100 << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << (secbinconterrorscaled_corr/ScalefactorforbinUncertainty) << ", total scaling error (scalef err + bincont err) = " << error_scaling_sec << ", bincont of 114 af " << secondary[i] << " sub = " << prim_minus_sec << ", error (prop_uncert) = " << prop_uncert_total << ", %error = " << (prop_uncert_total/prim_minus_sec)*100 << endl;
	      //to check to be sure hist info hasn't changed
	      //cout << "^^^bin xyz " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincont << ", error = " << primbinconterr << ", sec = " << secbincont << ", error = " << secbinconterr << ", prop error = " << prop_uncer << endl;
	    }	
	    if(primbincontraw > 0){
	      output_file << ">bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << (secbinconterrorscaled_corr/ScalefactorforbinUncertainty) << ", scaled sec error corrected = " << secbinconterrorscaled_corr << ", bincont of 114 af " << secondary[i] << " sub = " << prim_minus_sec << ", prop uncert approach 1 = " << prop_uncertainty << ", scaling error = " << error_scaling_sec << ", prop_uncert approach 2 = " << prop_uncert_total << endl;
	    }
	  }
	}
      }   
      //check the errors after Cd subtractions
      cout << endl;
      cout << "****secondary is = " << secondary[i] << endl;
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub->GetNbinsX(); numofbinsx++){
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub->GetNbinsZ(); numofbinsz++){
	    //before scaling and subtraction
	    primbincontraw = hprim_con_n_Err->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprim_con_n_Err->GetBinError(numofbinsx,numofbinsy,numofbinsz);   
	    //after scaling and subtraction
	    Double_t primbincont = hprimary_sub->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    Double_t primbinconterr = hprimary_sub->GetBinError(numofbinsx,numofbinsy,numofbinsz);

	    if(primbincontraw > 0 && numofbinsx <= 0  && numofbinsy <= 3){
	      cout << "****bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont bf " <<  secondary[i] << " sub = " << primbincontraw << ", error = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", %error = " << (primbinconterrorraw/primbincontraw)*100  << ", prim bincont af " <<  secondary[i] << " sub = " << primbincont << ", error = " << primbinconterr << ", error cal = " << sqrt(primbincont) << ", %error = " << (primbinconterr/primbincont)*100 << endl;
	    }
	    if(primbincontraw > 0){
	      output_file2 << "bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont bf " <<  secondary[i] << " sub = " << primbincontraw << ", error = " << primbinconterrorraw << ", error cal = " << sqrt(primbincontraw) << ", %error = " << (primbinconterrorraw/primbincontraw)*100  << ", prim bincont af " <<  secondary[i] << " sub = " << primbincont << ", error = " << primbinconterr << ", error cal = " << sqrt(primbincont) << ", %error = " << (primbinconterr/primbincont)*100 << endl;
	    }
	  }
	}
      }
    }
    cout << endl;

    //if secondary is Pb, means Cd contaminants subtraction is done, send input to subtractpb.cpp to calculate scale factor for scaling
    if(secondary[i] == 208){ 
      cout << "*****secondary is = " << secondary[i] << endl;
      hsecondary_Pb208_Au = (TH3D*)hist3D_secondary[i]->Clone("hsecondary_Pb208_Au");
      
      //For each Esum range, get scale factor for each multiplicity, scale and subtract
      for(Int_t barange = 0; barange <  ba_low.size(); barange++){
	Double_t lowf = trunc(ba_low[barange]);
	Double_t lowdiff = ba_low[barange] - lowf;
	Double_t lows = 10 * lowdiff;
	Double_t highf = trunc(ba_high[barange]);
	Double_t highdiff = ba_high[barange] - highf;
	Double_t highs = 10 * highdiff;
	//cout << "***Ba low first = " << lowf << ", Ba low second = " << lows << ", Ba high first = " << highf << ", Ba high second = " << highs << endl;	
	vprimary_histsbbb.push_back((TH3D*)hprimary_sub->Clone(Form("hprimary_subpb_bbb_%gpt%g_%gpt%g",lowf,lows,highf,highs)));
	vsecondary_histsbbb.push_back((TH3D*)hist3D_secondary[i]->Clone(Form("hsecondary_Pb208_subpb_bbb_%gpt%g_%gpt%g",lowf,lows,highf,highs)));
	//scalefactor 3d
	hscalefactors = (TH3D*)hist3D_secondary[i]->Clone(Form("hscalefactors_bbb_%gpt%g_%gpt%g",lowf,lows,highf,highs));
	hscalefactors->Reset();
	vscalefactors.push_back(hscalefactors);

	for(int mult = 0; mult < hprimary_sub->GetNbinsZ(); mult++){  
	  vector<Double_t> scaling_array;
	  vector<Double_t> scaling_arrayE;
	  subtractpb(vprimary_histsbbb[barange],vsecondary_histsbbb[barange],mult,mult+1,ba_low[barange],ba_high[barange],scaling_array,scaling_arrayE); 
	  
	  //check if scale factor and error vectors are filled
	  /*for(Int_t sf = 0; sf < scaling_arrayE.size(); sf++){
	    if(mult > 0 && mult < 2 && scaling_arrayE[sf] > 0){
	    cout << "****** " << sf << ", scaling factor = " << scaling_array[sf] << ", error = " << scaling_arrayE[sf] << endl; 
	    }
	    }*/
	  
	  //check if scaling and cal error from scaling = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor))
	  for(Int_t k = 0; k < scaling_array.size(); k++){
	    if(-10000000 < scaling_array[k] && scaling_array[k] < 10000000){
	      for(Int_t j = 0; j < vsecondary_histsbbb[barange]->GetNbinsY(); j++){		
		//scaling and correcting error
		Double_t binconttemp = vsecondary_histsbbb[barange]->GetBinContent(k,j,mult+1);
		binconttemp = binconttemp * scaling_array[k];
		Double_t binconttempError =  vsecondary_histsbbb[barange]->GetBinError(k,j,mult+1);
		binconttempError = binconttempError * scaling_array[k];
		Double_t error_scaling_sec = binconttemp * sqrt(pow((binconttempError/binconttemp),2) + pow(scaling_arrayE[k],2));
		if(binconttemp > 0){
		  vsecondary_histsbbb[barange]->SetBinContent(k,j,mult+1,binconttemp);
		  vsecondary_histsbbb[barange]->SetBinError(k,j,mult+1,error_scaling_sec);
		  //set scale factors
		  vscalefactors[barange]->SetBinContent(k,j,mult+1,scaling_array[k]);
		}	        
		//checking a specific bin to see if the scaling is right; is the right bin been scaled with the correct scaling factor?	
		//if(barange == 0 && (mult+1) ==2 && k == 900 && j == 62){
		if(barange == 0 && (mult+1) ==2 && k == 0 && j == 2){
		  //if(k > -1){
		  Double_t bincontprim = vprimary_histsbbb[barange]->GetBinContent(k,j,mult+1);
		  Double_t binconcheck = hsecondary_Pb208_Au->GetBinContent(k,j,mult+1);
		  Double_t binconcheckscaled = vsecondary_histsbbb[barange]->GetBinContent(k,j,mult+1);
		  cout << "******bin x,y,z = " << k << "," << j << "," << (mult+1) << ", prim bincon = " << bincontprim << ", error = " << vprimary_histsbbb[barange]->GetBinError(k,j,mult+1) << ", unscaled sec bincon = " <<binconcheck<< ", error = " << hsecondary_Pb208_Au->GetBinError(k,j,mult+1) <<  ", scaled sec bincon = "<<binconcheckscaled<< ", error = " << scaling_array[k]*hsecondary_Pb208_Au->GetBinError(k,j,mult+1) << ", scaling error = " << error_scaling_sec << ", scale factor = " << scaling_array[k] << ", scale factor error = " << scaling_arrayE[k] << endl;
		}
	      }
	    }
	  }     	  
	  //make TGraph of scale factor vs mult for each esum range
	  for(Int_t binnum = 0; binnum < checkbins.size(); binnum++){
	    for(Int_t k = 0; k < scaling_array.size(); k++){
	      if(-10000000 < scaling_array[k] && scaling_array[k] < 10000000 ){
		if(k == checkbins[binnum]){
		  vscalefactorsgraphs[barange][binnum]->cd();
		  Double_t bincnterrj = hprimary_sub->GetXaxis()->GetBinCenter(checkbins[binnum]);
		  vgraph[barange][binnum]->SetPoint(mult-1,mult,scaling_array[k]);
		  vgraph[barange][binnum]->Draw("AP*");
		  //cout << "Esum range = " << ba_low[barange] << "-" << ba_high[barange] << " MeV, x (mult) = " << mult << ", y (scale factor) = " << scaling_array[k] << ", k = " << k << ", En = " << bincnterrj << endl;
		}
	      }
	    } 
	  }
	}
	vprimary_histsbbb[barange]->GetXaxis()->SetRangeUser(0.005,5e6);
	vprimary_histsbbb[barange]->GetYaxis()->SetRangeUser(0.,20.);
	vprimary_histsbbb[barange]->GetZaxis()->SetRangeUser(0.,20.);
	vsecondary_histsbbb[barange]->GetXaxis()->SetRangeUser(0.005,5e6);
	vsecondary_histsbbb[barange]->GetYaxis()->SetRangeUser(0.,20.);
	vsecondary_histsbbb[barange]->GetZaxis()->SetRangeUser(0.,20.);
	
	//subtract Pb from 114Cd bib by bin and propagrate error:clean prim = cd_sub prim - scaled Pb  ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
	for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub->GetNbinsX(); numofbinsx++){
	  for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub->GetNbinsY(); numofbinsy++){
	    for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub->GetNbinsZ(); numofbinsz++){
	      //total error = sqrt((del 114Cd)^2 + (Pb208_scaling_error)^2)
	      Double_t primbincont = vprimary_histsbbb[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	      Double_t primbinconterr = vprimary_histsbbb[barange]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	      Double_t secbincont = vsecondary_histsbbb[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	      Double_t secbinconterr = vsecondary_histsbbb[barange]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	      
	      Double_t prim_minus_sec = primbincont - secbincont;
	      Double_t prop_uncert_total = sqrt(pow(primbinconterr,2) + pow(secbinconterr,2));
	      /*if(std::isnan(prim_minus_sec)){
		prim_minus_sec = 0;
		}
		if(std::isnan(prop_uncert_total)){
		prop_uncert_total = 0;
		}*/
	      vprimary_histsbbb[barange]->SetBinContent(numofbinsx,numofbinsy,numofbinsz,prim_minus_sec);
	      vprimary_histsbbb[barange]->SetBinError(numofbinsx,numofbinsy,numofbinsz,prop_uncert_total);
	      
	      if(primbincont > 0 && numofbinsx <= 0  && numofbinsy <= 3){
		//if(std::isnan(prop_uncert_total)){
		//if(std::isnan(prim_minus_sec) || std::isnan(prop_uncert_total)){
		cout << "%%%%******bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont bf sub = " << primbincont << ", error = " << primbinconterr << ", scaled " << secondary[i] << "Pb bincont = " << secbincont << ", error = " << secbinconterr << ", af sub, prim bincont = " << prim_minus_sec << ", error = " << prop_uncert_total << endl;
	      }
	    }
	  }
	}
	//vprimary_histsbbb[barange]->Add(vsecondary_histsbbb[barange],-1);
	cout << endl;
	
	//errors after scatter (Pb) subtractraction ba_low
	//ofstream output_file3;
	//output_file3.open(Form("/data/lansce/analysis/yields/errortracking_after_208Pb_sub_for_Ba_range_%gpt%g_%gpt%g_MeV.txt",lowf,lows,highf,highs),ofstream::out);
	for(Int_t numofbinsx = 0; numofbinsx < vprimary_histsbbb[barange]->GetNbinsX(); numofbinsx++){
	  for(Int_t numofbinsy = 0; numofbinsy < vprimary_histsbbb[barange]->GetNbinsY(); numofbinsy++){
	    for(Int_t numofbinsz = 0; numofbinsz < vprimary_histsbbb[barange]->GetNbinsZ(); numofbinsz++){
	
	      Double_t bincontentt =  vprimary_histsbbb[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	      Double_t bincontenterr = vprimary_histsbbb[barange]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	      //vprimerrors_bf_Cdsub[i][numofbins] = bincontenterr;
	      Double_t bincontenterr_cal = sqrt(vprimary_histsbbb[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz));
	      //vprimerrors_bf_Cdsub_cal[i][numofbins] = bincontenterr_cal;

	      Double_t bincontentt_sec =   vsecondary_histsbbb[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	      Double_t bincontenterr_sec = vsecondary_histsbbb[barange]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	      //vsecerrors[i][numofbins] = bincontent_sec;
	      Double_t bincontenterr_sec_cal = sqrt(vsecondary_histsbbb[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz));
	      //vsecerrors_cal[i][numofbins] = bincontent_sec_cal;

	      /*if(bincontentt < 0 || bincontentt > 0){ //if(bincontentt > 0){
		if(numofbinsy <= 100){
		  if(numofbinsz <= 6){
		    output_file3 << "after all background subtractions, bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << bincontentt << ", error raw = " << bincontenterr << ", %raw = " << (bincontenterr/bincontentt)*100 << "%, error cal = " << bincontenterr_cal << ", %cal = " << (bincontenterr_cal/bincontentt)*100 << "%, sec " << secondary[i] << " bincont = " << bincontentt_sec << ", error raw = " << bincontenterr_sec << ", error cal = " << bincontenterr_sec_cal << endl;
		  }
		}
	      }*/
	    }
	  }
	}
      }
    }
  }   
  cout << endl;
  c10000->cd();
  c10000->cd();


  cout << "Now subtracting rebinned primary ..." << endl << endl;

  //************* Preparing Rebinned subtraction
  //Get histogram to be subtracted; hprimary is be used as a check of subtractions 
  hprimary_rebinned = (TH3D*)hist3D_primary->Clone("hprimary_rebinned");
  hprimary_rebinned->RebinX(20);
  hprimary_sub_rebinned = (TH3D*)hist3D_primary->Clone("hprimary_sub_rebinned"); 
  hprimary_sub_rebinned->RebinX(20);

  vector<TH3D*> hist3D_secondary_rebinned,vprimary_histsbbb_rebinned,vsecondary_histsbbb_rebinned;
  for(Int_t i = 0; i < secondary.size(); i++){
    TH3D *hsec3D = (TH3D*)hist3D_secondary[i]->Clone(Form("hsec3D_%d",i));
    hsec3D->RebinX(20);
    hist3D_secondary_rebinned.push_back(hsec3D);   
  }
  //cout << "%%%%%%%%%%%%%%%%%%%%%%%%%%%%% prim x,y,z = " << hprimary_rebinned->GetNbinsX() <<","<< hprimary_rebinned->GetNbinsY() << "," <<hprimary_rebinned->GetNbinsZ() << ", Cd sub x,y,z = " << hprimary_sub_rebinned->GetNbinsX() <<","<< hprimary_sub_rebinned->GetNbinsY() <<","<< hprimary_sub_rebinned->GetNbinsZ() << ", sec x,y,z = " << hist3D_secondary_rebinned[0]->GetNbinsX() << "," <<  hist3D_secondary_rebinned[0]->GetNbinsY() <<","<<  hist3D_secondary_rebinned[0]->GetNbinsZ() << endl;

  //get ratios
  for(int i = 0; i < ratios.size(); i++){
    cout << "ratio of proton scalers " << primary << "/" << secondary[i] << " = "  << ratios[i] << endl;
  }

  for(int i = 0; i < ratios.size(); i++){
    Double_t Scalefactor = 0;
    cout << "check on scale factors: " << endl;
    cout << "primary = " << primary << " " << ", primary_assay = " << primary_assay << endl;
    cout << "secondary[" << i << "] = " << secondary[i] << " " << ", secondary_assay[" << i << "] = " << secondary_assay[i] << endl;
    
    //***calculate scale factor from proton scalers and target compositions and masses
    cout << "calculating Scalefactor:" << endl;
    cout << "Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]])/assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i])/(secondary_mass[i] * primary_molar_mass);" << endl;
    Scalefactor = ((ratios[i] * assay[primary_assay][secondary_assay[i]])/assay[secondary_assay[i]][secondary_assay[i]]) * (primary_mass * secondary_molar_mass[i])/(secondary_mass[i] * primary_molar_mass);
    cout << "Scalefactor = ((" << ratios[i] << " * " << assay[primary_assay][secondary_assay[i]] << ")/" << assay[secondary_assay[i]][secondary_assay[i]] << ")" << " * (" << primary_mass << " * " << secondary_molar_mass[i] << ")/(" << secondary_mass[i] << " * " <<  primary_molar_mass << ")" << endl;
    cout << "Scalefactor for " << secondary[i] << " = " <<  Scalefactor << endl << endl;

    //***scale factor uncertainty
    Double_t Scalefactor_error = 0;
    Double_t ScalefactorforbinUncertainty = 0;
    cout << "calculating Scalefactor uncertainty:" << endl;
    
    Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((assay_error[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((assay_error[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2) + pow((err_mass_Cd114_target/mass_Cd114_target),2) + pow((err_mass_sec/mass_sec_targets[i]),2)));
    cout << "Scalefactor_error = sqrt(pow(Scalefactor,2)*(pow((assay_error[primary_assay][secondary_assay[i]]/assay[primary_assay][secondary_assay[i]]),2) + pow((assay_error[secondary_assay[i]][secondary_assay[i]]/assay[secondary_assay[i]][secondary_assay[i]]),2) + pow((err_mass_Cd114_target/mass_Cd114_target),2) + pow((err_mass_sec/mass_sec_targets[i]),2)));" << endl;
    cout << "Scalefactor_error = sqrt(pow(" << Scalefactor << ",2) * (pow((" << assay_error[primary_assay][secondary_assay[i]]<< "/" << assay[primary_assay][secondary_assay[i]] << "),2) + pow((" << assay_error[secondary_assay[i]][secondary_assay[i]] << "/" << assay[secondary_assay[i]][secondary_assay[i]] << "),2) + pow((" << err_mass_Cd114_target << "/" << mass_Cd114_target << "),2) + pow((" << err_mass_sec << "/" << mass_sec_targets[i] << "),2)))" << endl;
    cout << "Scalefactor uncertainty for " << secondary[i] << " = " <<  Scalefactor_error << endl;
    ScalefactorforbinUncertainty = 1 + Scalefactor_error/Scalefactor;
    cout << "Scalefactor for bin uncertainty = " << ScalefactorforbinUncertainty << "%" << endl << endl;

    //***call sumw2()
    hprimary_sub_rebinned->Sumw2();
    hist3D_secondary_rebinned[i]->Sumw2();

    TH3D *hprim_con_n_Err = new TH3D(Form("hprim_con_n_Err_sub_reb_%d",secondary[i]),Form("hprim_con_n_Err_sub_reb_%d",secondary[i]),hprimary_sub_rebinned->GetNbinsX(),0.005,5e6,hprimary_sub_rebinned->GetNbinsY(),0,20,hprimary_sub_rebinned->GetNbinsZ(),0,20);
    hprim_con_n_Err->Reset();
    TH3D *hsec_con_n_Err_unsc = new TH3D(Form("hsec_con_n_Err_unsc_reb_%d",secondary[i]),Form("hsec_con_n_Err_unsc_reb_%d",secondary[i]),hprimary_sub_rebinned->GetNbinsX(),0.005,5e6,hprimary_sub_rebinned->GetNbinsY(),0,20,hprimary_sub_rebinned->GetNbinsZ(),0,20);
    hsec_con_n_Err_unsc->Reset();
    TH3D *hsec_con_n_Err_scaled = new TH3D(Form("hsec_con_n_Err_scaled_reb_%d",secondary[i]),Form("hsec_con_n_Err_scaled_reb_%d",secondary[i]),hprimary_sub_rebinned->GetNbinsX(),0.005,5e6,hprimary_sub_rebinned->GetNbinsY(),0,20,hprimary_sub_rebinned->GetNbinsZ(),0,20);
    hsec_con_n_Err_scaled->Reset();

    Double_t primbincontraw = 0, primbinconterrorraw = 0, secbincontraw = 0, secbinconterrorraw = 0, secbincontscaled = 0, secbinconterrorscaled = 0, secbinconterrorscaled_corr = 0, prop_uncertainty = 0;  
    if(secondary[i] != 208){ 
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub_rebinned->GetNbinsX(); numofbinsx++){	
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub_rebinned->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub_rebinned->GetNbinsZ(); numofbinsz++){
	    
	    primbincontraw =  hprimary_sub_rebinned->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprimary_sub_rebinned->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbincontraw =   hist3D_secondary_rebinned[i]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorraw = hist3D_secondary_rebinned[i]->GetBinError(numofbinsx,numofbinsy,numofbinsz);

	    hprim_con_n_Err->SetBinContent(numofbinsx,numofbinsy,numofbinsz,primbincontraw);
	    hprim_con_n_Err->SetBinError(numofbinsx,numofbinsy,numofbinsz,primbinconterrorraw);
	    hsec_con_n_Err_unsc->SetBinContent(numofbinsx,numofbinsy,numofbinsz,secbincontraw);
	    hsec_con_n_Err_unsc->SetBinError(numofbinsx,numofbinsy,numofbinsz,secbinconterrorraw);
	    /*if(primbincontraw > 0 && numofbinsx <= 0  && numofbinsy <= 3){
	      cout << "*bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", %error = " << (primbinconterrorraw/primbincontraw)*100 << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << " bincont = " << secbincontraw << ", error raw = " << secbinconterrorraw << ", error cal = " << sqrt(secbincontraw) << endl;
	      }*/
	  }
	}
      }       
      //***scale contaminant 3D by scalefactor
      hist3D_secondary_rebinned[i]->Scale(Scalefactor);

      //***scale the uncertainties by the scalefactor uncertainty
      //cout << "**secondary is = " << secondary[i] << endl; 
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub_rebinned->GetNbinsX(); numofbinsx++){
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub_rebinned->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub_rebinned->GetNbinsZ(); numofbinsz++){
	    //info before scaling   
	    primbincontraw = hprim_con_n_Err->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprim_con_n_Err->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbincontraw = hsec_con_n_Err_unsc->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorraw = hsec_con_n_Err_unsc->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    
	    //info after scaling
	    secbincontscaled = hist3D_secondary_rebinned[i]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorscaled = hist3D_secondary_rebinned[i]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorscaled_corr = secbinconterrorscaled * ScalefactorforbinUncertainty;

	    hsec_con_n_Err_scaled->SetBinContent(numofbinsx,numofbinsy,numofbinsz,secbincontscaled);
	    hsec_con_n_Err_scaled->SetBinError(numofbinsx,numofbinsy,numofbinsz,secbinconterrorscaled_corr);

	    hist3D_secondary_rebinned[i]->SetBinContent(numofbinsx,numofbinsy,numofbinsz,secbincontscaled);
	    hist3D_secondary_rebinned[i]->SetBinError(numofbinsx,numofbinsy,numofbinsz,secbinconterrorscaled_corr);
	  }
	}
      }
      //now propagate the uncertainty: new prim = old prim - scaled secondary ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
      //cout << "***secondary is = " << secondary[i] << endl;
      for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub_rebinned->GetNbinsX(); numofbinsx++){
	for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub_rebinned->GetNbinsY(); numofbinsy++){
	  for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub_rebinned->GetNbinsZ(); numofbinsz++){
	    //to check to be sure hist info hasn't changed
	    Double_t primbincont = hprimary_sub_rebinned->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    Double_t primbinconterr = hprimary_sub_rebinned->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    Double_t secbincont = hist3D_secondary_rebinned[i]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    Double_t secbinconterr = hist3D_secondary_rebinned[i]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    Double_t prop_uncer = sqrt(pow(primbinconterr,2) + pow(secbinconterr,2));

	    //info before scaling
	    primbincontraw = hprim_con_n_Err->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    primbinconterrorraw = hprim_con_n_Err->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    secbincontraw = hsec_con_n_Err_unsc->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorraw = hsec_con_n_Err_unsc->GetBinError(numofbinsx,numofbinsy,numofbinsz);	    
	    //info after scaling
	    secbincontscaled = hsec_con_n_Err_scaled->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	    secbinconterrorscaled_corr = hsec_con_n_Err_scaled->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	    //***propagating uncertainty
	    //approach 1: total error = sqrt((del 114Cd)^2 + (del 112Cd)^2)
	    Double_t prim_minus_sec = primbincontraw - secbincontscaled;
	    prop_uncertainty = sqrt(pow(primbinconterrorraw,2) + pow(secbinconterrorscaled_corr,2));
	    //approach 2: scaling error = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor))
	    //            total error = sqrt((del 114Cd)^2 + (Cd112_scaling_error)^2)
	    Double_t error_scaling_sec = secbincontscaled*sqrt(pow((secbinconterrorscaled_corr/ScalefactorforbinUncertainty/secbincontscaled),2) + pow((Scalefactor_error/Scalefactor),2));
	    Double_t prop_uncert_total = sqrt(pow(primbinconterrorraw,2) + pow(error_scaling_sec,2));
	    
	    //subtract and set error
	    if(primbincontraw > 0 && secbincontraw > 0){
	      hprimary_sub_rebinned->SetBinContent(numofbinsx,numofbinsy,numofbinsz,prim_minus_sec);
	      //hprimary_sub->SetBinError(numofbinsx,numofbinsy,numofbinsz,prop_uncertainty);
	      hprimary_sub_rebinned->SetBinError(numofbinsx,numofbinsy,numofbinsz,prop_uncert_total);
	      hprimary_sub_rebinned->SetDrawOption("box");
	    }
	    if(primbincontraw > 0 && numofbinsx <= 0  && numofbinsy <= 3){ //few lines to check scaling ...
	      //cout << "***check subtraction..." << endl;	      
	      cout << "***bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincontraw << ", error raw = " << primbinconterrorraw << ", %error = " << (primbinconterrorraw/primbincontraw)*100 << ", error cal = " << sqrt(primbincontraw) << ", sec " << secondary[i] << ", bincont = " << secbincontraw << ", error = " << secbinconterrorraw << ", cal error = " << sqrt(secbincontraw) << ", scaled sec bincont = " << secbincontscaled << ", scaled sec error = " << (secbinconterrorscaled_corr/ScalefactorforbinUncertainty) << ", total scaling error (scalef err + bincont err) = " << error_scaling_sec << ", bincont of 114 af " << secondary[i] << " sub = " << prim_minus_sec << ", error (prop_uncert) = " << prop_uncert_total << ", %error = " << (prop_uncert_total/prim_minus_sec)*100 << endl;
	      //to check to be sure hist info hasn't changed
	      //cout << "^^^bin xyz " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont = " << primbincont << ", error = " << primbinconterr << ", sec = " << secbincont << ", error = " << secbinconterr << ", prop error = " << prop_uncer << endl;
	    }	
	  }
	}
      }   
    }
    cout << endl;

    //if secondary is Pb, means Cd contaminants subtraction is done, send input to subtractpb.cpp to calculate scale factor for scaling
    if(secondary[i] == 208){ //hist3D_secondary_rebinned hprimary_sub_rebinned
      cout << "*****secondary is = " << secondary[i] << endl;
      hsecondary_Pb208_Au_rebinned = (TH3D*)hist3D_secondary_rebinned[i]->Clone("hsecondary_Pb208_Au_rebinned");
      
      //For each Esum range, get scale factor for each multiplicity, scale and subtract
      for(Int_t barange = 0; barange <  ba_low.size(); barange++){
	Double_t lowf = trunc(ba_low[barange]);
	Double_t lowdiff = ba_low[barange] - lowf;
	Double_t lows = 10 * lowdiff;
	Double_t highf = trunc(ba_high[barange]);
	Double_t highdiff = ba_high[barange] - highf; 
	Double_t highs = 10 * highdiff;
	//cout << "***Ba low first = " << lowf << ", Ba low second = " << lows << ", Ba high first = " << highf << ", Ba high second = " << highs << endl;	
	vprimary_histsbbb_rebinned.push_back((TH3D*)hprimary_sub_rebinned->Clone(Form("hprimary_subpb_bbb_rebinned_%gpt%g_%gpt%g",lowf,lows,highf,highs)));
	vsecondary_histsbbb_rebinned.push_back((TH3D*)hist3D_secondary_rebinned[i]->Clone(Form("hsecondary_Pb208_subpb_bbb_rebinned_%gpt%g_%gpt%g",lowf,lows,highf,highs)));
	/*/scalefactor 3d
	  hscalefactors = (TH3D*)hist3D_secondary[i]->Clone(Form("hscalefactors_bbb_%gpt%g_%gpt%g",lowf,lows,highf,highs));
	  hscalefactors->Reset();
	  vscalefactors.push_back(hscalefactors);*/

	for(int mult = 0; mult < hprimary_sub_rebinned->GetNbinsZ(); mult++){  
	  vector<Double_t> scaling_array;
	  vector<Double_t> scaling_arrayE;
	  subtractpb(vprimary_histsbbb_rebinned[barange],vsecondary_histsbbb_rebinned[barange],mult,mult+1,ba_low[barange],ba_high[barange],scaling_array,scaling_arrayE); 	  
	  //check if scaling and cal error from scaling = scaled_112Cd_binc * sqrt((del scaled_112Cd_binc/scaled_112Cd_binc)^2 + (del scalefactor/scalefactor))
	  for(Int_t k = 0; k < scaling_array.size(); k++){
	    if(-10000000 < scaling_array[k] && scaling_array[k] < 10000000){
	      for(Int_t j = 0; j < vsecondary_histsbbb_rebinned[barange]->GetNbinsY(); j++){		
		//scaling and correcting error
		Double_t binconttemp = vsecondary_histsbbb_rebinned[barange]->GetBinContent(k,j,mult+1);
		binconttemp = binconttemp * scaling_array[k];
		Double_t binconttempError =  vsecondary_histsbbb_rebinned[barange]->GetBinError(k,j,mult+1);
		binconttempError = binconttempError * scaling_array[k];
		Double_t error_scaling_sec = binconttemp * sqrt(pow((binconttempError/binconttemp),2) + pow(scaling_arrayE[k],2));
		if(binconttemp > 0){
		  vsecondary_histsbbb_rebinned[barange]->SetBinContent(k,j,mult+1,binconttemp);
		  vsecondary_histsbbb_rebinned[barange]->SetBinError(k,j,mult+1,error_scaling_sec);
		  //set scale factors
		  //vscalefactors[barange]->SetBinContent(k,j,mult+1,scaling_array[k]);
		}	        
		//checking a specific bin to see if the scaling is right; is the right bin been scaled with the correct scaling factor?	
		//if(barange == 0 && (mult+1) ==2 && k == 900 && j == 62){
		if(barange == 0 && (mult+1) ==2 && k == 0 && j == 2){
		  //if(k > -1){
		  Double_t bincontprim = vprimary_histsbbb_rebinned[barange]->GetBinContent(k,j,mult+1);
		  Double_t binconcheck = hsecondary_Pb208_Au_rebinned->GetBinContent(k,j,mult+1);
		  Double_t binconcheckscaled = vsecondary_histsbbb_rebinned[barange]->GetBinContent(k,j,mult+1);
		  cout << "******bin x,y,z = " << k << "," << j << "," << (mult+1) << ", prim bincon = " << bincontprim << ", error = " << vprimary_histsbbb_rebinned[barange]->GetBinError(k,j,mult+1) << ", unscaled sec bincon = " <<binconcheck<< ", error = " << hsecondary_Pb208_Au_rebinned->GetBinError(k,j,mult+1) <<  ", scaled sec bincon = "<<binconcheckscaled<< ", error = " << scaling_array[k]*hsecondary_Pb208_Au_rebinned->GetBinError(k,j,mult+1) << ", scaling error = " << error_scaling_sec << ", scale factor = " << scaling_array[k] << ", scale factor error = " << scaling_arrayE[k] << endl;
		}
	      }
	    }
	  }     	  
	}
	vprimary_histsbbb_rebinned[barange]->GetXaxis()->SetRangeUser(0.005,5e6);
	vprimary_histsbbb_rebinned[barange]->GetYaxis()->SetRangeUser(0.,20.);
	vprimary_histsbbb_rebinned[barange]->GetZaxis()->SetRangeUser(0.,20.);
	vsecondary_histsbbb_rebinned[barange]->GetXaxis()->SetRangeUser(0.005,5e6);
	vsecondary_histsbbb_rebinned[barange]->GetYaxis()->SetRangeUser(0.,20.);
	vsecondary_histsbbb_rebinned[barange]->GetZaxis()->SetRangeUser(0.,20.);
	
	//subtract Pb from 114Cd bib by bin and propagrate error:clean prim = cd_sub prim - scaled Pb  ==> A = x - y ==> (del A) = sqrt((del x)^2 + (del y)^2)
	for(Int_t numofbinsx = 0; numofbinsx < hprimary_sub_rebinned->GetNbinsX(); numofbinsx++){
	  for(Int_t numofbinsy = 0; numofbinsy < hprimary_sub_rebinned->GetNbinsY(); numofbinsy++){
	    for(Int_t numofbinsz = 0; numofbinsz < hprimary_sub_rebinned->GetNbinsZ(); numofbinsz++){
	      //total error = sqrt((del 114Cd)^2 + (Pb208_scaling_error)^2)
	      Double_t primbincont = vprimary_histsbbb_rebinned[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	      Double_t primbinconterr = vprimary_histsbbb_rebinned[barange]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	      Double_t secbincont = vsecondary_histsbbb_rebinned[barange]->GetBinContent(numofbinsx,numofbinsy,numofbinsz);
	      Double_t secbinconterr = vsecondary_histsbbb_rebinned[barange]->GetBinError(numofbinsx,numofbinsy,numofbinsz);
	      
	      Double_t prim_minus_sec = primbincont - secbincont;
	      Double_t prop_uncert_total = sqrt(pow(primbinconterr,2) + pow(secbinconterr,2));
	  
	      vprimary_histsbbb_rebinned[barange]->SetBinContent(numofbinsx,numofbinsy,numofbinsz,prim_minus_sec);
	      vprimary_histsbbb_rebinned[barange]->SetBinError(numofbinsx,numofbinsy,numofbinsz,prop_uncert_total);
	      
	      if(primbincont > 0 && numofbinsx <= 0  && numofbinsy <= 3){
		cout << "%%%%******bin x,y,z = " << numofbinsx << "," << numofbinsy << "," << numofbinsz << ", prim bincont bf sub (rebinned) = " << primbincont << ", error = " << primbinconterr << ", scaled " << secondary[i] << "Pb bincont = " << secbincont << ", error = " << secbinconterr << ", af sub, prim bincont (rebinned) = " << prim_minus_sec << ", error = " << prop_uncert_total << endl;
	      }
	    }
	  }
	}
	cout << endl;
      }
    }
  }
  cout << endl;

  //cout << "&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&& prim x,y,z = " << vprimary_histsbbb_rebinned[1]->GetNbinsX() <<","<< vprimary_histsbbb_rebinned[1]->GetNbinsY() << "," <<vprimary_histsbbb_rebinned[1]->GetNbinsZ() << ", sec x,y,z = " << vsecondary_histsbbb_rebinned[1]->GetNbinsX() << "," <<  vsecondary_histsbbb_rebinned[1]->GetNbinsY() <<","<< vsecondary_histsbbb_rebinned[1]->GetNbinsZ() << endl;	
	
  //********************************diagnostics for background subtractions********************************
  //cout << "*****Num of bins in Cd sub 3D , xyz = " << hprimary_sub->GetNbinsX() << " " <<  hprimary_sub->GetNbinsY() << " " <<  hprimary_sub->GetNbinsZ() << ", num of bins in clean 3D, xyz = " << vprimary_histsbbb[0]->GetNbinsX() << " " << vprimary_histsbbb[0]->GetNbinsY() << " " << vprimary_histsbbb[0]->GetNbinsZ() << endl;

  //primary before and after Cd subtraction
  TH3D *hprimary_beforesub,*hprimary_afterCdsub;
  vector<TH2D*> vhprim_allsubtracted, vhsec_Pb208scaled;
  TH2D *hprimary_beforesub2D,*hprimary_afterCdsub2D,*hprimary2D_allsubtracted, *hsecondary2D_Pb208scaled;
  Double_t multprojlow = 3.0, multprojhigh = 7.0; //Double_t multprojlow = 2.0, multprojhigh = 5.0;

  //hprimary_beforesub = (TH3D*)hprimary->Clone("hprimary_beforesub");
  hprimary_beforesub = (TH3D*)hist3D_primary->Clone("hprimary_beforesub");
  hprimary_beforesub->GetXaxis()->SetRangeUser(0.005,5e6);
  hprimary_beforesub->GetYaxis()->SetRangeUser(0.,20.);
  hprimary_beforesub->GetZaxis()->SetRangeUser(0.,20.);
  hprimary_beforesub->GetZaxis()->SetRangeUser(multprojlow,multprojlow);
  //hprimary_beforesub->SetTitle("; Neutron Energy [eV]; E_{sum} [MeV]");
  hprimary_beforesub->SetTitle(";^{}E_{n} [eV];^{}E_{sum} [MeV]");
  //hprimary_beforesub->GetXaxis()->SetLabelSize(0.055);
  //hprimary_beforesub->GetYaxis()->SetLabelSize(0.055);
  hprimary_beforesub->GetXaxis()->CenterTitle(true);
  hprimary_beforesub->GetYaxis()->CenterTitle(true);
  hprimary_beforesub2D = (TH2D*)hprimary_beforesub->Project3D("yx_primunsub");
  hprimary_beforesub2D->SetNameTitle("hprimary_unsubtracted","hprimary_unsubtracted");

  hprimary_afterCdsub = (TH3D*)hprimary_sub->Clone("hprimary_afterCdsub");
  hprimary_afterCdsub->GetXaxis()->SetRangeUser(0.005,5e6);
  hprimary_afterCdsub->GetYaxis()->SetRangeUser(0.,20.);
  hprimary_afterCdsub->GetZaxis()->SetRangeUser(0.,20.);
  hprimary_afterCdsub->GetZaxis()->SetRangeUser(multprojlow,multprojlow);
  //hprimary_afterCdsub->SetTitle("; Neutron Energy [eV]; E_{sum} [MeV]");
  hprimary_afterCdsub->SetTitle("; E_{n} [eV]; E_{sum} [MeV]");
  hprimary_afterCdsub->GetXaxis()->CenterTitle(true);
  hprimary_afterCdsub->GetYaxis()->CenterTitle(true);
  hprimary_afterCdsub2D = (TH2D*)hprimary_afterCdsub->Project3D("yx_primCdsub");
  hprimary_afterCdsub2D->SetNameTitle("hprimary_allCdsub","hprimary_allCdsub");

  c10000->cd();
  c10000->cd();
  
  //vector of TH1D and canvas for subtraction checks 
  TH3D *hprim3D_unclean,*hprim3D_Cdsub,*hprim3D_clean;
  TH2D *hprim2D_unclean,*hprim2D_Cdsub,*hprim2D_clean;
  TH1D *hprim1D_unclean,*hprim1D_Cdsub,*hprim1D_clean;
  TH1D *hprim1D_uncleanclone,*hprim1D_Cdsubclone,*hprim1D_cleanclone;
  TH3D *hsecondary3D;
  TH2D *hsecondary2D;
  TH1D *hsecondary1D;
   
  vector<TH1D*> vsecondaryhists;
  vector<vector<vector<TH1D*>>> vhprim_unclean,vhprim_uncleanclone,vhprim_Cdsub,vhprim_Cdsubclone,vhprim_clean,vhprim_cleanclone,vhprim_unclean_rebinned,vhprim_unclean_rebinnedclone,vhprim_Cdsub_rebinned,vhprim_Cdsub_rebinnedclone,vhprim_clean_rebinned,vhprim_clean_rebinnedclone;
  
  vhprim_unclean.resize(Cd114_low.size());
  vhprim_Cdsub.resize(Cd114_low.size());
  vhprim_clean.resize(Cd114_low.size());
  vhprim_uncleanclone.resize(Cd114_low.size());
  vhprim_Cdsubclone.resize(Cd114_low.size());
  vhprim_cleanclone.resize(Cd114_low.size());
  vhprim_yield.resize(Cd114_low.size());

  vhprim_unclean_rebinned.resize(Cd114_low.size());
  vhprim_Cdsub_rebinned.resize(Cd114_low.size());
  vhprim_clean_rebinned.resize(Cd114_low.size()); 
  vhprim_unclean_rebinnedclone.resize(Cd114_low.size());
  vhprim_Cdsub_rebinnedclone.resize(Cd114_low.size());
  vhprim_clean_rebinnedclone.resize(Cd114_low.size());  
  vhprim_yield_rebinned.resize(Cd114_low.size());
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    vhprim_unclean[qvwin].resize(ba_low.size());
    vhprim_Cdsub[qvwin].resize(ba_low.size());
    vhprim_clean[qvwin].resize(ba_low.size());
    vhprim_uncleanclone[qvwin].resize(ba_low.size());
    vhprim_Cdsubclone[qvwin].resize(ba_low.size());
    vhprim_cleanclone[qvwin].resize(ba_low.size());
    vhprim_yield[qvwin].resize(ba_low.size());

    vhprim_unclean_rebinned[qvwin].resize(ba_low.size());
    vhprim_Cdsub_rebinned[qvwin].resize(ba_low.size());
    vhprim_clean_rebinned[qvwin].resize(ba_low.size());
    vhprim_unclean_rebinnedclone[qvwin].resize(ba_low.size());
    vhprim_Cdsub_rebinnedclone[qvwin].resize(ba_low.size());
    vhprim_clean_rebinnedclone[qvwin].resize(ba_low.size());
    vhprim_yield_rebinned[qvwin].resize(ba_low.size());
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vhprim_unclean[qvwin][barange].resize(vmultlow.size());
      vhprim_Cdsub[qvwin][barange].resize(vmultlow.size());
      vhprim_clean[qvwin][barange].resize(vmultlow.size());
      vhprim_uncleanclone[qvwin][barange].resize(vmultlow.size());
      vhprim_Cdsubclone[qvwin][barange].resize(vmultlow.size());
      vhprim_cleanclone[qvwin][barange].resize(vmultlow.size());
      vhprim_yield[qvwin][barange].resize(vmultlow.size());

      vhprim_unclean_rebinned[qvwin][barange].resize(vmultlow.size());
      vhprim_Cdsub_rebinned[qvwin][barange].resize(vmultlow.size());
      vhprim_clean_rebinned[qvwin][barange].resize(vmultlow.size());
      vhprim_unclean_rebinnedclone[qvwin][barange].resize(vmultlow.size());
      vhprim_Cdsub_rebinnedclone[qvwin][barange].resize(vmultlow.size());
      vhprim_clean_rebinnedclone[qvwin][barange].resize(vmultlow.size());
      vhprim_yield_rebinned[qvwin][barange].resize(vmultlow.size());
    }
  }

  c10000->cd();
  c10000->cd();

  //make vector of canvas
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	vhprim_unclean[qvwin][barange][vmult] = new TH1D();
	vhprim_Cdsub[qvwin][barange][vmult] = new TH1D();
	vhprim_clean[qvwin][barange][vmult] = new TH1D();
	vhprim_uncleanclone[qvwin][barange][vmult] = new TH1D();
	vhprim_Cdsubclone[qvwin][barange][vmult] = new TH1D();
	vhprim_cleanclone[qvwin][barange][vmult] = new TH1D();
	vhprim_yield[qvwin][barange][vmult] = new TH1D();

	vhprim_unclean_rebinned[qvwin][barange][vmult] = new TH1D();
	vhprim_Cdsub_rebinned[qvwin][barange][vmult] = new TH1D();
	vhprim_clean_rebinned[qvwin][barange][vmult] = new TH1D();
	vhprim_unclean_rebinnedclone[qvwin][barange][vmult] = new TH1D();
	vhprim_Cdsub_rebinnedclone[qvwin][barange][vmult] = new TH1D();
	vhprim_clean_rebinnedclone[qvwin][barange][vmult] = new TH1D();
	vhprim_yield_rebinned[qvwin][barange][vmult] = new TH1D();
      }
    }
  }

  c10000->cd();
  c10000->cd();

  //2d vector of canvas
  vector<vector<TCanvas*>> vecprim_comp;
  vecprim_comp.resize(Cd114_low.size(),vector<TCanvas*>(ba_low.size(),new TCanvas()));
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecprim_comp[qvwin][barange] = new TCanvas(Form("cprim_comp_%g_%g_MeV_%g_%g_MeV",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange]),Form("cprim_comp_%g_%g_MeV_%g_%g_MeV",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange]));
    }
  }
 
  c10000->cd();
  c10000->cd();

  //single canvasses
  TCanvas *hcprim_raw = new TCanvas("hcprim_raw","Campare_raw_spectra_for_diff_qvalue_win_Ba_range_Mult_range");
  TCanvas *hcprim_Cdsub = new TCanvas("hcprim_Cdsub","Campare_Cdsub_spectra_for_diff_qvalue_win_Ba_range_Mult_range");
  TCanvas *hcprim_clean = new TCanvas("hcprim_clean","Campare_clean_spectra_for_diff_qvalue_win_Ba_range_Mult_range");
  TCanvas *hcprim_comp_clean_to_112 = new TCanvas("hcprim_comp_clean_to_112","Campare_clean_spectra_to_Cd112");
  TCanvas *hcprim_comp_clean_to_113 = new TCanvas("hcprim_comp_clean_to_113","Campare_clean_spectra_to_Cd113");
  TCanvas *hcprim_comp_clean_to_112_and_113 = new TCanvas("hcprim_comp_clean_to_112_and_113","Campare_clean_spectra_to_Cd112_and_Cd113");
  TCanvas *htemp_yield = new TCanvas("htemp_yield","htemp_yield");

  //compare unsubtracted, cd-subtracted and clean 1Ds and check yield shape to see where to end the cross section on the neutron axis  
  TH1D *hprimraw_sum,*hprimcdsub_sum,*hprimclean_bbb;
  hprimraw_sum = hprimary_beforesub2D->ProjectionX("hprimraw_sum");
  hprimcdsub_sum = hprimary_beforesub2D->ProjectionX("hprimcdsub_sum");
  hprimclean_bbb = hprimary_beforesub2D->ProjectionX("hprimclean_bbb");
  //hprimraw_sum->Reset();hprimcdsub_sum->Reset();hprimclean_bbb->Reset();
  
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	//unclean
	hprim3D_unclean = (TH3D*)hist3D_primary->Clone(Form("hprim_raw_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_unclean->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_unclean = (TH2D*)hprim3D_unclean->Project3D(Form("yx_%d_%d_%d_raw",qvwin,barange,vmult));
	//Cdsub
	hprim3D_Cdsub = (TH3D*)hprimary_sub->Clone(Form("hprim_Cdsub_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_Cdsub->GetZaxis()->SetRangeUser(0.0,20.0);            //this line and the next ensures that the sub 3D shows all mults and En before projections
	hprim3D_Cdsub->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_Cdsub->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_Cdsub = (TH2D*)hprim3D_Cdsub->Project3D(Form("yx_%d_%d_%d_Cdsub",qvwin,barange,vmult));
	//clean
	hprim3D_clean = (TH3D*)vprimary_histsbbb[barange]->Clone(Form("hprim_clean_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_clean->GetZaxis()->SetRangeUser(0.0,20.0);
	hprim3D_clean->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_clean->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_clean = (TH2D*)hprim3D_clean->Project3D(Form("yx_%d_%d_%d_clean",qvwin,barange,vmult));
	hprimraw_sum->Reset();hprimcdsub_sum->Reset();hprimclean_bbb->Reset();

	for(Int_t i = 0; i < hprimraw_sum->GetNbinsX(); i++){
	  TAxis *EsumAxisnew = hprim2D_unclean->GetYaxis();
	  TAxis *EnAxisnew = hprim2D_unclean->GetXaxis();
	  Double_t bincentvalraw = hprim2D_unclean->GetXaxis()->GetBinCenter(i);
	  bincentvalraw = bincentvalraw/1e6;
	  Double_t totalbincontraw = 0.;	
	  Double_t totalbinconterrorraw = 0.;
	  Double_t totalbincontCdsub = 0.;	
	  Double_t totalbinconterrorCdsub = 0.;
	  Double_t totalbincontclean = 0.;	
	  Double_t totalbinconterrorclean = 0.;
	  Int_t esumwinlow = EsumAxisnew->FindBin((Cd114_low[qvwin]+bincentvalraw));
	  Int_t esumwinhigh = EsumAxisnew->FindBin((Cd114_high[qvwin]+bincentvalraw));

	  /*if(i%100 == 0){
	    cout << "******bincentvalraw = " << i  << ",  " << bincentvalraw*1e6  << " , " << bincentvalraw << ", binlowedge = " << EnAxisnew->GetBinLowEdge(i) << ", binupedge = " << EnAxisnew->GetBinUpEdge(i)  << ", qv low = " << EsumAxisnew->FindBin(Cd114_low[qvwin]) << ", qv high = " << EsumAxisnew->FindBin(Cd114_high[qvwin]) << ", qv + en low = " << esumwinlow << ", qv + en high = " << esumwinhigh <<  endl;
	  }*/
	  
	  for(Int_t j = esumwinlow; j <= esumwinhigh; j++ ){
	    totalbincontraw = totalbincontraw + hprim2D_unclean->GetBinContent(i,j);	
	    totalbinconterrorraw = totalbinconterrorraw + hprim2D_unclean->GetBinError(i,j);
	    
	    totalbincontCdsub = totalbincontCdsub + hprim2D_Cdsub->GetBinContent(i,j);
	    totalbinconterrorCdsub = totalbinconterrorCdsub + hprim2D_Cdsub->GetBinError(i,j);

	    totalbincontclean = totalbincontclean + hprim2D_clean->GetBinContent(i,j);
	    totalbinconterrorclean = totalbinconterrorclean + hprim2D_clean->GetBinError(i,j);
	  }
	  hprimraw_sum->SetBinContent(i,totalbincontraw);
	  hprimraw_sum->SetBinError(i,totalbinconterrorraw);

	  hprimcdsub_sum->SetBinContent(i,totalbincontCdsub);
	  hprimcdsub_sum->SetBinError(i,totalbinconterrorCdsub);

	  hprimclean_bbb->SetBinContent(i,totalbincontclean);
	  hprimclean_bbb->SetBinError(i,totalbinconterrorclean);
	}
	//unclean
	hprim1D_unclean = (TH1D*)hprimraw_sum->Clone(Form("hprimraww_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_unclean->SetNameTitle(Form("hprim_raw1D_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_raw1D_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_uncleanclone = (TH1D*)hprimraw_sum->Clone(Form("hprimrawwclone_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_uncleanclone->SetNameTitle(Form("hprim_raw1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_raw1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_unclean[qvwin][barange][vmult] = hprim1D_unclean;
	vhprim_uncleanclone[qvwin][barange][vmult] = hprim1D_uncleanclone;

	//Cdsub
	hprim1D_Cdsub = (TH1D*)hprimcdsub_sum->Clone(Form("hprimCdsubb_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_Cdsub->SetNameTitle(Form("hprim_Cdsub1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_Cdsub1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_Cdsubclone = (TH1D*)hprimcdsub_sum->Clone(Form("hprimCdsubbclone_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_Cdsubclone->SetNameTitle(Form("hprim_Cdsub1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_Cdsub1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_Cdsub[qvwin][barange][vmult] = hprim1D_Cdsub;
	vhprim_Cdsubclone[qvwin][barange][vmult] = hprim1D_Cdsubclone;

	//clean
	hprim1D_clean = (TH1D*)hprimclean_bbb->Clone(Form("hprim1D_cleann_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_clean->SetNameTitle(Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_cleanclone = (TH1D*)hprimclean_bbb->Clone(Form("hprim1D_cleannclone_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_cleanclone->SetNameTitle(Form("hprim_clean1Dclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_clean[qvwin][barange][vmult] = hprim1D_clean;
	vhprim_cleanclone[qvwin][barange][vmult] = hprim1D_cleanclone;
	vhprim_yield[qvwin][barange][vmult] = hprim1D_clean;
	
	/*/Cdsub
	hprim3D_Cdsub = (TH3D*)hprimary_sub->Clone(Form("hprim_Cdsub_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_Cdsub->GetZaxis()->SetRangeUser(0.0,20.0);            //this line and the next ensures that the sub 3D shows all mults and En before projections
	hprim3D_Cdsub->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_Cdsub->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_Cdsub = (TH2D*)hprim3D_Cdsub->Project3D(Form("yx_%d_%d_%d_Cdsub",qvwin,barange,vmult));
	
	for(Int_t i = 0; i < hprimcdsub_sum->GetNbinsX(); i++){
	  Double_t bincentvalraw = hprim2D_Cdsub->GetXaxis()->GetBinCenter(i);
	  bincentvalraw = bincentvalraw/1e6;
	  Double_t totalbincont = 0.;	
	  Double_t totalbinconterror = 0.;
	  Int_t esumwinlow = EsumAxisnew->FindBin((Cd114_low[qvwin]+bincentvalraw));
	  Int_t esumwinhigh = EsumAxisnew->FindBin((Cd114_high[qvwin]+bincentvalraw));
	  for(Int_t j = esumwinlow; j <= esumwinhigh; j++ ){
	    totalbincont = totalbincont + hprim2D_Cdsub->GetBinContent(i,j);	
	    totalbinconterror = totalbinconterror + hprim2D_Cdsub->GetBinError(i,j);
	  }
	  hprimcdsub_sum->SetBinContent(i,totalbincont);
	  hprimcdsub_sum->SetBinError(i,totalbinconterror);
	}
	hprim1D_Cdsub = (TH1D*)hprimcdsub_sum->Clone(Form("hprimCdsubb_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_Cdsub->SetNameTitle(Form("hprim_Cdsub1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_Cdsub1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_Cdsubclone = (TH1D*)hprimcdsub_sum->Clone(Form("hprimCdsubbclone_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_Cdsubclone->SetNameTitle(Form("hprim_Cdsub1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_Cdsub1D_clone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_Cdsub[qvwin][barange][vmult] = hprim1D_Cdsub;
	vhprim_Cdsubclone[qvwin][barange][vmult] = hprim1D_Cdsubclone;

	//clean
	hprim3D_clean = (TH3D*)vprimary_histsbbb[barange]->Clone(Form("hprim_clean_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_clean->GetZaxis()->SetRangeUser(0.0,20.0);
	hprim3D_clean->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_clean->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_clean = (TH2D*)hprim3D_clean->Project3D(Form("yx_%d_%d_%d_clean",qvwin,barange,vmult));

	for(Int_t i = 0; i < hprimclean_bbb->GetNbinsX(); i++){
	  Double_t bincentvalraw = hprim2D_clean->GetXaxis()->GetBinCenter(i);
	  bincentvalraw = bincentvalraw/1e6;
	  Double_t totalbincont = 0.;	
	  Double_t totalbinconterror = 0.;
	  Int_t esumwinlow = EsumAxisnew->FindBin((Cd114_low[qvwin]+bincentvalraw));
	  Int_t esumwinhigh = EsumAxisnew->FindBin((Cd114_high[qvwin]+bincentvalraw));
	  for(Int_t j = esumwinlow; j <= esumwinhigh; j++ ){
	    totalbincont = totalbincont + hprim2D_clean->GetBinContent(i,j);	
	    totalbinconterror = totalbinconterror + hprim2D_clean->GetBinError(i,j);
	  }
	  hprimclean_bbb->SetBinContent(i,totalbincont);
	  hprimclean_bbb->SetBinError(i,totalbinconterror);
	}
	hprim1D_clean = (TH1D*)hprimclean_bbb->Clone(Form("hprim1D_cleann_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_clean->SetNameTitle(Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_cleanclone = (TH1D*)hprimclean_bbb->Clone(Form("hprim1D_cleannclone_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_cleanclone->SetNameTitle(Form("hprim_clean1Dclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_clean1D_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_clean[qvwin][barange][vmult] = hprim1D_clean;
	vhprim_cleanclone[qvwin][barange][vmult] = hprim1D_cleanclone;
	vhprim_yield[qvwin][barange][vmult] = hprim1D_clean;*/
	}
      }
    }
 
  c10000->cd();
  c10000->cd();

  //secondaries
  for(Int_t i = 0; i < hist3D_secondary.size(); i++){
    for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
      for(Int_t barange = 0; barange < ba_low.size(); barange++){
	for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	  hsecondary3D = (TH3D*)hist3D_secondary[i]->Clone(Form("hsecondary3D%d_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",secondary[i],Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	  hsecondary3D->GetZaxis()->SetRangeUser(0.0,20.0);
	  hsecondary3D->GetXaxis()->SetRangeUser(0.005,5e6);
	  hsecondary3D->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	  hsecondary2D = (TH2D*)hsecondary3D->Project3D(Form("yx_%d",secondary[i]));
	  hsecondary1D = hsecondary2D->ProjectionX(Form("hsecondary1D%d_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",secondary[i],Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	  vsecondaryhists.push_back(hsecondary1D);
	}
      }
    }
  }
 
  c10000->cd();
  c10000->cd();

  //compare unsubtracted for various qvalue windows, Ba ranges and multiplicities
  //unclean primary: compare for various qvalue windows, Ba ranges and multiplicities 
  Int_t colorval = 1;
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 5) colorval++; //skip yellow
	vhprim_unclean[qvwin][barange][vmult]->SetLineColor(colorval);
	vhprim_unclean[qvwin][barange][vmult]->SetLineWidth(2);	
	colorval++;
      }
    }
  }
  colorval = 1;
  hcprim_raw->cd(); gPad->SetLogx(); gPad->SetLogy();
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 1){
	  vhprim_unclean[qvwin][barange][vmult]->Draw("hist");
	}
	else{
	  vhprim_unclean[qvwin][barange][vmult]->Draw("hist same");
	}
	colorval++;
      }
    }
  }
  colorval = 1;
  auto *legend1 = new TLegend(0.1,0.7,0.28,0.9);
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 5) colorval++; //skip yellow
	legend1->AddEntry(vhprim_unclean[qvwin][barange][vmult],Form("vhprim_unclean_%g_%g_MeV_%g_%g_MeV_%d_%d_mult_%d",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1,colorval), "l");
	colorval++;
      } 
    }
  }
  legend1->Draw();

  c10000->cd();
  c10000->cd();
 
  //Cd-subtracted primary: compare for various qvalue windows, Ba ranges and multiplicities
  colorval = 1;
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 5) colorval++; //skip yellow
	vhprim_Cdsub[qvwin][barange][vmult]->SetLineColor(colorval);
	vhprim_Cdsub[qvwin][barange][vmult]->SetLineWidth(2);
	colorval++;
      }
    }
  }
  colorval = 1;
  hcprim_Cdsub->cd();  gPad->SetLogx();  gPad->SetLogy();
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 1){ 
	  vhprim_Cdsub[qvwin][barange][vmult]->Draw("hist");
	}else{
	  vhprim_Cdsub[qvwin][barange][vmult]->Draw("hist same");
	}
	colorval++;
      }
    }
  }
  colorval = 1;
  auto *legend2 = new TLegend(0.1,0.7,0.28,0.9);
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 5) colorval++; //skip yellow
	legend2->AddEntry(vhprim_Cdsub[qvwin][barange][vmult],Form("vhprim_Cdsub_%g_%g_MeV_%g_%g_MeV_%d_%d_mult_%d",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1,colorval), "l");
	colorval++;
      } 
    }
  }
  legend2->Draw();

  c10000->cd();
  c10000->cd();
  
  //Clean primary: compare for various qvalue windows, Ba ranges and multiplicities *************
  colorval = 1;
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 5) colorval++; //skip yellow
	vhprim_clean[qvwin][barange][vmult]->SetLineColor(colorval);
	vhprim_clean[qvwin][barange][vmult]->SetLineWidth(2);
	colorval++;
      }
    }
  }
  colorval = 1;
  hcprim_clean->cd(); gPad->SetLogx(); gPad->SetLogy();
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 1){ 
	  vhprim_clean[qvwin][barange][vmult]->Draw("hist");
	}else{
	  vhprim_clean[qvwin][barange][vmult]->Draw("hist same");
	}
	colorval++;
      }
    }
  }
  colorval = 1;
  auto *legend3 = new TLegend(0.1,0.7,0.28,0.9);
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(colorval == 5) colorval++; //skip yellow
	legend3->AddEntry(vhprim_clean[qvwin][barange][vmult],Form("vhprim_clean_%g_%g_MeV_%g_%g_MeV_%d_%d_mult_%d",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1,colorval), "l");
	colorval++;
      } 
    }
  }
  legend3->Draw();
 
  c10000->cd();
  c10000->cd();

  //colorval = 1;
  //comparing raw, Cd-sub and clean primary for various qvalue windows, Ba ranges and multiplicities
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecprim_comp[qvwin][barange]->cd(); gPad->SetLogx(); gPad->SetLogy();
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){ 
	if(vmulthigh[vmult] == 6){
	  vhprim_uncleanclone[qvwin][barange][vmult]->SetLineColor(kCyan); 
	  vhprim_Cdsubclone[qvwin][barange][vmult]->SetLineColor(kViolet);
	  vhprim_cleanclone[qvwin][barange][vmult]->SetLineColor(kGreen);
	}
	if(vmulthigh[vmult] == 7){
	  vhprim_uncleanclone[qvwin][barange][vmult]->SetLineColor(kBlue);
	  vhprim_Cdsubclone[qvwin][barange][vmult]->SetLineColor(kRed);
	  vhprim_cleanclone[qvwin][barange][vmult]->SetLineColor(kBlack);
	}	
	vhprim_uncleanclone[qvwin][barange][vmult]->SetLineWidth(2);
	vhprim_Cdsubclone[qvwin][barange][vmult]->SetLineWidth(2);	
	vhprim_cleanclone[qvwin][barange][vmult]->SetLineWidth(2);
	vhprim_uncleanclone[qvwin][barange][vmult]->Draw("hist");
	vhprim_Cdsubclone[qvwin][barange][vmult]->Draw("hist same");
	vhprim_cleanclone[qvwin][barange][vmult]->Draw("hist same");
      }
    }
  }

  c10000->cd();
  c10000->cd();

  //choose temporal yield and compare to secondary to see how subtraction did
  cout << "names of histograms for identification ..." << endl;
  //get name of clean primaries
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	cout << qvwin << "," << barange << "," << vmult << ", name of prim hist = " << vhprim_clean[qvwin][barange][vmult]->GetName() << endl;
      }
    }
  }
  /*cout << endl << endl;
  //get the secondary to use
  for(Int_t i = 0; i < vsecondaryhists.size(); i++){
    cout << i << ", name of sec hist = " << vsecondaryhists[i]->GetName() << endl;
  }*/

  c10000->cd();
  c10000->cd();

  //all to 112
  auto *legend5 = new TLegend(0.1,0.7,0.28,0.9);
  hcprim_comp_clean_to_112->cd();
  gPad->SetLogx();
  gPad->SetLogy();

  vhprim_unclean[1][0][1]->SetLineColor(kBlue);
  vhprim_unclean[1][0][1]->SetLineWidth(2);
  vhprim_Cdsub[1][0][1]->SetLineColor(kGreen);
  vhprim_Cdsub[1][0][1]->SetLineWidth(2);
  vhprim_clean[1][0][1]->SetLineColor(kBlack);
  vhprim_clean[1][0][1]->SetLineWidth(2);
  vsecondaryhists[3]->SetLineColor(kRed);
  vsecondaryhists[3]->SetLineWidth(2);

  vhprim_unclean[1][0][1]->Draw("hist");
  vhprim_Cdsub[1][0][1]->Draw("hist same");
  vhprim_clean[1][0][1]->Draw("hist same");
  vsecondaryhists[3]->Draw("hist same");

  legend5->AddEntry(vhprim_unclean[1][0][1],"vhprim_unclean_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend5->AddEntry(vhprim_Cdsub[1][0][1],"vhprim_Cdsub_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend5->AddEntry(vhprim_clean[1][0][1],"vhprim_clean_temp_yield_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend5->AddEntry(vsecondaryhists[3],"Cd112_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend5->Draw();
  gPad->Modified();
  gPad->Update();
 
  c10000->cd();
  c10000->cd();

  //all to 113
  auto *legend6 = new TLegend(0.1,0.7,0.28,0.9);
  hcprim_comp_clean_to_113->cd();
  gPad->SetLogx();
  gPad->SetLogy();

  vsecondaryhists[13]->SetLineColor(kCyan);
  vsecondaryhists[13]->SetLineWidth(2);

  vhprim_unclean[1][0][1]->Draw("hist");
  vhprim_Cdsub[1][0][1]->Draw("hist same");
  vhprim_clean[1][0][1]->Draw("hist same");
  vsecondaryhists[13]->Draw("hist same");

  legend6->AddEntry(vhprim_unclean[1][0][1],"vhprim_unclean_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend6->AddEntry(vhprim_Cdsub[1][0][1],"vhprim_Cdsub_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend6->AddEntry(vhprim_clean[1][0][1],"vhprim_clean_temp_yield_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend6->AddEntry(vsecondaryhists[13],"Cd113_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend6->Draw();
  gPad->Modified();
  gPad->Update();


  c10000->cd();
  c10000->cd();

  //all to 112 and 113
  auto *legend7 = new TLegend(0.1,0.7,0.28,0.9);
  hcprim_comp_clean_to_112_and_113->cd();
  gPad->SetLogx();
  gPad->SetLogy();

  vhprim_unclean[1][0][1]->Draw("hist");
  vhprim_Cdsub[1][0][1]->Draw("hist same");
  vhprim_clean[1][0][1]->Draw("hist same");
  vsecondaryhists[3]->Draw("hist same");
  vsecondaryhists[13]->Draw("hist same");

  legend7->AddEntry(vhprim_unclean[1][0][1],"vhprim_unclean_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend7->AddEntry(vhprim_Cdsub[1][0][1],"vhprim_Cdsub_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend7->AddEntry(vhprim_clean[1][0][1],"vhprim_clean_temp_yield_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend7->AddEntry(vsecondaryhists[3],"Cd112_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend7->AddEntry(vsecondaryhists[13],"Cd113_5.1_5.8_MeV_7.5_9.5_MeV_2_6_mult","l");
  legend7->Draw();

  c10000->cd();
  c10000->cd();

  //yield
  htemp_yield->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  vhprim_clean[1][0][1]->Draw("hist");
  gPad->Update();

  c10000->cd();
  c10000->cd();

  //*****************************diagnostic plots for yield shape**************************************
  //.1 check quality of bin by bin multiplicity scaling and subtraction to see the multiplicities to include in final esum
  auto legend7a = new TLegend(0.1,0.7,0.28,0.9);//(0.1,0.7,0.48,0.9)
  //legend7a->SetHeader("The Legend Title","C"); // option "C" allows to center the header
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    hprimary_sub->GetXaxis()->SetRangeUser(0.005,5e6);
    hprimary_sub->GetYaxis()->SetRangeUser(0.,20.);
    hprimary_sub->GetZaxis()->SetRangeUser(0.,20.);
    vprimary_histsbbb[barange]->GetXaxis()->SetRangeUser(0.005,5e6);
    vprimary_histsbbb[barange]->GetYaxis()->SetRangeUser(0.,20.);
    vprimary_histsbbb[barange]->GetZaxis()->SetRangeUser(0.,20.);
    vsecondary_histsbbb[barange]->GetXaxis()->SetRangeUser(0.005,5e6);
    vsecondary_histsbbb[barange]->GetYaxis()->SetRangeUser(0.,20.);
    vsecondary_histsbbb[barange]->GetZaxis()->SetRangeUser(0.,20.);
    for(int mult = 0; mult < hprimary_sub->GetNbinsZ(); mult++){ 
      hprimary_sub->GetZaxis()->SetRangeUser(mult,mult+1);
      vprimary_histsbbb[barange]->GetZaxis()->SetRangeUser(mult,mult+1);
      vsecondary_histsbbb[barange]->GetZaxis()->SetRangeUser(mult,mult+1);
      for(Int_t Engate = 0; Engate < vEnlow.size(); Engate++){
	if(mult >= 2 && mult <= 7){
	  subdiagnostics[barange][mult][Engate]->cd();
	  gPad->SetLogy();

	  hprimary_sub->GetXaxis()->SetRangeUser(Enlowbin[Engate],Enhighbin[Engate]);
	  vprimary_histsbbb[barange]->GetXaxis()->SetRangeUser(Enlowbin[Engate],Enhighbin[Engate]);
	  vsecondary_histsbbb[barange]->GetXaxis()->SetRangeUser(Enlowbin[Engate],Enhighbin[Engate]);

	  vprimbf[barange][mult][Engate] = (TH1D*)hprimary_sub->Project3D(Form("y_%d_%d_%d",barange,mult,Engate));
	  vprimbf[barange][mult][Engate]->SetNameTitle(Form("hprimary_bf_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]),Form("hprimary_bf_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));
	  vprimaf[barange][mult][Engate] = (TH1D*)vprimary_histsbbb[barange]->Project3D(Form("y_%d_%d_%d",barange,mult,Engate));
	  vprimaf[barange][mult][Engate]->SetNameTitle(Form("hprimary_af_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]),Form("hprimary_af_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));
	  vpbscaled[barange][mult][Engate] = (TH1D*)vsecondary_histsbbb[barange]->Project3D(Form("y_%d_%d_%d",barange,mult,Engate));
	  vpbscaled[barange][mult][Engate]->SetNameTitle(Form("hpbscaled_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]),Form("hpbscaled_%g_%g_MeV_%d_%d_mult_%g_%g_eV",ba_low[barange],ba_high[barange],mult,mult+1,vEnlow[Engate],vEnhigh[Engate]));

	  vprimbf[barange][mult][Engate]->SetLineColor(kBlack);
	  vprimbf[barange][mult][Engate]->SetLineWidth(2);
	  vprimaf[barange][mult][Engate]->SetLineColor(kBlue);
	  vprimaf[barange][mult][Engate]->SetLineWidth(2);
	  vpbscaled[barange][mult][Engate]->SetLineColor(kGreen);
	  vpbscaled[barange][mult][Engate]->SetLineWidth(2);
	  vpbscaled[barange][mult][Engate]->SetTitle("; Esum [MeV]; Counts/100 keV");
	  vpbscaled[barange][mult][Engate]->GetXaxis()->CenterTitle(true);
	  vpbscaled[barange][mult][Engate]->GetYaxis()->CenterTitle(true);

	  //draw unsubtracted, yield and scaled Pb
	  vpbscaled[barange][mult][Engate]->Draw("hist");
	  vprimbf[barange][mult][Engate]->Draw("histsame");
	  vprimaf[barange][mult][Engate]->Draw("histsame");
	
	  /*if(){ 
	    legend7a->AddEntry(vprimbf[barange][mult][Engate],"hprim_raw","l");
	    legend7a->AddEntry(vprimaf[barange][mult][Engate],"hprim_clean","l");
	    legend7a->AddEntry(vpbscaled[barange][mult][Engate],"hpsec_scaledPb","l");
	    }
	    legend7a->Draw();*/
	}
      } 
    }
  }  

  c10000->cd();
  c10000->cd();

  //draw only yield
  TLine *lyn1 = new TLine(4.0,0.0,10.0,0.0);
  lyn1->SetLineColor(kRed);
  lyn1->SetLineWidth(2);
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int mult = 0; mult < hprimary_sub->GetNbinsZ(); mult++){ 
      for(Int_t Engate = 0; Engate < vEnlow.size(); Engate++){
	yielddiagnostics[barange][mult][Engate]->cd();
	vprimaf[barange][mult][Engate]->GetXaxis()->SetRangeUser(4,10);
	vprimaf[barange][mult][Engate]->Draw("hists");
	lyn1->Draw("same");
	yielddiagnostics[barange][mult][Engate]->Update();
      }
    }
  }

  c10000->cd();
  c10000->cd();
  
  //for slide show in script
  /*for(Int_t barange = 0; barange <  ba_low.size(); barange++){ 
    Double_t lowf = trunc(ba_low[barange]);
    Double_t lowdiff = ba_low[barange] - lowf;
    Double_t lows = 10 * lowdiff;
    Double_t highf = trunc(ba_high[barange]);
    Double_t highdiff = ba_high[barange] - highf;
    Double_t highs = 10 * highdiff;
    for(int mult = 0; mult < hprimary_sub->GetNbinsZ(); mult++){ 
    if(mult > 0 && mult <= 7){
    vprimary_histsbbb[barange]->GetZaxis()->SetRangeUser(mult,mult+1);
    for(Int_t Engate = 0; Engate < hprimary_sub->GetNbinsX(); Engate++){
    Double_t bincenter = hprimary_sub->GetXaxis()->GetBinCenter(Engate);
    vprimary_histsbbb[barange]->GetXaxis()->SetRangeUser(Engate,Engate+1);
    vprimaf_slides[barange][mult][Engate] = (TH1D*)vprimary_histsbbb[barange]->Project3D(Form("y_%d_%d_%d",barange,mult,Engate));
    vprimaf_slides[barange][mult][Engate]->SetNameTitle(Form("hprimary_af_slide_%gpt%g_%gpt%g_MeV_%d_%d_mult_%d_bin",lowf,lows,highf,highs,mult,mult+1,Engate),Form("hprimary_af_slide_%gpt%g_%gpt%g_MeV_%d_%d_mult_%d_bin",lowf,lows,highf,highs,mult,mult+1,Engate));
    vprimaf_slides[barange][mult][Engate]->GetXaxis()->SetRangeUser(4,10);
    }
    }
    }
    }*/
  //the slides showed that the subtracted did well to the 7.5 to 9.5 MeV Esum range and multiplicies 2-5; therefore to compare the outcome of the subtractions with raw, data, cd subtracted 114Cd, Scaled Pb208 and "clean" 114Cd
  //*** all multiplicities
  //primary histograms before subtraction
  /*hprimary_yx  = (TH2D*)hprimary->Project3D("yx"); 
  //Q-value cut to get 1D projectionX
  Int_t Cd114_lowbin = EsumAxis->FindBin(Cd114_low);
  Int_t Cd114_highbin = EsumAxis->FindBin(Cd114_high);
  hprimary_yx_projx = hprimary_yx->ProjectionX("hprimary_yx_projx",Cd114_lowbin,Cd114_highbin);
  //Make a 1D projection to get the Ba peaks 1D projectionY
  Int_t Enlowbound = EnAxis->FindBin(lower_bound);
  Int_t Enhighbound = EnAxis->FindBin(upper_bound);
  hprimary_yx_projy = hprimary_yx->ProjectionY("hprimary_yx_projy",Enlowbound,Enhighbound);
  //primary histograms after Cd subtraction
  hprimary_sub_yx  = (TH2D*)hprimary_sub->Project3D("yx");
  hprimary_sub_yx_projx = hprimary_sub_yx->ProjectionX("hprimary_sub_yx_projx",Cd114_lowbin,Cd114_highbin);
  hprimary_sub_yx_projy = hprimary_sub_yx->ProjectionY("hprimary_sub_yx_projy",Enlowbound,Enhighbound);
  //secondary histograms
  for(int i = 0; i < secondary.size(); i++){
  hsecondary_yx = (TH2D*)hist3D_secondary[i]->Project3D(Form("yx_%d_2D",secondary[i]));
  hsecondary_yx_projx = hsecondary_yx->ProjectionX(Form("hsecondary_%d_yx_projx",secondary[i]),Cd114_lowbin,Cd114_highbin);
  hsecondary_yx_projy = hsecondary_yx->ProjectionY(Form("hsecondary_%d_yx_projy",secondary[i]),Enlowbound,Enhighbound); 
  secondary2D.push_back(hsecondary_yx);
  secondary1D_projx.push_back(hsecondary_yx_projx);
  secondary1D_projy.push_back(hsecondary_yx_projy);
  }*/

  c10000->cd();
  c10000->cd();

  //2. check the right bpd to use beyond 10 keV (checks done at 400 keV)
  cout << endl << endl;
  vector<Int_t> vrebinfactor = {1,2,4,10,20}, binsperdec = {200,100,50,20,10};
  Double_t Energy1eV = 1., Energy10eV = 10., Energy100eV = 100., Energy400keV = 400000.,Energy4eV = 4.,Energy8eV = 8.,Energy39eV = 39.;

  for(Int_t i = 0; i < vrebinfactor.size(); i++){
    TH3D *hprimary_bpdtest = (TH3D*)vprimary_histsbbb[0]->Clone(Form("hprim_clean_%d_bpd",binsperdec[i]));
    hprimary_bpdtest->RebinX(vrebinfactor[i]);
    TAxis *Enaxisss = hprimary_bpdtest->GetXaxis();
    Int_t binat1eV = Enaxisss->FindBin(Energy1eV);
    Int_t binat10eV = Enaxisss->FindBin(Energy10eV);
    Int_t binat100eV = Enaxisss->FindBin(Energy100eV);
    Int_t binat400keV = Enaxisss->FindBin(Energy400keV);
    
    Double_t Enbinlowedge = Enaxisss->GetBinLowEdge(binat400keV);
    Double_t EnbinUpedge = Enaxisss->GetBinUpEdge(binat400keV);
    Double_t energybinwidth = (EnbinUpedge-Enbinlowedge);
    Double_t binwidth400keV = Enaxisss->GetBinWidth(binat400keV);  
    Double_t tofedge1 = En22tof(Enbinlowedge);
    Double_t tofedge2 = En22tof(EnbinUpedge);
    Double_t timewidth = (tofedge1-tofedge2);
    Double_t energywidthuncert = tof22En(145);
    Double_t energybinwidth_cal = tof22En(timewidth);
  
    cout << "&&& hprimary_bpdtest: En bins (total) = " << hprimary_bpdtest->GetNbinsX() << ", binnum @ 1 eV = " << binat1eV << ", 10 eV = " << binat10eV << ", 100 eV = " << binat1eV << ", 400 keV = " << binat400keV << ", *****==> bins per decade = " << (binat10eV-binat1eV) << endl; 
    cout << "&&& @400 keV, lowbinedge = " << Enbinlowedge << " eV, upbindege = " << EnbinUpedge << " eV, tof1 = " << tofedge1 << " ns, tof2 = " << tofedge2 << " ns, timewdith_uncer/width = 145ns/" << timewidth << "ns = " << 145/timewidth << endl << endl;
    //cout << "&&& @400 keV, lowbinedge = " << Enbinlowedge << " eV, upbindege = " << EnbinUpedge << " eV, tof1 = " << tofedge1 << " ns, tof2 = " << tofedge2 << " ns, timewdith_uncer/width = 145ns/" << timewidth << "ns = " << 145/timewidth << ", energywidth_uncer/width = " << energywidthuncert << "eV/" << energybinwidth_cal << "eV = " << energywidthuncert/energybinwidth_cal << endl << endl;
    //cout << "edge = " << Enbinlowedge << ", in time " << tofedge1 << ", back to energy = " << tof22En(tofedge1) << endl;  
  }

  c10000->cd();
  c10000->cd();

  //3. check the Esum shape/peak for the chosen bpd at 400 keV 
  TH3D *hprim3D_uncleanEsum,*hprim3D_CdsubEsum,*hprim3D_cleanEsum,*hsecondaryPb3Dunscaled,*hsecondaryPb3D;
  TH2D *hprim2D_uncleanEsum,*hprim2D_CdsubEsum,*hprim2D_cleanEsum,*hsecondaryPb2Dunscaled,*hsecondaryPb2D;
  TH1D *hprim1D_uncleanEsum,*hprim1D_CdsubEsum,*hprim1D_cleanEsum,*hsecondaryPb1Dunscaled,*hsecondaryPb1D,*hprim1D_uncleanEsummid,*hprim1D_CdsubEsummid,*hprim1D_cleanEsummid,*hsecondaryPb1Dunscaledmid,*hsecondaryPb1Dmid,*hprim1D_uncleanEsumhighlow,*hprim1D_CdsubEsumhighlow,*hprim1D_cleanEsumhighlow,*hsecondaryPb1Dunscaledhighlow,*hsecondaryPb1Dhighlow,*hprim1D_uncleanEsumlow,*hprim1D_CdsubEsumlow,*hprim1D_cleanEsumlow,*hsecondaryPb1Dunscaledlow,*hsecondaryPb1Dlow;

  //vector
  vector<vector<vector<TH1D*>>> vhprim_uncleanEsum,vhprim_CdsubEsum,vhprim_cleanEsum,vhsecPb_Esumunscaled,vhsecPb_Esumscaled,vhprim_uncleanEsummid,vhprim_CdsubEsummid,vhprim_cleanEsummid,vhsecPb_Esumunscaledmid,vhsecPb_Esumscaledmid,vhprim_uncleanEsumhighlow,vhprim_CdsubEsumhighlow,vhprim_cleanEsumhighlow,vhsecPb_Esumunscaledhighlow,vhsecPb_Esumscaledhighlow,vhprim_uncleanEsumlow,vhprim_CdsubEsumlow,vhprim_cleanEsumlow,vhsecPb_Esumunscaledlow,vhsecPb_Esumscaledlow; 
 
  vhprim_uncleanEsum.resize(vrebinfactor.size());
  vhprim_CdsubEsum.resize(vrebinfactor.size());
  vhprim_cleanEsum.resize(vrebinfactor.size());
  vhsecPb_Esumunscaled.resize(vrebinfactor.size());
  vhsecPb_Esumscaled.resize(vrebinfactor.size());
  vhprim_uncleanEsummid.resize(vrebinfactor.size());
  vhprim_CdsubEsummid.resize(vrebinfactor.size());
  vhprim_cleanEsummid.resize(vrebinfactor.size());
  vhsecPb_Esumunscaledmid.resize(vrebinfactor.size());
  vhsecPb_Esumscaledmid.resize(vrebinfactor.size());
  vhprim_uncleanEsumhighlow.resize(vrebinfactor.size());
  vhprim_CdsubEsumhighlow.resize(vrebinfactor.size());
  vhprim_cleanEsumhighlow.resize(vrebinfactor.size());
  vhsecPb_Esumunscaledhighlow.resize(vrebinfactor.size());
  vhsecPb_Esumscaledhighlow.resize(vrebinfactor.size());
  vhprim_uncleanEsumlow.resize(vrebinfactor.size());
  vhprim_CdsubEsumlow.resize(vrebinfactor.size());
  vhprim_cleanEsumlow.resize(vrebinfactor.size());
  vhsecPb_Esumunscaledlow.resize(vrebinfactor.size());
  vhsecPb_Esumscaledlow.resize(vrebinfactor.size());

  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    vhprim_uncleanEsum[qvwin].resize(ba_low.size());
    vhprim_CdsubEsum[qvwin].resize(ba_low.size());
    vhprim_cleanEsum[qvwin].resize(ba_low.size());
    vhsecPb_Esumunscaled[qvwin].resize(ba_low.size());
    vhsecPb_Esumscaled[qvwin].resize(ba_low.size());
    vhprim_uncleanEsummid[qvwin].resize(ba_low.size());
    vhprim_CdsubEsummid[qvwin].resize(ba_low.size());
    vhprim_cleanEsummid[qvwin].resize(ba_low.size());
    vhsecPb_Esumunscaledmid[qvwin].resize(ba_low.size());
    vhsecPb_Esumscaledmid[qvwin].resize(ba_low.size());
    vhprim_uncleanEsumhighlow[qvwin].resize(ba_low.size()); 
    vhprim_CdsubEsumhighlow[qvwin].resize(ba_low.size());
    vhprim_cleanEsumhighlow[qvwin].resize(ba_low.size());
    vhsecPb_Esumunscaledhighlow[qvwin].resize(ba_low.size());
    vhsecPb_Esumscaledhighlow[qvwin].resize(ba_low.size()); 
    vhprim_uncleanEsumlow[qvwin].resize(ba_low.size());
    vhprim_CdsubEsumlow[qvwin].resize(ba_low.size());  
    vhprim_cleanEsumlow[qvwin].resize(ba_low.size());
    vhsecPb_Esumunscaledlow[qvwin].resize(ba_low.size());
    vhsecPb_Esumscaledlow[qvwin].resize(ba_low.size());  
  
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vhprim_uncleanEsum[qvwin][barange].resize(vmultlow.size());
      vhprim_CdsubEsum[qvwin][barange].resize(vmultlow.size());
      vhprim_cleanEsum[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumunscaled[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumscaled[qvwin][barange].resize(vmultlow.size());
      vhprim_uncleanEsummid[qvwin][barange].resize(vmultlow.size());
      vhprim_CdsubEsummid[qvwin][barange].resize(vmultlow.size());
      vhprim_cleanEsummid[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumunscaledmid[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumscaledmid[qvwin][barange].resize(vmultlow.size());
      vhprim_uncleanEsumhighlow[qvwin][barange].resize(vmultlow.size());
      vhprim_CdsubEsumhighlow[qvwin][barange].resize(vmultlow.size());
      vhprim_cleanEsumhighlow[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumunscaledhighlow[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumscaledhighlow[qvwin][barange].resize(vmultlow.size());
      vhprim_uncleanEsumlow[qvwin][barange].resize(vmultlow.size());
      vhprim_CdsubEsumlow[qvwin][barange].resize(vmultlow.size());
      vhprim_cleanEsumlow[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumunscaledlow[qvwin][barange].resize(vmultlow.size());
      vhsecPb_Esumscaledlow[qvwin][barange].resize(vmultlow.size());    
    }
  }
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){        
	vhprim_uncleanEsum[qvwin][barange][vmult] = new TH1D();
	vhprim_CdsubEsum[qvwin][barange][vmult] = new TH1D();
	vhprim_cleanEsum[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumunscaled[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumscaled[qvwin][barange][vmult] = new TH1D();
	vhprim_uncleanEsummid[qvwin][barange][vmult] = new TH1D();
	vhprim_CdsubEsummid[qvwin][barange][vmult] = new TH1D();
	vhprim_cleanEsummid[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumunscaledmid[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumscaledmid[qvwin][barange][vmult] = new TH1D();
	vhprim_uncleanEsumhighlow[qvwin][barange][vmult] = new TH1D();
	vhprim_CdsubEsumhighlow[qvwin][barange][vmult] = new TH1D();
	vhprim_cleanEsumhighlow[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumscaledhighlow[qvwin][barange][vmult] = new TH1D();
	vhprim_uncleanEsumlow[qvwin][barange][vmult] = new TH1D();
	vhprim_CdsubEsumlow[qvwin][barange][vmult] = new TH1D();
	vhprim_cleanEsumlow[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumunscaledlow[qvwin][barange][vmult] = new TH1D();
	vhsecPb_Esumscaledlow[qvwin][barange][vmult] = new TH1D();
      }
    }
  }
 
  c10000->cd();
  c10000->cd();

  //canvas
  vector<vector<TCanvas*>> vecEsum_peak,vecEsum_peakhighmid,vecEsum_peakhighlow,vecEsum_peaklow;
  vecEsum_peak.resize(vrebinfactor.size(),vector<TCanvas*>(ba_low.size(),new TCanvas()));
  vecEsum_peakhighmid.resize(vrebinfactor.size(),vector<TCanvas*>(ba_low.size(),new TCanvas()));
  vecEsum_peakhighlow.resize(vrebinfactor.size(),vector<TCanvas*>(ba_low.size(),new TCanvas()));
  vecEsum_peaklow.resize(vrebinfactor.size(),vector<TCanvas*>(ba_low.size(),new TCanvas()));

  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){      
      TH3D *hist3D_primEsumshape = (TH3D*)hist3D_primary->Clone("hist3D_primEsumshape");
      hist3D_primEsumshape->RebinX(vrebinfactor[qvwin]);
      TAxis *Enaxisss = hist3D_primEsumshape->GetXaxis();
      Int_t binat400keV = Enaxisss->FindBin(Energy400keV);
      Int_t binat39eV = Enaxisss->FindBin(Energy39eV);
      Int_t binat8eV = Enaxisss->FindBin(Energy8eV);
      Int_t binat4eV = Enaxisss->FindBin(Energy4eV); 

      vecEsum_peak[qvwin][barange] = new TCanvas(Form("cvecEsum_peak_%d_bpd_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",binsperdec[qvwin],Energy400keV,binat400keV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat400keV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange]),Form("cvecEsum_peak_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",Energy400keV,binat400keV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat400keV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange]));
      vecEsum_peakhighmid[qvwin][barange] = new TCanvas(Form("cvecEsum_peakmid_%d_bpd_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",binsperdec[qvwin],Energy39eV,binat39eV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat39eV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange]),Form("cvecEsum_peakmid_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",Energy39eV,binat39eV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat39eV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange]));
      vecEsum_peakhighlow[qvwin][barange] = new TCanvas(Form("cvecEsum_peakhighlow_%d_bpd_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",binsperdec[qvwin],Energy8eV,binat8eV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat8eV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat8eV),ba_low[barange],ba_high[barange]),Form("cvecEsumlow_peaklow_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",Energy8eV,binat8eV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat8eV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange]));
      vecEsum_peaklow[qvwin][barange] = new TCanvas(Form("cvecEsum_peaklow_%d_bpd_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",binsperdec[qvwin],Energy4eV,binat4eV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat4eV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange]),Form("cvecEsumlow_peaklow_%g_eV_bin_%d_%g_%g_eV_binwidth_%g_%g_eV_Ba_range",Energy4eV,binat4eV,hist3D_primEsumshape->GetXaxis()->GetBinLowEdge(binat4eV),hist3D_primEsumshape->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange]));     
    
      //cout << "&&&&& canvas num = " << qvwin << ", Esum peak/shape check at " << Energy400keV  << " eV, bin num = " << binat400keV << ", canvas name = " << vecEsum_peak[qvwin][barange]->GetName()<< endl; 
    }
  }
  
  c10000->cd();
  c10000->cd();

  //make 1D of 1D projections of unclean, clean and Pb
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){

	//unclean
	hprim3D_uncleanEsum = (TH3D*)hist3D_primary->Clone(Form("hprim_rawEsum_%d",qvwin));
	hprim3D_uncleanEsum->RebinX(vrebinfactor[qvwin]);                           //rebin raw hist
	TAxis *Enaxisss = hprim3D_uncleanEsum->GetXaxis();
	Int_t binat400keV = Enaxisss->FindBin(Energy400keV);
	Int_t binat39eV = Enaxisss->FindBin(Energy39eV);
	Int_t binat8eV = Enaxisss->FindBin(Energy8eV);
	Int_t binat4eV = Enaxisss->FindBin(Energy4eV);      
	hprim3D_uncleanEsum->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_uncleanEsum = (TH2D*)hprim3D_uncleanEsum->Project3D(Form("yx_%d_rawEsum",qvwin));
	hprim1D_uncleanEsum = hprim2D_uncleanEsum->ProjectionY(Form("hprim_raw1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy400keV,binat400keV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat400keV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat400keV,binat400keV);	
	vhprim_uncleanEsum[qvwin][barange][vmult] = hprim1D_uncleanEsum;                   //high
	hprim1D_uncleanEsummid = hprim2D_uncleanEsum->ProjectionY(Form("hprim_raw1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy39eV,binat39eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat39eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat39eV,binat39eV);
	vhprim_uncleanEsummid[qvwin][barange][vmult] = hprim1D_uncleanEsummid;             //mid
	hprim1D_uncleanEsumhighlow = hprim2D_uncleanEsum->ProjectionY(Form("hprim_raw1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy8eV,binat8eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat8eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat8eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat8eV,binat8eV);
	vhprim_uncleanEsumhighlow[qvwin][barange][vmult] = hprim1D_uncleanEsumhighlow;    //highlow
	hprim1D_uncleanEsumlow =  hprim2D_uncleanEsum->ProjectionY(Form("hprim_raw1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy4eV,binat4eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat4eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat4eV,binat4eV);
	vhprim_uncleanEsumlow[qvwin][barange][vmult] = hprim1D_uncleanEsumlow;            //low
      
	//Cd subtracted
	hprim3D_CdsubEsum = (TH3D*)hprimary_sub->Clone(Form("hprim_CdsubEsum_%d",qvwin));
	hprim3D_CdsubEsum->GetZaxis()->SetRangeUser(0.0,20.0);
	hprim3D_CdsubEsum->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_CdsubEsum->GetYaxis()->SetRangeUser(0.0,20.0);
	hprim3D_CdsubEsum->RebinX(vrebinfactor[qvwin]); 
	hprim3D_CdsubEsum->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_CdsubEsum = (TH2D*)hprim3D_CdsubEsum->Project3D(Form("yx_%d_CdsubEsum",qvwin));
	hprim1D_CdsubEsum = hprim2D_CdsubEsum->ProjectionY(Form("hprim_Cdsub1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy400keV,binat400keV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat400keV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat400keV,binat400keV);
	vhprim_CdsubEsum[qvwin][barange][vmult] = hprim1D_CdsubEsum;                     //high
	hprim1D_CdsubEsummid = hprim2D_CdsubEsum->ProjectionY(Form("hprim_Cdsub1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy39eV,binat39eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat39eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat39eV,binat39eV);
	vhprim_CdsubEsummid[qvwin][barange][vmult] = hprim1D_CdsubEsummid;               //mid
	hprim1D_CdsubEsumhighlow = hprim2D_CdsubEsum->ProjectionY(Form("hprim_Cdsub1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy8eV,binat8eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat8eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat8eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat8eV,binat8eV);
	vhprim_CdsubEsumhighlow[qvwin][barange][vmult] = hprim1D_CdsubEsumhighlow;      //highlow
	hprim1D_CdsubEsumlow = hprim2D_CdsubEsum->ProjectionY(Form("hprim_Cdsub1DEsum_%d_bpd_%g_eV_[Bin_%d]_%g < E_{n} < %g_eV_binwidth_%g_%g_MeV_%d_%d_mult",binsperdec[qvwin],Energy4eV,binat4eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat4eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat4eV,binat4eV);
	vhprim_CdsubEsumlow[qvwin][barange][vmult] = hprim1D_CdsubEsumlow;              //low
      
	//clean
	hprim3D_cleanEsum = (TH3D*)vprimary_histsbbb[barange]->Clone(Form("hprim_cleanEsum_%d",qvwin));
	hprim3D_cleanEsum->GetZaxis()->SetRangeUser(0.0,20.0);
	hprim3D_cleanEsum->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_cleanEsum->RebinX(vrebinfactor[qvwin]);                              //rebin clean hist
	hprim3D_cleanEsum->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_cleanEsum = (TH2D*)hprim3D_cleanEsum->Project3D(Form("yx_%d_cleanEsum",qvwin));
	hprim1D_cleanEsum = hprim2D_cleanEsum->ProjectionY(Form("hprim_clean1DEsum_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy400keV,binat400keV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat400keV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat400keV,binat400keV);
	vhprim_cleanEsum[qvwin][barange][vmult] = hprim1D_cleanEsum;                //high     
	hprim1D_cleanEsummid = hprim2D_cleanEsum->ProjectionY(Form("hprim_clean1DEsum_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy39eV,binat39eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat39eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat39eV,binat39eV);
	vhprim_cleanEsummid[qvwin][barange][vmult] = hprim1D_cleanEsummid;         //mid
	hprim1D_cleanEsumhighlow = hprim2D_cleanEsum->ProjectionY(Form("hprim_clean1DEsum_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy8eV,binat8eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat8eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat8eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat8eV,binat8eV);
	vhprim_cleanEsumhighlow[qvwin][barange][vmult] = hprim1D_cleanEsumhighlow; //highlow
	hprim1D_cleanEsumlow = hprim2D_cleanEsum->ProjectionY(Form("hprim_clean1DEsum_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy4eV,binat4eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat4eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat4eV,binat4eV);
	vhprim_cleanEsumlow[qvwin][barange][vmult] = hprim1D_cleanEsumlow;        //low

	//scatter unscaled
	hsecondaryPb3Dunscaled = (TH3D*)hsecondary_Pb208_Au->Clone(Form("hsecPb_unscaledEsum_%d",qvwin));
	hsecondaryPb3Dunscaled->GetZaxis()->SetRangeUser(0.0,20.0);
	hsecondaryPb3Dunscaled->GetXaxis()->SetRangeUser(0.005,5e6);
	hsecondaryPb3Dunscaled->RebinX(vrebinfactor[qvwin]);
	hsecondaryPb3Dunscaled->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hsecondaryPb2Dunscaled = (TH2D*)hsecondaryPb3Dunscaled->Project3D(Form("yx_%d_PbunscaledEsum",qvwin));
	hsecondaryPb1Dunscaled = hsecondaryPb2Dunscaled->ProjectionY(Form("hsecPb_Esumunscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy400keV,binat400keV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat400keV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat400keV,binat400keV);
	vhsecPb_Esumunscaled[qvwin][barange][vmult] = hsecondaryPb1Dunscaled;                  //high
	hsecondaryPb1Dunscaledmid = hsecondaryPb2Dunscaled->ProjectionY(Form("hsecPb_Esumunscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy39eV,binat39eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat39eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat39eV,binat39eV);
	vhsecPb_Esumunscaledmid[qvwin][barange][vmult] = hsecondaryPb1Dunscaledmid;           //mid
	hsecondaryPb1Dunscaledhighlow = hsecondaryPb2Dunscaled->ProjectionY(Form("hsecPb_Esumunscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy8eV,binat8eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat8eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat8eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat8eV,binat8eV);
	vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult] = hsecondaryPb1Dunscaledhighlow;    //highlow
	hsecondaryPb1Dunscaledlow = hsecondaryPb2Dunscaled->ProjectionY(Form("hsecPb_Esumunscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy4eV,binat4eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat4eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat4eV,binat4eV);
	vhsecPb_Esumunscaledlow[qvwin][barange][vmult] = hsecondaryPb1Dunscaledlow;            //low
  
	//scatter scaled
	hsecondaryPb3D = (TH3D*)vsecondary_histsbbb[barange]->Clone(Form("hsecPb_scaledEsum_%d",qvwin));
	hsecondaryPb3D->GetZaxis()->SetRangeUser(0.0,20.0);
	hsecondaryPb3D->GetXaxis()->SetRangeUser(0.005,5e6);
	hsecondaryPb3D->RebinX(vrebinfactor[qvwin]);                               //rebin scatter/Pb data 
	hsecondaryPb3D->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hsecondaryPb2D = (TH2D*)hsecondaryPb3D->Project3D(Form("yx_%d_PbscaledEsum",qvwin));
	hsecondaryPb1D = hsecondaryPb2D->ProjectionY(Form("hsecPb_Esumscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy400keV,binat400keV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat400keV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat400keV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat400keV,binat400keV);
	vhsecPb_Esumscaled[qvwin][barange][vmult] = hsecondaryPb1D;               //high
	hsecondaryPb1Dmid = hsecondaryPb2D->ProjectionY(Form("hsecPb_Esumscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy39eV,binat39eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat39eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat39eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat39eV,binat39eV);
	vhsecPb_Esumscaledmid[qvwin][barange][vmult] = hsecondaryPb1Dmid;        //mid
	hsecondaryPb1Dhighlow =  hsecondaryPb2D->ProjectionY(Form("hsecPb_Esumscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy8eV,binat8eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat8eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat8eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat8eV,binat8eV);
	vhsecPb_Esumscaledhighlow[qvwin][barange][vmult] = hsecondaryPb1Dhighlow;  //highlow
	hsecondaryPb1Dlow = hsecondaryPb2D->ProjectionY(Form("hsecPb_Esumscaled_%g_[Bin_%d]_%g < E_{n} < %g_eV_%g_%g_MeV_%d_%d_mult",Energy4eV,binat4eV,hprim3D_uncleanEsum->GetXaxis()->GetBinLowEdge(binat4eV),hprim3D_uncleanEsum->GetXaxis()->GetBinUpEdge(binat4eV),ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),binat4eV,binat4eV);
	vhsecPb_Esumscaledlow[qvwin][barange][vmult] = hsecondaryPb1Dlow;         //low      
      }
    }
  }

  c10000->cd();
  c10000->cd();

  //draw hists
  auto legend8 = new TLegend(0.1,0.7,0.28,0.9);//(0.1,0.7,0.48,0.9)
  //legend8->SetHeader("The Legend Title","C"); // option "C" allows to center the header
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peak[qvwin][barange]->cd();
      gPad->SetLogy();
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	//if(vmultlow[vmult] = 3 && vmulthigh[vmult] > 6){
	if(vmulthigh[vmult] > 6){
	  //vhprim_uncleanEsum[qvwin][barange][vmult]->GetXaxis()->SetRangeUser(2,13);
	  vhprim_uncleanEsum[qvwin][barange][vmult]->SetLineColor(kBlack);
	  vhprim_uncleanEsum[qvwin][barange][vmult]->SetLineWidth(2);	
	  vhprim_CdsubEsum[qvwin][barange][vmult]->SetLineColor(kBlue);
	  vhprim_CdsubEsum[qvwin][barange][vmult]->SetLineWidth(2);
	  vhprim_cleanEsum[qvwin][barange][vmult]->SetLineColor(kCyan);
	  vhprim_cleanEsum[qvwin][barange][vmult]->SetLineWidth(2);
	  vhsecPb_Esumscaled[qvwin][barange][vmult]->SetLineColor(kViolet);
	  vhsecPb_Esumscaled[qvwin][barange][vmult]->SetLineWidth(2);
	  vhsecPb_Esumunscaled[qvwin][barange][vmult]->SetLineColor(kGreen);
	  vhsecPb_Esumunscaled[qvwin][barange][vmult]->SetLineWidth(2);
	
	  //vhsecPb_Esumscaled[qvwin][barange][vmult]->Draw("hist");
	  vhprim_uncleanEsum[qvwin][barange][vmult]->Draw("hist");
	  vhprim_CdsubEsum[qvwin][barange][vmult]->Draw("hist same");
	  vhprim_cleanEsum[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumunscaled[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumscaled[qvwin][barange][vmult]->Draw("hist same");	
	  if(qvwin == 0 && barange == 0){
	    legend8->AddEntry(vhprim_uncleanEsum[qvwin][barange][vmult],"hprim_raw","l");
	    legend8->AddEntry(vhprim_CdsubEsum[qvwin][barange][vmult],"hprim_Cdsub","l");
	    legend8->AddEntry(vhprim_cleanEsum[qvwin][barange][vmult],"hprim_clean","l");
	    legend8->AddEntry(vhsecPb_Esumunscaled[qvwin][barange][vmult],"hsec_unscaled","l");
	    legend8->AddEntry(vhsecPb_Esumscaled[qvwin][barange][vmult],"hsec_scaled","l");
	  }
	  legend8->Draw();
	}
      }
    }
  }

  c10000->cd();
  c10000->cd();

  //draw hists
  auto legend9 = new TLegend(0.1,0.7,0.28,0.9);//(0.1,0.7,0.48,0.9)
  //legend9->SetHeader("The Legend Title","C");
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peaklow[qvwin][barange]->cd();
      gPad->SetLogy();
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	//if(vmultlow[vmult] = 3 && vmulthigh[vmult] > 6){
	if(vmulthigh[vmult] > 6){
	  //vhprim_uncleanEsumlow[qvwin][barange][vmult]->GetXaxis()->SetRangeUser(2,13);
	  vhprim_uncleanEsumlow[qvwin][barange][vmult]->SetLineColor(kBlack);
	  vhprim_uncleanEsumlow[qvwin][barange][vmult]->SetLineWidth(2);	
	  vhprim_CdsubEsumlow[qvwin][barange][vmult]->SetLineColor(kBlue);
	  vhprim_CdsubEsumlow[qvwin][barange][vmult]->SetLineWidth(2);
	  vhprim_cleanEsumlow[qvwin][barange][vmult]->SetLineColor(kCyan);
	  vhprim_cleanEsumlow[qvwin][barange][vmult]->SetLineWidth(2);	
	  vhsecPb_Esumunscaledlow[qvwin][barange][vmult]->SetLineColor(kGreen);
	  vhsecPb_Esumunscaledlow[qvwin][barange][vmult]->SetLineWidth(2);
	  vhsecPb_Esumscaledlow[qvwin][barange][vmult]->SetLineColor(kViolet);
	  vhsecPb_Esumscaledlow[qvwin][barange][vmult]->SetLineWidth(2);
	
	  //vhsecPb_Esumscaledlow[qvwin][barange][vmult]->Draw("hist");
	  vhprim_uncleanEsumlow[qvwin][barange][vmult]->Draw("hist");
	  vhprim_CdsubEsumlow[qvwin][barange][vmult]->Draw("hist same");
	  vhprim_cleanEsumlow[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumunscaledlow[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumscaledlow[qvwin][barange][vmult]->Draw("hist same");
	  if(qvwin == 0 && barange == 0){
	    legend9->AddEntry(vhprim_uncleanEsumlow[qvwin][barange][vmult],"hprim_raw","l");
	    legend9->AddEntry(vhprim_CdsubEsumlow[qvwin][barange][vmult],"hprim_Cdsub","l");
	    legend9->AddEntry(vhprim_cleanEsumlow[qvwin][barange][vmult],"hprim_clean","l");
	    legend9->AddEntry(vhsecPb_Esumunscaledlow[qvwin][barange][vmult],"hsec_unscaled","l");
	    legend9->AddEntry(vhsecPb_Esumscaledlow[qvwin][barange][vmult],"hsec_scaled","l");
	  }
	  legend9->Draw();
	}
      }
    }
  }
  c10000->cd();
  c10000->cd();

  //draw hists
  auto legend10 = new TLegend(0.1,0.7,0.28,0.9);//(0.1,0.7,0.48,0.9)
  //legend10->SetHeader("The Legend Title","C");
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peakhighlow[qvwin][barange]->cd();
      gPad->SetLogy();
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(vmulthigh[vmult] > 6){

	  //vhprim_uncleanEsumhighlow[qvwin][barange][vmult]->GetXaxis()->SetRangeUser(2,13);
	  vhprim_uncleanEsumhighlow[qvwin][barange][vmult]->SetLineColor(kBlack);
	  vhprim_uncleanEsumhighlow[qvwin][barange][vmult]->SetLineWidth(2);
	  vhprim_CdsubEsumhighlow[qvwin][barange][vmult]->SetLineColor(kBlue);
	  vhprim_CdsubEsumhighlow[qvwin][barange][vmult]->SetLineWidth(2);	
	  vhprim_cleanEsumhighlow[qvwin][barange][vmult]->SetLineColor(kCyan);
	  vhprim_cleanEsumhighlow[qvwin][barange][vmult]->SetLineWidth(2);
	  vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult]->SetLineColor(kGreen);
	  vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult]->SetLineWidth(2);	
	  vhsecPb_Esumscaledhighlow[qvwin][barange][vmult]->SetLineColor(kViolet);
	  vhsecPb_Esumscaledhighlow[qvwin][barange][vmult]->SetLineWidth(2);
	
	  //vhsecPb_Esumscaledhighlow[qvwin][barange][vmult]->Draw("hist");
	  vhprim_uncleanEsumhighlow[qvwin][barange][vmult]->Draw("hist");
	  vhprim_CdsubEsumhighlow[qvwin][barange][vmult]->Draw("hist same");
	  vhprim_cleanEsumhighlow[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumscaledhighlow[qvwin][barange][vmult]->Draw("hist same");
	  if(qvwin == 0 && barange == 0){
	    legend10->AddEntry(vhprim_uncleanEsumhighlow[qvwin][barange][vmult],"hprim_raw","l");
	    legend10->AddEntry(vhprim_CdsubEsumhighlow[qvwin][barange][vmult],"hprim_Cdsub","l");
	    legend10->AddEntry(vhprim_cleanEsumhighlow[qvwin][barange][vmult],"hprim_clean","l");
	    legend10->AddEntry(vhsecPb_Esumunscaledhighlow[qvwin][barange][vmult],"hsec_unscaled","l");
	    legend10->AddEntry(vhsecPb_Esumscaledhighlow[qvwin][barange][vmult],"hsec_scaled","l");
	  }
	  legend10->Draw();
	}
      }
    }
  }

  c10000->cd();
  c10000->cd();

  //draw hists
  auto legend11 = new TLegend(0.1,0.7,0.28,0.9);//(0.1,0.7,0.48,0.9)
  //legend11->SetHeader("The Legend Title","C");
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peakhighmid[qvwin][barange]->cd();
      gPad->SetLogy();
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	if(vmulthigh[vmult] > 6){

	  //vhprim_uncleanEsummid[qvwin][barange][vmult]->GetXaxis()->SetRangeUser(2,13);
	  vhprim_uncleanEsummid[qvwin][barange][vmult]->SetLineColor(kBlack);
	  vhprim_uncleanEsummid[qvwin][barange][vmult]->SetLineWidth(2);
	  vhprim_CdsubEsummid[qvwin][barange][vmult]->SetLineColor(kBlue);
	  vhprim_CdsubEsummid[qvwin][barange][vmult]->SetLineWidth(2);
	  vhprim_cleanEsummid[qvwin][barange][vmult]->SetLineColor(kCyan);
	  vhprim_cleanEsummid[qvwin][barange][vmult]->SetLineWidth(2);
	  vhsecPb_Esumunscaledmid[qvwin][barange][vmult]->SetLineColor(kGreen);
	  vhsecPb_Esumunscaledmid[qvwin][barange][vmult]->SetLineWidth(2);
	  vhsecPb_Esumscaledmid[qvwin][barange][vmult]->SetLineColor(kViolet);
	  vhsecPb_Esumscaledmid[qvwin][barange][vmult]->SetLineWidth(2);

	  //vhsecPb_Esumscaledmid[qvwin][barange][vmult]->Draw("hist");
	  vhprim_uncleanEsummid[qvwin][barange][vmult]->Draw("hist");
	  vhprim_CdsubEsummid[qvwin][barange][vmult]->Draw("hist same");
	  vhprim_cleanEsummid[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumunscaledmid[qvwin][barange][vmult]->Draw("hist same");
	  vhsecPb_Esumscaledmid[qvwin][barange][vmult]->Draw("hist same");
	  if(qvwin == 0 && barange == 0){
	    legend11->AddEntry(vhprim_uncleanEsummid[qvwin][barange][vmult],"hprim_raw","l");
	    legend11->AddEntry(vhprim_CdsubEsummid[qvwin][barange][vmult],"hprim_Cdsub","l");
	    legend11->AddEntry(vhprim_cleanEsummid[qvwin][barange][vmult],"hprim_clean","l");
	    legend11->AddEntry(vhsecPb_Esumunscaledmid[qvwin][barange][vmult],"hsec_unscaled","l");
	    legend11->AddEntry(vhsecPb_Esumscaledmid[qvwin][barange][vmult],"hsec_scaled","l");
	  }
	  legend11->Draw();
	}
      }
    }
  }

  c10000->cd();
  c10000->cd();

  //rebinned diagnostics 
  TH1D *hprimraw_sum_rebinned,*hprimcdsub_sum_rebinned,*hprimclean_bbb_rebinned;
  hprimraw_sum_rebinned = (TH1D*)hprimary_rebinned->Project3D("x");
  hprimraw_sum_rebinned->SetName("hprimraw_sum_rebinned");
  hprimcdsub_sum_rebinned = (TH1D*)hprimary_rebinned->Project3D("x");
  hprimcdsub_sum_rebinned->SetName("hprimcdsub_sum_rebinned");
  hprimclean_bbb_rebinned = (TH1D*)hprimary_rebinned->Project3D("x");
  hprimclean_bbb_rebinned->SetName("hprimclean_bbb_rebinned");

  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	hprim3D_unclean = (TH3D*)hprimary_rebinned->Clone(Form("hprim_raw_rebinned_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_unclean->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_unclean = (TH2D*)hprim3D_unclean->Project3D(Form("yx_%d_%d_%d_raw_rebinned",qvwin,barange,vmult));
	/*hprim1D_unclean = hprim2D_unclean->ProjectionX(Form("hprim_raw1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Cd114lowbin[qvwin],Cd114highbin[qvwin]);
	  vhprim_unclean_rebinned[qvwin][barange][vmult] = hprim1D_unclean;*/

	hprim3D_Cdsub = (TH3D*)hprimary_sub_rebinned->Clone(Form("hprim_Cdsub_rebinned_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_Cdsub->GetZaxis()->SetRangeUser(0.0,20.0);            //this line and the next ensures that the sub 3D shows all mults and En before projections
	hprim3D_Cdsub->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_Cdsub->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_Cdsub = (TH2D*)hprim3D_Cdsub->Project3D(Form("yx_%d_%d_%d_Cdsub_rebinned",qvwin,barange,vmult));
	/*hprim1D_Cdsub = hprim2D_Cdsub->ProjectionX(Form("hprim_Cdsub1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Cd114lowbin[qvwin],Cd114highbin[qvwin]);
	vhprim_Cdsub_rebinned[qvwin][barange][vmult] = hprim1D_Cdsub;*/

	hprim3D_clean = (TH3D*)vprimary_histsbbb_rebinned[barange]->Clone(Form("hprim_clean_rebinned_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim3D_clean->GetZaxis()->SetRangeUser(0.0,20.0);
	hprim3D_clean->GetXaxis()->SetRangeUser(0.005,5e6);
	hprim3D_clean->GetZaxis()->SetRangeUser(vmultlow[vmult],vmulthigh[vmult]);
	hprim2D_clean = (TH2D*)hprim3D_clean->Project3D(Form("yx_%d_%d_%d_clean",qvwin,barange,vmult));	
	hprimraw_sum_rebinned->Reset();hprimcdsub_sum_rebinned->Reset();hprimclean_bbb_rebinned->Reset();
	/*hprim1D_clean = hprim2D_clean->ProjectionX(Form("hprim_clean1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Cd114lowbin[qvwin],Cd114highbin[qvwin]);
	vhprim_clean_rebinned[qvwin][barange][vmult] = hprim1D_clean;  
	vhprim_yield_rebinned[qvwin][barange][vmult] = hprim1D_clean;   //to be passed to main for cross section calculations*/

	for(Int_t i = 0; i < hprimraw_sum_rebinned->GetNbinsX(); i++){
	  TAxis *EsumAxisnew = hprim2D_unclean->GetYaxis();
	  TAxis *EnAxisnew = hprim2D_unclean->GetXaxis();
	  Double_t bincentvalraw = hprim2D_unclean->GetXaxis()->GetBinCenter(i);
	  bincentvalraw = bincentvalraw/1e6;
	  Double_t totalbincontraw = 0.;	
	  Double_t totalbinconterrorraw = 0.;
	  Double_t totalbincontCdsub = 0.;	
	  Double_t totalbinconterrorCdsub = 0.;
	  Double_t totalbincontclean = 0.;	
	  Double_t totalbinconterrorclean = 0.;
	  Int_t esumwinlow = EsumAxisnew->FindBin((Cd114_low[qvwin]+bincentvalraw));
	  Int_t esumwinhigh = EsumAxisnew->FindBin((Cd114_high[qvwin]+bincentvalraw));

	  /*if(i%10 == 0){
	    cout << "******bincentvalraw (rebinned) = " << i  << ",  " << bincentvalraw*1e6  << " , " << bincentvalraw << ", binlowedge = " << EnAxisnew->GetBinLowEdge(i) << ", binupedge = " << EnAxisnew->GetBinUpEdge(i)  << ", qv low = " << EsumAxisnew->FindBin(Cd114_low[qvwin]) << ", qv high = " << EsumAxisnew->FindBin(Cd114_high[qvwin]) << ", qv + en low = " << esumwinlow << ", qv + en high = " << esumwinhigh <<  endl;
	  }*/
	  
	  for(Int_t j = esumwinlow; j <= esumwinhigh; j++ ){
	    totalbincontraw = totalbincontraw + hprim2D_unclean->GetBinContent(i,j);	
	    totalbinconterrorraw = totalbinconterrorraw + hprim2D_unclean->GetBinError(i,j);
	    
	    totalbincontCdsub = totalbincontCdsub + hprim2D_Cdsub->GetBinContent(i,j);
	    totalbinconterrorCdsub = totalbinconterrorCdsub + hprim2D_Cdsub->GetBinError(i,j);

	    totalbincontclean = totalbincontclean + hprim2D_clean->GetBinContent(i,j);
	    totalbinconterrorclean = totalbinconterrorclean + hprim2D_clean->GetBinError(i,j);
	  }
	  hprimraw_sum_rebinned->SetBinContent(i,totalbincontraw);
	  hprimraw_sum_rebinned->SetBinError(i,totalbinconterrorraw);

	  hprimcdsub_sum_rebinned->SetBinContent(i,totalbincontCdsub);
	  hprimcdsub_sum_rebinned->SetBinError(i,totalbinconterrorCdsub);

	  hprimclean_bbb_rebinned->SetBinContent(i,totalbincontclean);
	  hprimclean_bbb_rebinned->SetBinError(i,totalbinconterrorclean);	  
	}
	//unclean
	hprim1D_unclean = (TH1D*)hprimraw_sum_rebinned->Clone(Form("hprimraww_rebinned_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_unclean->SetNameTitle(Form("hprim_raw1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_raw1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_uncleanclone = (TH1D*)hprimraw_sum_rebinned->Clone(Form("hprimrawwclone_rebinned_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_uncleanclone->SetNameTitle(Form("hprim_raw1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_raw1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));	
	vhprim_unclean_rebinned[qvwin][barange][vmult] = hprim1D_unclean;
	vhprim_unclean_rebinnedclone[qvwin][barange][vmult] = hprim1D_uncleanclone;

	//Cdsub
	hprim1D_Cdsub = (TH1D*)hprimcdsub_sum_rebinned->Clone(Form("hprimCdsubb_rebinned_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_Cdsub->SetNameTitle(Form("hprim_Cdsub1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_Cdsub1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_Cdsubclone = (TH1D*)hprimcdsub_sum_rebinned->Clone(Form("hprimCdsubbclone_rebinned_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_Cdsubclone->SetNameTitle(Form("hprim_Cdsub1D_rebinnedclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_Cdsub1D_rebinnedclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_Cdsub_rebinned[qvwin][barange][vmult] = hprim1D_Cdsub;
	vhprim_Cdsub_rebinnedclone[qvwin][barange][vmult] = hprim1D_Cdsubclone;
	
	//clean
	hprim1D_clean = (TH1D*)hprimclean_bbb_rebinned->Clone(Form("hprim1D_cleann_rebinned_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_clean->SetNameTitle(Form("hprim_clean1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_clean1D_rebinned_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	hprim1D_cleanclone = (TH1D*)hprimclean_bbb_rebinned->Clone(Form("hprim1D_cleannclone_rebinned_%d_%d_%d",qvwin,barange,vmult));
	hprim1D_cleanclone->SetNameTitle(Form("hprim_clean1D_rebinnedclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1),Form("hprim_clean1D_rebinnedclone_%g_%g_MeV_q_val_%g_%g_MeV_Ba_range_%d_%d_mult",Cd114_low[qvwin],Cd114_high[qvwin],ba_low[barange],ba_high[barange],vmultlow[vmult]-1,vmulthigh[vmult]-1));
	vhprim_clean_rebinned[qvwin][barange][vmult] = hprim1D_clean;
	vhprim_clean_rebinnedclone[qvwin][barange][vmult] = hprim1D_cleanclone;
	vhprim_yield_rebinned[qvwin][barange][vmult] = hprim1D_clean;
      }
    }
  }

  //choose temporal yield and compare to secondary to see how subtraction did
  cout << "names of ribinned histograms for identification ..." << endl;
  //get name of clean primaries
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	cout << qvwin << "," << barange << "," << vmult << ", name of prim hist = " << vhprim_clean_rebinned[qvwin][barange][vmult]->GetName() << endl;
      }
    }
  }
   
  //yield rebinned
  TCanvas *htemp_yield_rebinned = new TCanvas("htemp_yield_rebinned","htemp_yield_rebinned");
  htemp_yield_rebinned->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  vhprim_clean_rebinned[1][0][1]->Draw("hist");
  gPad->Update();

  c10000->cd();
  c10000->cd();



  




  
  //pass 3D Pb208 histogram to norm_Au; currently not being used
  Double_t kappacopy, kappacopy_uncertainty, numofatomsCd114, numofatomsCd114uncertainty;
  norm_Au(hsecondary_Pb208_Au, kappacopy, kappacopy_uncertainty, numofatomsCd114, numofatomsCd114uncertainty); 

  //pass to main from norm_au
  kappa = kappacopy;
  kappa_uncertainty = kappacopy_uncertainty;
  numofatoms_Cd114 = numofatomsCd114;
  numofatoms_Cd114uncertainty = numofatomsCd114uncertainty;

  //qvalue windows for primary
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    Cd114qvaluewinlow.push_back(Cd114_low[qvwin]);
    Cd114qvaluewinhigh.push_back(Cd114_high[qvwin]);
  }
  //Barium integration window for scatter subtraction
  for(Int_t barange = 0; barange < ba_low.size(); barange++){
    Bariumrangelow.push_back(ba_low[barange]);
    Bariumrangehigh.push_back(ba_high[barange]);
  }
  //multiplicity cuts
  for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
    Multcutlow.push_back(vmultlow[vmult]);
    Multcuthigh.push_back(vmulthigh[vmult]);
  }

  //if yield is good, make a copy clean vector to be passed to main
  //vhprim_yield, a 3D vector has been passed up
  histofrawprim1D = (TH1D*)hprimary->Project3D("x");
  histofrawprim1D->SetNameTitle("histofrawprim1D","histofrawprim1D");
  histofyield = (TH1D*)vhprim_clean[1][0][1]->Clone("histofyield");

  //vhprim_yield_rebinned, a 3D vector has been passed up
  histofrawprim1D_rebinned = (TH1D*)hprimary_rebinned->Project3D("x");
  histofrawprim1D_rebinned->SetNameTitle("histofrawprim1D_rebinned","histofrawprim1D_rebinned");
  histofyield_rebinned = (TH1D*)vhprim_clean_rebinned[1][0][1]->Clone("histofyield_rebinned");
 

  






  
  fileout->cd();  

  //before and after Cd-sub
  hprimary_beforesub->Write();
  hprimary_beforesub2D->Write();
  hprimary_afterCdsub->Write();
  hprimary_afterCdsub2D->Write();

  //sec 1Ds
  /*for(Int_t i = 0; i < vsecondaryhists.size(); i++){      
    vsecondaryhists[i]->Write();
    }*/

  /*/histogram of scale factors
  for(Int_t barange = 0; barange < ba_low.size(); barange++){
    vscalefactors[barange]->Write();
    TH2D *hscalefactor2D = (TH2D*)vscalefactors[barange]->Project3D(Form("zx_%d",barange));
    hscalefactor2D->SetNameTitle(Form("hscalefactor2D_%g_%g_all_mult",ba_low[barange],ba_high[barange]),Form("hscalefactor2D_%g_%g_all_mult",ba_low[barange],ba_high[barange]));
    hscalefactor2D->Write();
    TH2D *hscalefactor2Dnew = (TH2D*)vscalefactors[barange]->Project3D(Form("yx_%d",barange));
    hscalefactor2Dnew->SetNameTitle(Form("hscalefactor2D_%g_%g_scalef",ba_low[barange],ba_high[barange]),Form("hscalefactor2D_%g_%g_scalef",ba_low[barange],ba_high[barange]));
    hscalefactor2Dnew->Write();
  }

  //TGraph of scale factor vs mult for each esum range
  for(Int_t barange = 0; barange < ba_low.size(); barange++){
    for(Int_t binnum = 0; binnum < checkbins.size(); binnum++){
      vscalefactorsgraphs[barange][binnum]->Write();
    }
  }*/

  //raw, cd-sub and yield spectras
  hcprim_raw->Write();    //raw
  hcprim_Cdsub->Write();  //Cd-sub
  hcprim_clean->Write();  //yield

  //compare chosen yield unsub, Cd-sub
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecprim_comp[qvwin][barange]->Write();
    }
  }

  //compare chosen yield unsub, Cd-sub and sec
  hcprim_comp_clean_to_112->Write();
  hcprim_comp_clean_to_113->Write();
  hcprim_comp_clean_to_112_and_113->Write();
  htemp_yield->Write();

  //yield for the various q-value windows,Barium integration windows and mult cuts
  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	vhprim_cleanclone[qvwin][barange][vmult]->Write();
      }
    }
  }

  //yield/peak shape at specific En ranges
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){       
    for(int mult = 0; mult < hprimary_sub->GetNbinsZ(); mult++){ 
      for(Int_t Engate = 0; Engate < vEnlow.size(); Engate++){
	if(mult >= 2 && mult <= 7){
	  subdiagnostics[barange][mult][Engate]->Write();
	}
      }
    }
  }

  //yield/peak
  for(Int_t barange = 0; barange <  ba_low.size(); barange++){
    for(int mult = 0; mult < hprimary_sub->GetNbinsZ(); mult++){ 
      for(Int_t Engate = 0; Engate < vEnlow.size(); Engate++){
	if(mult >= 2 && mult <= 7){
	  yielddiagnostics[barange][mult][Engate]->Write();
	}
      }
    }
  }

  //yield/peak shape after rebinning for high En
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){   
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peak[qvwin][barange]->Write();
    }
  }      

  //yield/peak shape after rebinning for mid En
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){   
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peakhighmid[qvwin][barange]->Write();
    }
  }                                                        

  //yield/peak shape after rebinning for low En
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){   
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peakhighlow[qvwin][barange]->Write();
    }
  }

  //yield/peak shape after rebinning for low En
  for(Int_t qvwin = 0; qvwin < vrebinfactor.size(); qvwin++){   
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      vecEsum_peaklow[qvwin][barange]->Write();
    }
  }

  //rebinned histograms
  hprimary_rebinned->Write(); 
  hprimary_sub_rebinned->Write();
  histofrawprim1D_rebinned->Write();
  vhprim_clean_rebinned[1][0][1]->Write();
  htemp_yield_rebinned->Write();

  for(Int_t qvwin = 0; qvwin < Cd114_low.size(); qvwin++){
    for(Int_t barange = 0; barange < ba_low.size(); barange++){
      for(Int_t vmult = 0; vmult < vmultlow.size(); vmult++){
	vhprim_yield_rebinned[qvwin][barange][vmult]->Write();
	//vhprim_clean_rebinned[qvwin][barange][vmult]->Write();
      }
    }
  }


  fileout->Write();
}
