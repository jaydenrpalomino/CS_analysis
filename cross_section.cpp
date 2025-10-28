#include "cross_section.h"
#include <sstream>

using namespace std;

void cross_section(TH1D* &histofyield,vector<vector<vector<TH1D*>>> &vhprim_yield,TH1D* &histofrawprim1D,TH1D* &histofyield_rebinned,vector<vector<vector<TH1D*>>> &vhprim_yield_rebinned,TH1D* &histofrawprim1D_rebinned,TH1D* &NeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal,TGraphErrors* &tgNeutronFluxfinal,TH1D* &NeutronFlux_pereVfinal_rebinned,TH1D* &NeutronFluxfinal_rebinned,TGraphErrors* &transmissionfactor,TGraphErrors* &transmissionfactor_rebinned,Double_t &kappa,Double_t &kappa_uncertainty,Double_t &numofatoms_Cd114,Double_t &numofatoms_Cd114uncertainty,Double_t &efficiency,Double_t &effuncertaintylow, Double_t &effuncertaintyhigh,vector<Double_t> &Cd114qvaluewinlow,vector<Double_t> &Cd114qvaluewinhigh,vector<Double_t> &Bariumrangelow,vector<Double_t> &Bariumrangehigh,vector<Int_t> &Multcutlow, vector<Int_t> &Multcuthigh){


  //output file
  TFile *fileout = new TFile("/data/lansce/analysis/yields/crosssection.root","RECREATE");

  cout << endl << endl << "********************CROSS SECTION CALCULATION*************************" << endl << endl;

  //check cross section input variables
  cout << endl << "In cross section: kappa = " << kappa << ", kappa uncertainty = " << kappa_uncertainty << ", numofatoms_Cd114 = " << numofatoms_Cd114 << ", numofatoms_Cd114 uncertainty = " << numofatoms_Cd114uncertainty << ", efficiency = " << efficiency << ", efficiency_uncertainty low = " << effuncertaintylow << ", efficiency_uncertainty high = " << effuncertaintyhigh << endl << endl; 

  //qvalue windows for primary
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    cout << "Qvalue window: " << qvwin << " = " << Cd114qvaluewinlow[qvwin] << " - " << Cd114qvaluewinhigh[qvwin] << " MeV" <<  endl;
  }
  cout << endl;
  //Barium integration window for scatter subtraction
  for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
    cout << "Barium integration range: " << barange << " = " << Bariumrangelow[barange] << " - " << Bariumrangehigh[barange] << " MeV" << endl;
  }
  cout << endl;
  //multiplicity cuts
  for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
    cout << "Mutiplicity cut: " << vmult << " = " <<  (Multcutlow[vmult]-1) << "-" << (Multcuthigh[vmult]-1) << endl;
  }
  cout << endl;


  //init
  TCanvas *c100 = new TCanvas("CrossSection","CrossSection");
  TCanvas *c100a = new TCanvas("TGraph_CrossSection","TGraph_CrossSection");
  TCanvas *c100c = new TCanvas("CrossSection_rebinned_compared","CrossSection_rebinned_compared");
  TCanvas *c100d = new TCanvas("TGraph_CrossSection_rebinned","TGraph_CrossSection_rebinned");
  TCanvas *c100e = new TCanvas("TGraph_CrossSection_merged","TGraph_CrossSection_merged");
  TCanvas *c101 = new TCanvas("CrossSection_Multiple","CrossSection_Multiple"); 
  TCanvas *c102 = new TCanvas("endf_Cd114ng_broadened_combined","endf_Cd114ng_broadened_combined");
  TCanvas *c103 = new TCanvas("endf_Cd113ng");
  TCanvas *c104 = new TCanvas("endf_Cd112ng");
  TCanvas *c105 = new TCanvas("endf_Cd111ng");
  TCanvas *c106 = new TCanvas("endf_Cd110ng");
  TCanvas *c107 = new TCanvas("jendl5_Cd114ng_broadened","jendl5_Cd114ng_broadened");
  TCanvas *c108 = new TCanvas("Wisshak2002_Cd114ng","Wisshak2002_Cd114ng");
  
  TCanvas *c200 = new TCanvas("c200_comparing_Cd114_expt_and_Cd114_Evaluated_broadened","comparing_Cd114_expt_and_Cd114_Evaluated_broadened");
  TCanvas *c201 = new TCanvas("c201_comparing_Cd114_expt_multiple_and_Cd114_Evaluated","comparing_Cd114_expt_multiple_and_Cd114_Evaluated");
  TCanvas *c202 = new TCanvas("c202_comparing_Cd114_expt_and_JENDL5","comparing_Cd114_expt_and_JENDL5");
  TCanvas *c203 = new TCanvas("c203_comparing_Cd114_expt_and_Cd114_ENDF8_Ratio","comparing_Cd114_expt__Cd114_ng_ENDF8_broad__JENDL5_Cd114_ng__Ratio_Expt_to_JENDL5");
  TCanvas *c204 = new TCanvas("comparing_Cd114_expt_and_Wisshak2002_Cd114ng","comparing_Cd114_expt_and_Wisshak2002_Cd114ng");
  TCanvas *c205 = new TCanvas("comparing_Cd114_expt_rebinned_scaled_and_Wisshak2002_Cd114ng","comparing_Cd114_expt_rebinned_scaled_and_Wisshak2002_Cd114ng");
  
  TCanvas *c301 = new TCanvas("c301_comparing_Cd114_expt_and_Cd113_Evaluated","comparing_Cd114_expt_and_Cd113_Evaluated");
  TCanvas *c302 = new TCanvas("c302_comparing_Cd114_expt_and_Cd112_Evaluated","comparing_Cd114_expt_and_Cd112_Evaluated");
  TCanvas *c303 = new TCanvas("c303_comparing_Cd114_expt_and_Cd111_Evaluated","comparing_Cd114_expt_and_Cd111_Evaluated");
  TCanvas *c304 = new TCanvas("c304_comparing_Cd114_expt_and_Cd110_Evaluated","comparing_Cd114_expt_and_Cd110_Evaluated");
  TCanvas *c305 = new TCanvas("c305_comparing_Cd114_expt_and_All_Evaluated","comparing_Cd114_expt_and_All_Evaluated");
  TCanvas *c306 = new TCanvas("c306_comparing_rebinned_Cd114_ENDF8_JENDL5_Wisshak2002","comparing_rebinned_Cd114_ENDF8_JENDL5_Wisshak2002");
  
  TCanvas *c400 = new TCanvas("c400_comparing_Cd114_expt_scaled_and_JENDL5_Cd114_ng","comparing_Cd114_expt_scaled_and_JENDL5_Cd114_ng");
  TCanvas *c401 = new TCanvas("c401_comparing_Cd114_expt_jendl5_merged","comparing_Cd114_expt_jendl5_merged");
  TCanvas *c402 = new TCanvas("c402_comparing_Cd114_expt_scaled_and_ENDF8_Cd114_ng","comparing_Cd114_expt_scaled_and_ENDF8_Cd114_ng");
  TCanvas *c403 = new TCanvas("c403_comparing_Cd114_expt_endf5_merged","comparing_Cd114_expt_endf_merged");
  //TCanvas *c404 = new TCanvas("c404_comparing_Cd114_expt_and_JENDL5_Cd114_ng_and_scaled_JENDL5","comparing_Cd114_expt_and_JENDL5_Cd114_ng_and_scaled_JENDL5");

  TCanvas *c500 = new TCanvas("c500_comparing_MACS_Expt__Black_ENDF__Red_JENDL__Blue_KADoNiS__Green","comparing_MACS_Expt__Black_ENDF__Red_JENDL__Blue_KADoNiS__Green");

  TCanvas *c10000 = new TCanvas();

  TGraph *endf_Cd114ng = new TGraph();
  TGraph *endf_Cd114ng_clone = new TGraph();
  TGraph *endf_Cd113ng = new TGraph();
  TGraph *endf_Cd112ng = new TGraph();
  TGraph *endf_Cd111ng = new TGraph();
  TGraph *endf_Cd110ng = new TGraph();
  TGraph *jendl5_Cd114ng = new TGraph();
  TGraph *jendl5_Cd114ng_clone = new TGraph();
  TGraph *expt_to_jendl5_Cd114ng = new TGraph();
  TGraphErrors *Wisshak2002_Cd114ng = new TGraphErrors();
  TGraph *expt_and_JENDL5_Cd114ng = new TGraph();
  TGraph *expt_and_ENDF8_Cd114ng = new TGraph();
  TGraphErrors* tgcrosssection = new TGraphErrors();
  TGraphErrors* tgcrosssection_rebinned = new TGraphErrors();
  TGraphErrors* tgcrosssection_merged = new TGraphErrors();
  TGraphErrors* tgexptmacs = new TGraphErrors();
  TGraphErrors* tgendfmacs = new TGraphErrors();
  TGraphErrors* tgjendlmacs = new TGraphErrors();
  TGraphErrors* tgkadonismacs = new TGraphErrors();
  
  //initialize parameters
  ofstream output_file,output_file2,output_file3;
  Double_t bincent = 0.0, BMflux = 0.0, attenuationfactor = 0.0, inverseBMflux = 0.0, primaryyield = 0.0 , crosssection = 0.0;
  Double_t error_attenuationfactor = 0., error_BMflux = 0., error_primaryyield = 0., statuncer_crosssection = 0.;
  vector<Double_t> Cd114_ng_Energy, Cd114_ng_Count,Cd113_ng_Energy, Cd113_ng_Count,Cd112_ng_Energy, Cd112_ng_Count,Cd111_ng_Energy, Cd111_ng_Count,Cd110_ng_Energy, Cd110_ng_Count;
  vector<Double_t> Cd114_ng_Energybdnd, Cd114_ng_Countbdnd,Cd114_ng_Energy_combined,Cd114_ng_Count_combined;
  vector<Double_t> Cd114_ng_Energyjdl_broad,Cd114_ng_Countjdl_broad,Cd114_ng_Energyjdl,Cd114_ng_Countjdl,Cd114_ng_EnergyWiss,Cd114_ng_CountWiss,Cd114_ng_EnergyWissErr,Cd114_ng_CountWissErr;
  vector<Double_t> efficiencycuts = {0.340952,0.265561,0.235497}, efficiencycutserrorslow = {0.0110003,0.0108361,0.0107139}, efficiencycutserrorshigh = {0.0322634,0.0408046,0.0454947};//vector of efficiencies: errors are in (%)
  vector<Double_t> vbincenters,vcrosssections,vcrosssectionserror,vbincentersrebinned,vcrosssectionsrebinned,vcrosssectionserrorrebinned;
  string line,line2;
  
  //histograms
  //TH1D *hcrosssection,*hcrosssection_scaled_rebinned,*hcrosssection_clone,*hcrosssection_clone2,*histofyield_rebinned,*NeutronFluxfinal_rebinned,*hcrosssection_rebinned,*hcrosssection_rebinned_cal,*hcrosssection_edges;
  TH1D *hcrosssection,*hcrosssection_scaled_rebinned,*hcrosssection_clone,*hcrosssection_clone2,*hcrosssection_rebinned,*hcrosssection_edges,*hcrosssection_clone_integral; 
  
  //3d vector for cross section
  vector<vector<vector<TH1D*>>> vhcrosssection,vhcrosssectionclone;
  vhcrosssection.resize(vhprim_yield.size());  
  vhcrosssectionclone.resize(vhprim_yield.size());
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    vhcrosssection[qvwin].resize(Bariumrangelow.size());
    vhcrosssectionclone[qvwin].resize(Bariumrangelow.size());
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      vhcrosssection[qvwin][barange].resize(Multcutlow.size());
      vhcrosssectionclone[qvwin][barange].resize(Multcutlow.size());
    }
  }
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	vhcrosssection[qvwin][barange][vmult] = new TH1D();
	vhcrosssectionclone[qvwin][barange][vmult] = new TH1D();
      }
    }
  }

  //calculate cross section for one yield
  hcrosssection = (TH1D*)NeutronFlux_pereVfinal->Clone("hcrosssection");
  hcrosssection->Reset();
  hcrosssection->SetName("hcrosssection_200bpd");
  hcrosssection->SetTitle("cross section (200 bpd); Neutron Energy [eV]; Cross Section [b]");
  hcrosssection->GetXaxis()->CenterTitle(true);
  hcrosssection->GetYaxis()->CenterTitle(true);

  //cross section orig ==> 200 bpd
  for(Int_t i = 0; i < NeutronFluxfinal->GetNbinsX(); i++){
    bincent = NeutronFluxfinal->GetBinCenter(i);
    if(bincent>= 0.2 && bincent <= 1000000){   
      //get flux at BM pxn
      BMflux = NeutronFluxfinal->GetBinContent(i);
      inverseBMflux = 1/BMflux;
      //get yield
      primaryyield = histofyield->GetBinContent(i);
      //get attenuation factor
      attenuationfactor = transmissionfactor->Eval(bincent);
      //calculate cross section
      crosssection = (1/(efficiency * kappa * attenuationfactor)) * ((primaryyield * inverseBMflux)/numofatoms_Cd114); 
      //uncertainty
      error_attenuationfactor = transmissionfactor->GetErrorY(i);
      error_BMflux = NeutronFluxfinal->GetBinError(i);
      error_primaryyield = histofyield->GetBinError(i); 
      statuncer_crosssection=crosssection*sqrt(pow((error_primaryyield/primaryyield),2)+pow((error_BMflux/BMflux),2)+pow((error_attenuationfactor/attenuationfactor),2));
      //if(i <= 800){
      /*if(bincent <= 100.){
	//cout << "****" << i << ", yield = " << primaryyield << ", error = " << error_primaryyield << ", flux = " << BMflux << ", error = " << error_BMflux << ", transmission = " << attenuationfactor << ", error = " << error_attenuationfactor << ", CS = " << crosssection << " " << ", error = " << statuncer_crosssection << ", %error = " << (statuncer_crosssection/crosssection)*100 << "%" << endl;
	cout << "****" << i << ", yield = " << primaryyield << ", error = " << error_primaryyield << endl;
      }*/
      vbincenters.push_back(bincent);
      vcrosssections.push_back(crosssection);
      vcrosssectionserror.push_back(statuncer_crosssection);   
      if(crosssection >= 0.){
	hcrosssection->SetBinContent(i,crosssection);
	hcrosssection->SetBinError(i,statuncer_crosssection);
	/*if(i <= 800){
	  cout << "%%%%****" << i << ", En = " << bincent << ", CS = " << crosssection << ", error = " << statuncer_crosssection << endl;
	}*/
      } 
    }
  }
  c100->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");

  c10000->cd();

  Int_t countertgCS = 0;
  for(Int_t i = 0; i < vbincenters.size(); i++){
    if(vcrosssections[i] > 0.){
      tgcrosssection->SetPoint(countertgCS,vbincenters.at(i),vcrosssections.at(i));
      tgcrosssection->SetPointError(countertgCS,0,vcrosssectionserror.at(i));
      countertgCS++;
    }
  } 
  c100a->cd();
  tgcrosssection->SetMarkerStyle(21);
  tgcrosssection->SetMarkerSize(0.5);
  gPad->SetLogx();
  gPad->SetLogy();
  tgcrosssection->Draw("AP");
  //tgcrosssection->GetHistogram()->SetMaximum(3000.);
  //tgcrosssection->GetHistogram()->SetMinimum(0.0001);

  c10000->cd();

  //cross section ribinned ==> 10 bpd
  hcrosssection_rebinned = (TH1D*)NeutronFlux_pereVfinal_rebinned->Clone("hcrosssection_rebinned");
  hcrosssection_rebinned->Reset();
  hcrosssection_rebinned->SetName("hcrosssection_rebinned_10bpd");
  hcrosssection_rebinned->SetTitle("cross section (10 bpd); Neutron Energy [eV]; Cross Section [b]");
  hcrosssection_rebinned->GetXaxis()->CenterTitle(true);
  hcrosssection_rebinned->GetYaxis()->CenterTitle(true);

  for(Int_t i = 0; i < NeutronFluxfinal_rebinned->GetNbinsX(); i++){
    bincent = NeutronFluxfinal_rebinned->GetBinCenter(i);
    if(bincent>= 0.2 && bincent <= 1000000.){
      //get flux at BM pxn
      BMflux = NeutronFluxfinal_rebinned->GetBinContent(i);
      inverseBMflux = 1/BMflux;
      //get yield
      primaryyield = histofyield_rebinned->GetBinContent(i);
      //get attenuation factor
      attenuationfactor = transmissionfactor_rebinned->Eval(bincent);
      //calculate cross section
      crosssection = (1/(efficiency * kappa * attenuationfactor)) * ((primaryyield * inverseBMflux)/numofatoms_Cd114);
      //uncertainty
      error_attenuationfactor = transmissionfactor_rebinned->GetErrorY(i);
      error_BMflux = NeutronFluxfinal_rebinned->GetBinError(i);
      error_primaryyield = histofyield_rebinned->GetBinError(i); 
      statuncer_crosssection=sqrt(pow((error_primaryyield/primaryyield),2)+pow((error_BMflux/BMflux),2)+pow((error_attenuationfactor/attenuationfactor),2))*crosssection; 
      //cout << "****" << i << ", yield = " << primaryyield << ", error = " << error_primaryyield << ", flux = " << BMflux << ", error = " << error_BMflux << ", transmission = " << attenuationfactor << ", error = " << error_attenuationfactor << ", CS = " << crosssection << " " << ", error = " << statuncer_crosssection << endl; 

      vbincentersrebinned.push_back(bincent);
      vcrosssectionsrebinned.push_back(crosssection);
      vcrosssectionserrorrebinned.push_back(statuncer_crosssection);  
      if(crosssection >= 0.){
	hcrosssection_rebinned->SetBinContent(i,crosssection);
	hcrosssection_rebinned->SetBinError(i,statuncer_crosssection);	   
      } 
    }
  }
  hcrosssection_rebinned->SetLineColor(kRed);
  c100c->cd();
  gPad->SetLogx();
  gPad->SetLogy();  
  hcrosssection_rebinned->Draw("hist");
 
  c10000->cd();
  c10000->cd();

  //check input rebinned cross section
  TCanvas *c100cc = new TCanvas("hcrosssection_rebinned_check","hcrosssection_rebinned_check");
  TFile *input_rebinnedfiles = new TFile("/data/lansce/analysis/yields/crosssection_En_10bpd_new.root");
  TH1D *hcrosssection_rebinned_check = (TH1D*)input_rebinnedfiles->Get("hcrosssection");
  hcrosssection_rebinned_check->SetName("hcrosssection_rebinned_10bpd");
  hcrosssection_rebinned_check->SetTitle("cross section (10 bpd); Neutron Energy [eV]; Cross Section [b]");
  hcrosssection_rebinned_check->GetXaxis()->CenterTitle(true);
  hcrosssection_rebinned_check->GetYaxis()->CenterTitle(true);
  hcrosssection_rebinned_check->SetLineColor(kBlack);
  c100cc->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection_rebinned->Draw("hist");
  hcrosssection_rebinned_check->Draw("hist same");

  c10000->cd();
  c10000->cd();
  
  countertgCS = 0;
  for(Int_t i = 0; i < vbincentersrebinned.size(); i++){
    if(vcrosssectionsrebinned[i] > 0.){
      tgcrosssection_rebinned->SetPoint(countertgCS,vbincentersrebinned.at(i),vcrosssectionsrebinned.at(i));
      tgcrosssection_rebinned->SetPointError(countertgCS,0,vcrosssectionserrorrebinned.at(i));
      countertgCS++;
    }
  } 
  c100d->cd();
  tgcrosssection_rebinned->SetMarkerStyle(21);
  tgcrosssection_rebinned->SetMarkerSize(0.5);
  gPad->SetLogx();
  gPad->SetLogy();
  tgcrosssection_rebinned->Draw("AP");
  //tgcrosssection_rebinned->GetHistogram()->SetMaximum(3000.);
  //tgcrosssection_rebinned->GetHistogram()->SetMinimum(0.0001);

  c10000->cd();
  c10000->cd();
  
  //merge 200bpd and 10bpd cross sections at 10 keV
  vector<Double_t> mergedhistbinedges,mergedhistbincontent,mergedhistbincontenterr; 
  Double_t lowendorig = 0.2,rebinnedjoint = 10000.,highendrebinned = 5e6,lowerEnbinedge = 0.,upperEnbinedge = 0.,histbincont = 0.,histbinconterr = 0.;
  Int_t lowendorigbin, highendorigbin, rebinnedjointlowbin,rebinnedjointhighbin, totalbinsinmergedCS;
  TAxis *Enaxisorig = hcrosssection->GetXaxis();TAxis *Enaxisorebinned = hcrosssection_rebinned->GetXaxis();

  countertgCS = 0;
  for(Int_t i = 0; i < vbincenters.size(); i++){
    //if(vbincenters[i] <= 10000.){
    if(vbincenters[i] >= lowendorig && vbincenters[i] < rebinnedjoint){
      if(vcrosssections[i] > 0.){//if(vbincenters[i] >= 0.710358 && vcrosssections[i] > 0){
	tgcrosssection_merged->SetPoint(countertgCS,vbincenters.at(i),vcrosssections.at(i));
	tgcrosssection_merged->SetPointError(countertgCS,0,vcrosssectionserror.at(i));
	countertgCS++;
	/*if(i <= 800){
	  cout << "%%%%****^^^^" << i << ", En = " << vbincenters[i] << ", CS = " << vcrosssections[i] << ", error = " << vcrosssectionserror[i] << endl;
	}*/
      }
    }
  }
  for(Int_t i = 0; i < vbincentersrebinned.size(); i++){
    //if(vbincentersrebinned[i] > 10000.){
    if(vbincentersrebinned[i] >= rebinnedjoint && vbincentersrebinned[i] <= 1000000.){
      tgcrosssection_merged->SetPoint(countertgCS,vbincentersrebinned.at(i),vcrosssectionsrebinned.at(i));
      tgcrosssection_merged->SetPointError(countertgCS,0,vcrosssectionserrorrebinned.at(i));
      countertgCS++;
    }
  }
  tgcrosssection_merged->SetTitle("Cross Section merged; Neutron Energy [eV]; Cross Section [b]");
  tgcrosssection_merged->GetXaxis()->CenterTitle(true);
  tgcrosssection_merged->GetYaxis()->CenterTitle(true);
  tgcrosssection_merged->SetLineWidth(2);
  tgcrosssection_merged->SetMarkerStyle(21);
  tgcrosssection_merged->SetMarkerSize(0.5);
  c100e->cd();
  gPad->SetLogx();
  gPad->SetLogy(); 
  //tgcrosssection_merged->GetHistogram()->SetMaximum(3000.);
  //tgcrosssection_merged->GetHistogram()->SetMinimum(0.0001);
  //tgcrosssection_merged->GetXaxis()->SetLimits(0.2,1000000.);
  tgcrosssection_merged->Draw("AP");
  gPad->Modified();
  gPad->Update();

  c10000->cd();
  c10000->cd();

  //merged rebinned cross section using bin edges 
  lowendorigbin = Enaxisorig->FindBin(lowendorig);highendorigbin = Enaxisorig->FindBin(rebinnedjoint);
  rebinnedjointlowbin = Enaxisorebinned->FindBin(rebinnedjoint);rebinnedjointhighbin = Enaxisorebinned->FindBin(highendrebinned);
  totalbinsinmergedCS = ((highendorigbin - lowendorigbin) + (rebinnedjointhighbin - rebinnedjointlowbin));
  cout << "lowbin orig = " << lowendorigbin << ", highbin orig = " << highendorigbin << ", lowbin rebinned = " << rebinnedjointlowbin << ", highbin rebinned = " << rebinnedjointhighbin << ", total = " << totalbinsinmergedCS << endl;

  //for(Int_t i = 0; i < totalbinsinmergedCS; i++){
  for(Int_t i = 0; i < hcrosssection->GetNbinsX(); i++){
    lowerEnbinedge = hcrosssection->GetXaxis()->GetBinLowEdge(i);
    upperEnbinedge = hcrosssection->GetXaxis()->GetBinUpEdge(i);
    histbincont = hcrosssection->GetBinContent(i);
    histbinconterr = hcrosssection->GetBinError(i);
    if(i == lowendorigbin){
      mergedhistbinedges.push_back(lowerEnbinedge);
      mergedhistbinedges.push_back(upperEnbinedge);
      mergedhistbincontent.push_back(histbincont);
      mergedhistbincontenterr.push_back(histbinconterr);
    }if(i > lowendorigbin && i <= highendorigbin){
      mergedhistbinedges.push_back(upperEnbinedge);
      mergedhistbincontent.push_back(histbincont);
      mergedhistbincontenterr.push_back(histbinconterr);
    }if(i > highendorigbin){
      upperEnbinedge = hcrosssection_rebinned->GetXaxis()->GetBinUpEdge(i);
      histbincont = hcrosssection_rebinned->GetBinContent(i);
      histbinconterr = hcrosssection_rebinned->GetBinError(i);
      mergedhistbinedges.push_back(upperEnbinedge);
      mergedhistbincontent.push_back(histbincont);
      mergedhistbincontenterr.push_back(histbinconterr);
    }if(i > rebinnedjointlowbin && i <= rebinnedjointhighbin){
      mergedhistbinedges.push_back(upperEnbinedge);
      mergedhistbincontent.push_back(histbincont);
      mergedhistbincontenterr.push_back(histbinconterr);
    }
  }
  cout << "%%%%%% num of bin edges = " << mergedhistbinedges.size() << ", num of bins = " << totalbinsinmergedCS << ", num of bin contents = " << mergedhistbincontent.size() << ", errors = " << mergedhistbincontenterr.size() << endl << endl;

  Double_t binedgearray[mergedhistbinedges.size()];
  for(Int_t i = 0; i < mergedhistbinedges.size(); i++){
    binedgearray[i] = mergedhistbinedges[i];
  }
  
  //hcrosssection_edges = new TH1D("hcrosssection_edges","hcrosssection edges",mergedhistbincontent.size(),mergedhistbinedges.size());
  hcrosssection_edges = new TH1D("hcrosssection_edges","hcrosssection edges",mergedhistbincontent.size(),binedgearray);
  for(Int_t i = 0; i < mergedhistbincontent.size(); i++){
    //hcrosssection_edges->Fill(mergedhistbincontent[i]);
    hcrosssection_edges->SetBinContent(i,mergedhistbincontent[i]);
  }
  //compare edges histogram and rebinned tgraph //*****************************************
  
  c10000->cd();
  c10000->cd();

  //cross section for multiple qvalue cuts
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    if(Cd114qvaluewinlow[qvwin] == 5.1){   //if qvalue low is equal to value determined in efficiency
      efficiency =  efficiencycuts[0];
      effuncertaintylow = efficiencycutserrorslow[0]; 
      effuncertaintyhigh = efficiencycutserrorshigh[0];
    }
    if(Cd114qvaluewinlow[qvwin] == 5.4){
      efficiency =  efficiencycuts[1];
      effuncertaintylow = efficiencycutserrorslow[1];
      effuncertaintyhigh = efficiencycutserrorshigh[1];
    }
    if(Cd114qvaluewinlow[qvwin] == 5.5){
      efficiency =  efficiencycuts[2];
      effuncertaintylow = efficiencycutserrorslow[2];
      effuncertaintyhigh = efficiencycutserrorshigh[2];
    }
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	TH1D *hindivCS = (TH1D*)NeutronFlux_pereVfinal->Clone(Form("hindivCS_%d",qvwin));
	hindivCS->Reset();
	hindivCS->SetNameTitle(Form("hcross_section_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114qvaluewinlow[qvwin],Cd114qvaluewinhigh[qvwin],Bariumrangelow[barange],Bariumrangehigh[barange],Multcutlow[vmult]-1,Multcuthigh[vmult]-1),Form("hcross_section_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114qvaluewinlow[qvwin],Cd114qvaluewinhigh[qvwin],Bariumrangelow[barange],Bariumrangehigh[barange],Multcutlow[vmult]-1,Multcuthigh[vmult]-1));
	hindivCS->GetXaxis()->SetTitle("Neutron Energy [eV]");
	hindivCS->GetYaxis()->SetTitle("Cross Section [b]");
	hindivCS->GetXaxis()->CenterTitle(true);
	hindivCS->GetYaxis()->CenterTitle(true);
	TH1D *hindivCSclone = (TH1D*)hindivCS->Clone(Form("hcross_sectionclone_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114qvaluewinlow[qvwin],Cd114qvaluewinhigh[qvwin],Bariumrangelow[barange],Bariumrangehigh[barange],Multcutlow[vmult]-1,Multcuthigh[vmult]-1));
	
	cout<< "low energy cut = "<<Cd114qvaluewinlow[qvwin] << ", corresponding efficiency cut = "<< efficiency << ", uncertainty low = " << effuncertaintylow << ", uncertainty high = " << effuncertaintyhigh << endl;
	for(Int_t i = 0; i < NeutronFluxfinal->GetNbinsX(); i++){
	  bincent = NeutronFluxfinal->GetBinCenter(i);
	  if(bincent>= 1 && bincent <= 1000000){
	    BMflux = NeutronFluxfinal->GetBinContent(i);
	    inverseBMflux = 1/BMflux;
	    primaryyield = vhprim_yield[qvwin][barange][vmult]->GetBinContent(i);
	    attenuationfactor = transmissionfactor->Eval(bincent);
	    crosssection = (1/(efficiency * kappa * attenuationfactor)) * ((primaryyield * inverseBMflux)/numofatoms_Cd114); 
	    hindivCS->SetBinContent(i,crosssection);
	    hindivCSclone->SetBinContent(i,crosssection);
	  }
	}
	vhcrosssection[qvwin][barange][vmult] = hindivCS;
	vhcrosssectionclone[qvwin][barange][vmult] = hindivCSclone;			     
      }
    }
  }
  //Draw
  Int_t colorval = 1;
  auto *legend1 = new TLegend(0.1,0.7,0.28,0.9);
  c101->cd();
  gPad->SetLogx();
  gPad->SetLogy();
 
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	if(colorval == 10){
	  colorval = colorval + 1;
	}
	vhcrosssection[qvwin][barange][vmult]->SetLineColor(colorval);
	vhcrosssection[qvwin][barange][vmult]->SetLineWidth(2);
	colorval++;
	if(qvwin == 0){
	  vhcrosssection[qvwin][barange][vmult]->Draw("hist");
	}else{
	  vhcrosssection[qvwin][barange][vmult]->Draw("hist same");
	}
      }
    }
  }
  colorval = 1;
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	if(colorval == 10){
	  colorval = colorval + 1;
	}
	legend1->AddEntry(vhcrosssection[qvwin][barange][vmult],Form("hcross_section_%g_%g_MeV_%g_%g_MeV_%d_%d_mult",Cd114qvaluewinlow[qvwin],Cd114qvaluewinhigh[qvwin],Bariumrangelow[barange],Bariumrangehigh[barange],Multcutlow[vmult]-1,Multcuthigh[vmult]-1,colorval), "l");
	colorval++;
      }
    }
  }
  legend1->Draw();
  cout << endl;

  c10000->cd();

  //Read ENDF 48-Cd-114(n,g) SAMMY broadened and ENDF 48-Cd-114(n,g) data
  //SAMMY8 broadened
  output_file3.open("/home/kta38/lansce/Analysis/CALCULATE_MACS/input_MACS_ENDF8_20MeV_broadcomb.txt",ofstream::out);
  ifstream text114Cdngbdnd("/home/kta38/lansce/Analysis/ENDF8_Cd114_capture_broadened.txt");
  if(text114Cdngbdnd.is_open()){
    int linecount = 0;
    while(getline(text114Cdngbdnd,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  iss >> temp_e1;
 	  iss >> temp_cs1;
	  //getline(iss,temp_e1,',');
	  //getline(iss,temp_cs1,',');
	  Cd114_ng_Energybdnd.push_back(atof(temp_e1.c_str()));
	  Cd114_ng_Countbdnd.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //ENDF data (not broadened)
  ifstream text114Cdng("/home/kta38/lansce/Analysis/ENDF8_Cd114_ng.txt");
  if(text114Cdng.is_open()){
    int linecount = 0;
    while(getline(text114Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	//if(linecount > 4){
	if(linecount > 11){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  iss >> temp_e1;
 	  iss >> temp_cs1;
	  //getline(iss,temp_e1,',');
	  //getline(iss,temp_cs1,',');
	  Cd114_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd114_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill Cd114ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd114_ng_Energybdnd.size(); i++){
    if(Cd114_ng_Energybdnd[i] <= 7950.0){
      endf_Cd114ng->SetPoint(endf_Cd114ng->GetN(),Cd114_ng_Energybdnd.at(i),Cd114_ng_Countbdnd.at(i));
      Cd114_ng_Energy_combined.push_back(Cd114_ng_Energybdnd[i]);
      Cd114_ng_Count_combined.push_back(Cd114_ng_Countbdnd[i]);
      output_file3 << Cd114_ng_Energybdnd[i] << "  " << Cd114_ng_Countbdnd[i] << endl;
    }    
  }
  //cout << "size of vector = " << Cd114_ng_Energy_combined.size() << ", CS = "<< Cd114_ng_Count_combined.size() << endl;
  for(Int_t i = 0; i < Cd114_ng_Energy.size(); i++){
    if(1000000*Cd114_ng_Energy[i] > 8001.0){
      endf_Cd114ng->SetPoint(endf_Cd114ng->GetN(),1000000*Cd114_ng_Energy.at(i),Cd114_ng_Count.at(i));
      Cd114_ng_Energy_combined.push_back(1000000*Cd114_ng_Energy[i]);
      Cd114_ng_Count_combined.push_back(Cd114_ng_Count[i]);
      output_file3 << (1000000*Cd114_ng_Energy[i]) << "  " << Cd114_ng_Count[i] << endl;
    }
  }
  c102->cd();
  endf_Cd114ng->SetLineColor(kRed); 
  endf_Cd114ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd114ng->Draw();           
  endf_Cd114ng->SetTitle("endf_Cd114_ng_broadened");
 
  c10000->cd();  
  
  //ENDF  48-Cd-113(n,g) data
  ifstream text113Cdng("/home/kta38/lansce/Analysis/ENDF_Cd113_ng.txt");
  if(text113Cdng.is_open()){
    int linecount = 0;
    while(getline(text113Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd113_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd113_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill Cd113ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd113_ng_Energy.size(); i++){
    endf_Cd113ng->SetPoint(endf_Cd113ng->GetN(),Cd113_ng_Energy.at(i),Cd113_ng_Count.at(i));
  }
  c103->cd();
  endf_Cd113ng->SetLineColor(kViolet); 
  endf_Cd113ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd113ng->Draw();           
  endf_Cd113ng->SetTitle("endf_Cd113_ng");

  c10000->cd(); 

  //ENDF 48-Cd-112(n,g) data
  ifstream text112Cdng("/home/kta38/lansce/Analysis/ENDF_Cd112_ng.txt");
  if(text112Cdng.is_open()){
    int linecount = 0;
    while(getline(text112Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd112_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd112_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  } 
  //fill Cd112ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd112_ng_Energy.size(); i++){
    endf_Cd112ng->SetPoint(endf_Cd112ng->GetN(),Cd112_ng_Energy.at(i),Cd112_ng_Count.at(i));
  }
  c104->cd();
  endf_Cd112ng->SetLineColor(kGreen); 
  endf_Cd112ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd112ng->Draw();           
  endf_Cd112ng->SetTitle("endf_Cd112_ng");

  c10000->cd();

  //ENDF 48-Cd-111(n,g) data
  ifstream text111Cdng("/home/kta38/lansce/Analysis/ENDF_Cd111_ng.txt");
  if(text111Cdng.is_open()){
    int linecount = 0;
    while(getline(text111Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd111_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd111_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  } 
  //fill Cd111ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd111_ng_Energy.size(); i++){
    endf_Cd111ng->SetPoint(endf_Cd111ng->GetN(),Cd111_ng_Energy.at(i),Cd111_ng_Count.at(i));
  }
  c105->cd();
  endf_Cd111ng->SetLineColor(kOrange); 
  endf_Cd111ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd111ng->Draw();           
  endf_Cd111ng->SetTitle("endf_Cd111_ng");

  c10000->cd();

  //ENDF 48-Cd-110(n,g) data
  ifstream text110Cdng("/home/kta38/lansce/Analysis/ENDF_Cd110_ng.txt");
  if(text110Cdng.is_open()){
    int linecount = 0;
    while(getline(text110Cdng,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  getline(iss,temp_e1,',');
	  getline(iss,temp_cs1,',');
	  Cd110_ng_Energy.push_back(atof(temp_e1.c_str()));
	  Cd110_ng_Count.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  } 
  //fill Cd110ng data in a TGraph one point at a time
  for(Int_t i = 0; i < Cd110_ng_Energy.size(); i++){
    endf_Cd110ng->SetPoint(endf_Cd110ng->GetN(),Cd110_ng_Energy.at(i),Cd110_ng_Count.at(i));
  }
  c106->cd();
  endf_Cd110ng->SetLineColor(kBlue); 
  endf_Cd110ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  endf_Cd110ng->Draw();           
  endf_Cd110ng->SetTitle("endf_Cd110_ng");

  c10000->cd();

  //Read JENDL5 48-Cd-114(n,g) SAMMY broadened and ENDF 48-Cd-114(n,g) data
  ifstream text114Cdngjdl_broad("/home/kta38/lansce/Analysis/JENDL5_Cd114_capture_broadened.txt");
  if(text114Cdngjdl_broad.is_open()){
    int linecount = 0;
    while(getline(text114Cdngjdl_broad,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	if(linecount > 4){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  iss >> temp_e1;
 	  iss >> temp_cs1;
	  //getline(iss,temp_e1,',');
	  //getline(iss,temp_cs1,',');
	  Cd114_ng_Energyjdl_broad.push_back(atof(temp_e1.c_str()));
	  Cd114_ng_Countjdl_broad.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }  
  //JENDL5 48-Cd-114(n,g) data (not broadened)
  ifstream text114Cdngjdl("/home/kta38/lansce/Analysis/JENDL5_Cd114_ng.txt");
  if(text114Cdngjdl.is_open()){
    int linecount = 0;
    while(getline(text114Cdngjdl,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	//if(linecount > 4){
	if(linecount > 11){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_cs1;
	  iss >> temp_e1;
 	  iss >> temp_cs1;
	  //getline(iss,temp_e1,',');
	  //getline(iss,temp_cs1,',');
	  Cd114_ng_Energyjdl.push_back(atof(temp_e1.c_str()));
	  Cd114_ng_Countjdl.push_back(atof(temp_cs1.c_str()));
	}
      }
    }
  }
  //fill Tgraph
  for(Int_t i = 0; i < Cd114_ng_Energyjdl_broad.size(); i++){
    if(Cd114_ng_Energyjdl_broad[i] <= 7989.){
      jendl5_Cd114ng->SetPoint(jendl5_Cd114ng->GetN(),Cd114_ng_Energyjdl_broad.at(i),Cd114_ng_Countjdl_broad.at(i));
    }
  }
  for(Int_t i = 0; i < Cd114_ng_Energyjdl.size(); i++){
    if(1000000*Cd114_ng_Energyjdl[i] >= 8009.){
      jendl5_Cd114ng->SetPoint(jendl5_Cd114ng->GetN(),1000000*Cd114_ng_Energyjdl.at(i),Cd114_ng_Countjdl.at(i));
    }
  }
  c107->cd();
  jendl5_Cd114ng->SetLineColor(kBlue); 
  jendl5_Cd114ng->SetLineWidth(2);
  gPad->SetLogx();
  gPad->SetLogy();
  jendl5_Cd114ng->SetTitle("jendl5_Cd114_ng_broadened");
  jendl5_Cd114ng->Draw(); 

  c10000->cd();

  //Wisshakk2022 48-Cd-114(n,g) data
  ifstream text114CdngWiss("/home/kta38/lansce/Analysis/Wisshak2002_Cd114_ng.txt");
  if(text114CdngWiss.is_open()){
    int linecount = 0;
    while(getline(text114CdngWiss,line)){
      //cout << "line: " << line << endl;
      if(strcmp(line.c_str(),"#END")!=0){
	linecount++;
	//if(linecount > 4){
	if(linecount > 11){
	  //each line has 2 numbers separated by a comma
	  stringstream iss(line);
	  string temp_e1;
	  string temp_e1Err;
	  string temp_cs1;
	  string temp_cs1Err;
	  iss >> temp_e1;
	  iss >> temp_e1Err;
 	  iss >> temp_cs1;
	  iss >> temp_cs1Err;
	  Cd114_ng_EnergyWiss.push_back(atof(temp_e1.c_str()));
	  Cd114_ng_EnergyWissErr.push_back(atof(temp_e1Err.c_str()));
	  Cd114_ng_CountWiss.push_back(atof(temp_cs1.c_str()));
	  Cd114_ng_CountWissErr.push_back(atof(temp_cs1Err.c_str()));
	}
      }
    }
  }
  //fill Tgraph
  Int_t wisshak2002count = 0;
  for(Int_t i = 0; i < Cd114_ng_EnergyWiss.size(); i++){
    if(1000000*Cd114_ng_EnergyWiss[i] >= 10000.){
      //Wisshak2002_Cd114ng->SetPoint(Wisshak2002_Cd114ng->GetN(),1000000*Cd114_ng_EnergyWiss.at(i),Cd114_ng_CountWiss.at(i));
      //Wisshak2002_Cd114ng->SetPointError(Wisshak2002_Cd114ng->GetN(),1000000*Cd114_ng_EnergyWissErr.at(i),Cd114_ng_CountWissErr.at(i));
      //Wisshak2002_Cd114ng->SetPoint(i,1000000*Cd114_ng_EnergyWiss.at(i),Cd114_ng_CountWiss.at(i));                             //good plot
      //Wisshak2002_Cd114ng->SetPointError(i,1000000*Cd114_ng_EnergyWissErr.at(i),Cd114_ng_CountWissErr.at(i));
      Wisshak2002_Cd114ng->SetPoint(wisshak2002count,1000000*Cd114_ng_EnergyWiss.at(i),Cd114_ng_CountWiss.at(i));
      Wisshak2002_Cd114ng->SetPointError(wisshak2002count,1000000*Cd114_ng_EnergyWissErr.at(i),Cd114_ng_CountWissErr.at(i));
      wisshak2002count++;
    }
  }
  Wisshak2002_Cd114ng->SetTitle("Wisshak2002_Cd114ng; E_{n} [eV]; Cross Section [b]");    
  Wisshak2002_Cd114ng->GetXaxis()->CenterTitle(true);
  Wisshak2002_Cd114ng->GetYaxis()->CenterTitle(true);
  Wisshak2002_Cd114ng->SetLineColor(kGreen);
  Wisshak2002_Cd114ng->SetLineWidth(3);
  Wisshak2002_Cd114ng->SetMarkerStyle(21);
  c108->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  Wisshak2002_Cd114ng->Draw();

  c10000->cd();

  //******************************************comparisons
  //**********compare Cd114 experimental cross section to that of Cd114 ENDF
  c200->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->SetLineColor(kBlack);
  histofrawprim1D->SetLineColor(kCyan);
  endf_Cd114ng->SetLineColor(kRed);
  endf_Cd113ng->SetLineColor(kViolet);
  endf_Cd112ng->SetLineColor(kGreen);
  endf_Cd111ng->SetLineColor(kOrange);
  endf_Cd110ng->SetLineColor(kBlue);
  hcrosssection->GetYaxis()->SetRangeUser(0.0001,4000.0);
  hcrosssection->Draw("hist");
  endf_Cd114ng->Draw("same"); 
  //hcrosssectionCS->Draw("same");

  c10000->cd();
  
  //compare multiple Cd114 expt cross sections to endf
  c201->cd();
  gPad->SetLogx();
  gPad->SetLogy();

  /*for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
    for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
    if(qvwin == 0){
    vhcrosssection[qvwin][barange][vmult]->Draw("hist");
    }else{
    vhcrosssection[qvwin][barange][vmult]->Draw("hist same");
    }
    }
    }
    }
    endf_Cd114ng->Draw("hist same");*/
  
  endf_Cd114ng->Draw();
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	vhcrosssection[qvwin][barange][vmult]->Draw("hist same");
      }
    }
  }
  //endf_Cd114ng->Draw("hist same");
  gPad->Modified();
  gPad->Update();

  c10000->cd(); 

  //compare experiment to jendl
  c202->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  jendl5_Cd114ng->Draw("same");

  c10000->cd();

  //compare experiment to jendl, endf and ratios
  vector<Double_t> vExpt_to_JENDL_CSs, vExpt_bincenter;
  for(Int_t i = 0; i < hcrosssection->GetNbinsX(); i++){
    Double_t Expt_CS_bincont = hcrosssection->GetBinContent(i);
    Double_t JENDL_CS_bincont = jendl5_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
    Double_t ratio_Expt_to_JENDL = Expt_CS_bincont/JENDL_CS_bincont;
    vExpt_to_JENDL_CSs.push_back(ratio_Expt_to_JENDL);
    vExpt_bincenter.push_back(hcrosssection->GetXaxis()->GetBinCenter(i));
  }
  //TGraph of ratio
  for(Int_t i = 0; i < vExpt_bincenter.size(); i++){
    expt_to_jendl5_Cd114ng->SetPoint(expt_to_jendl5_Cd114ng->GetN(),vExpt_bincenter.at(i),vExpt_to_JENDL_CSs.at(i));
  }
  expt_to_jendl5_Cd114ng->SetLineColor(kGreen);
  expt_to_jendl5_Cd114ng->SetMarkerStyle(29); //kFullSquare
  c203->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  endf_Cd114ng->Draw("same");
  jendl5_Cd114ng->Draw("same");
  expt_to_jendl5_Cd114ng->Draw("same");

  c10000->cd(); 

  //compare expt data to Wisshak 2002
  Wisshak2002_Cd114ng->SetLineColor(kGreen);
  Wisshak2002_Cd114ng->SetMarkerStyle(21);
  c204->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  Wisshak2002_Cd114ng->Draw("same"); 
  //Wisshak2002_Cd114ng->GetXaxis()->SetRangeUser(0.005,5e6);
  //Wisshak2002_Cd114ng->Draw();
  //hcrosssection->Draw("same");

  c10000->cd();

  //compare rebinned and scaled expt data to Wisshak 2002
  hcrosssection_scaled_rebinned = (TH1D*)hcrosssection->Clone("hcrosssection_scaled_rebinned");
  hcrosssection_scaled_rebinned->Rebin(5);
  hcrosssection_scaled_rebinned->Scale(0.2);
  c205->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection_scaled_rebinned->Draw("hist");
  Wisshak2002_Cd114ng->Draw("same"); 

  //comparing Cd114 experimental cross section to that of Cd113 ENDF
  c301->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  endf_Cd113ng->Draw("same");

  c10000->cd();

  //comparing Cd114 experimental cross section to that of Cd112 ENDF
  c302->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  endf_Cd112ng->Draw("same");

  c10000->cd();

  //comparing Cd114 experimental cross section to that of Cd111 ENDF
  c303->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  endf_Cd111ng->Draw("same");

  c10000->cd();

  //comparing Cd114 experimental cross section to that of Cd110 ENDF
  c304->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  endf_Cd110ng->Draw("same");

  c10000->cd();

  //comparing experimental data to all Cd
  c305->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection->Draw("hist");
  //histofrawprim1D->Draw("same");
  endf_Cd114ng->Draw("same");
  endf_Cd113ng->Draw("same");
  endf_Cd112ng->Draw("same");
  endf_Cd111ng->Draw("same");
  endf_Cd110ng->Draw("same");

  c10000->cd();   

  //compare rebinned expt CS with endf, jendl and Wisshak2002
  c306->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  tgcrosssection_merged->GetHistogram()->SetMaximum(3000.);
  tgcrosssection_merged->GetHistogram()->SetMinimum(0.0001);
  tgcrosssection_merged->GetXaxis()->SetLimits(1.0,300000.);
  endf_Cd114ng->SetLineWidth(2);
  jendl5_Cd114ng->SetLineWidth(2);
  tgcrosssection_merged->SetLineWidth(2);
  Wisshak2002_Cd114ng->SetLineWidth(2);
  endf_Cd114ng->SetLineColor(kRed);
  jendl5_Cd114ng->SetLineColor(kBlue);
  Wisshak2002_Cd114ng->SetLineColor(kGreen);
  tgcrosssection_merged->Draw("AP"); 
  endf_Cd114ng->Draw("same");
  jendl5_Cd114ng->Draw("same");
  Wisshak2002_Cd114ng->Draw("same");
  tgcrosssection_merged->SetTitle("; Neutron Energy [eV]; Cross Section [b]");
  tgcrosssection_merged->GetXaxis()->CenterTitle(true);
  tgcrosssection_merged->GetYaxis()->CenterTitle(true);

  c10000->cd(); 
  
  //now that we know the cross section............................
  Double_t pk1low = 41.469, pk1high = 66.250, pk2high = 189.709, pk3high = 257.135, pk1integralexpt = 0., pk2integralexpt = 0., pk3integralexpt = 0., pk1expttgbinc = 0., pk2expttgbinc = 0., pk3expttgbinc = 0., pk1integralexpttg = 0., pk2integralexpttg = 0., pk3integralexpttg = 0., pk1endfbinc = 0., pk2endfbinc = 0., pk3endfbinc = 0., pk1integralendf = 0., pk2integralendf = 0., pk3integralendf = 0., pk1jendlbinc = 0., pk2jendlbinc = 0., pk3jendlbinc = 0., pk1integraljendl = 0., pk2integraljendl = 0., pk3integraljendl = 0.;
  Int_t pk1lowbin, pk1highbin, pk2highbin, pk3highbin;

  vector<Double_t> vEnergymerge,vCrossSectionmege;
  Double_t lowbinE = 110000.,highbinE = 290000.,histintegral = 0.,tgraphbincont = 0.,tgraphintegral = 0.,ratio_histtotgraph = 0.,Enebincenter = 0.,CrossSectionVal = 0., CrossSectionVallow = 0., CrossSectionValerr = 0.;
  Double_t tgraphbincontend = 0.,tgraphintegralend = 0.,ratio_histtotgraphend = 0.,x = 0.,y = 0.;
 
  //output_file.open("/home/kta38/lansce/Analysis/CALCULATE_MACS/input_MACSjdl_20MeV_new.txt",ofstream::out);
  output_file.open("/home/kta38/lansce/Analysis/CALCULATE_MACS/input_MACS_file_finale_04262023.txt",ofstream::out);
  output_file2.open("/home/kta38/lansce/Analysis/CALCULATE_MACS/input_MACSend_20MeV_new.txt",ofstream::out);
  
  //first scale data to jendl (so that we can use the jendl when the expt data run out)
  //hcrosssection_clone_integral = (TH1D*)hcrosssection->Clone("hcrosssection_clone_integral");
  hcrosssection_clone = (TH1D*)hcrosssection->Clone("hcrosssection_clone_jendl");
  hcrosssection_clone2 = (TH1D*)hcrosssection->Clone("hcrosssection_clone_endf");
  jendl5_Cd114ng_clone = (TGraph*)jendl5_Cd114ng->Clone();  
  endf_Cd114ng_clone = (TGraph*)endf_Cd114ng->Clone();
  //TAxis *neutronenergyaxis = hcrosssection_clone->GetXaxis();
  TAxis *neutronenergyaxis = hcrosssection->GetXaxis();
  
  //1. calculate cross section of individual resonances and compare to endf and jendl               //*********************************************
  pk1lowbin  = neutronenergyaxis->FindBin(pk1low);  pk1highbin = neutronenergyaxis->FindBin(pk1high);
  pk2highbin = neutronenergyaxis->FindBin(pk2high); pk3highbin = neutronenergyaxis->FindBin(pk3high);

  //integrate expt data
  /*pk1integralexpt = hcrosssection_clone_integral->Integral(pk1lowbin,pk1highbin);
  pk2integralexpt = hcrosssection_clone_integral->Integral(pk1highbin,pk2highbin);
  pk3integralexpt = hcrosssection_clone_integral->Integral(pk2highbin,pk3highbin);*/
  pk1integralexpt = hcrosssection->Integral(pk1lowbin,pk1highbin);
  pk2integralexpt = hcrosssection->Integral(pk1highbin,pk2highbin);
  pk3integralexpt = hcrosssection->Integral(pk2highbin,pk3highbin);
  
  //integrate peak evaluated data 
  //56.4 eV peak
  for(Int_t i = 0; i < hcrosssection->GetNbinsX(); i++){
    if(i >= pk1lowbin && i <= pk1highbin){
      //expt tg
      pk1expttgbinc = tgcrosssection_merged->Eval(hcrosssection->GetBinCenter(i));
      pk1integralexpttg += pk1expttgbinc;
      //endf
      pk1endfbinc = endf_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
      pk1integralendf += pk1endfbinc;
      //jendl
      pk1jendlbinc = jendl5_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
      pk1integraljendl += pk1jendlbinc;
    }
  }
  //120.1 eV peak
  for(Int_t i = 0; i < hcrosssection->GetNbinsX(); i++){
    if(i >= pk1highbin && i <= pk2highbin){
      //expt tg
      pk2expttgbinc = tgcrosssection_merged->Eval(hcrosssection->GetBinCenter(i));
      pk2integralexpttg += pk2expttgbinc;
      //endf
      pk2endfbinc = endf_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
      pk2integralendf += pk2endfbinc;
      //jendl
      pk2jendlbinc = jendl5_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
      pk2integraljendl += pk2jendlbinc;
    }
  }
  //227.1 eV peak
  for(Int_t i = 0; i < hcrosssection->GetNbinsX(); i++){
    if(i >= pk2highbin && i <= pk3highbin){
      //expt tg
      pk3expttgbinc = tgcrosssection_merged->Eval(hcrosssection->GetBinCenter(i));
      pk3integralexpttg += pk3expttgbinc;
      //endf
      pk3endfbinc = endf_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
      pk3integralendf += pk3endfbinc;
      //jendl
      pk3jendlbinc = jendl5_Cd114ng->Eval(hcrosssection->GetBinCenter(i));
      pk3integraljendl += pk3jendlbinc;
    }
  }
  cout << "first = " << pk1integralexpttg << ", second = " << pk2integralexpttg << ", third = " << pk3integralexpttg << endl << endl;
  cout << "##### 56.4 eV resonance peak: Expt = " << pk1integralexpt << ", ENDF = " << pk1integralendf << ", JENDL = " << pk1integraljendl << endl;
  cout << "%%%%% 120.1 eV resonance peak: Expt = " << pk2integralexpt << ", ENDF = " << pk2integralendf << ", JENDL = " << pk2integraljendl << endl;
  cout << "@@@@@  227.1 eV resonance peak: Expt = " << pk3integralexpt << ", ENDF = " << pk3integralendf << ", JENDL = " << pk3integraljendl << endl << endl; 

  //2. now that we know the cross section, get the info to calculate MACS                            //*********************************************
  //jendl-5
  //first scale data to jendl (so that we can use the jendl when the expt data run out)
  Int_t lowbinnumber = neutronenergyaxis->FindBin(lowbinE);
  Int_t highbinnumber = neutronenergyaxis->FindBin(highbinE);
  histintegral = hcrosssection_clone->Integral(lowbinnumber,highbinnumber);

  for(Int_t i = 0; i < hcrosssection_clone->GetNbinsX(); i++){
    if(i >= lowbinnumber && i <= highbinnumber){
      //jendl
      tgraphbincont = jendl5_Cd114ng_clone->Eval(hcrosssection_clone->GetBinCenter(i));
      tgraphintegral += tgraphbincont;
      //endf
      tgraphbincontend = endf_Cd114ng_clone->Eval(hcrosssection_clone2->GetBinCenter(i));
      tgraphintegralend += tgraphbincontend;
    }
  }
  //ratio_histtotgraph = tgraphintegral/histintegral; 
  //hcrosssection_clone->Scale(ratio_histtotgraph); 
  ratio_histtotgraph = histintegral/tgraphintegral; 
  cout << "***** hist integral = " << histintegral << ", tgraph integral (jendl) = " << tgraphintegral << ", scalefactor for jendl = " << ratio_histtotgraph << endl;
  
  for(Int_t i = 0; i < jendl5_Cd114ng_clone->GetN(); i++){
    jendl5_Cd114ng_clone->GetPoint(i,x,y);
    y = y * ratio_histtotgraph;
    jendl5_Cd114ng_clone->SetPoint(i,x,y);
  }
  c400->cd();
  hcrosssection_clone->SetTitle("Expt - Black, JENDL5 - Blue, Scaled JENDL5 - Red;Neutron Energy [eV];Cross Section [b]");
  hcrosssection_clone->GetXaxis()->SetRangeUser(0.005,20000000.);
  hcrosssection_clone->GetYaxis()->SetRangeUser(0.0001,4000.0);
  jendl5_Cd114ng_clone->SetLineColor(kRed);
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection_clone->Draw("hist");
  jendl5_Cd114ng_clone->Draw("same");
  jendl5_Cd114ng->Draw("same");

  c10000->cd(); 

  //merge expt and jendl                                                                     //*********************************************
  cout << "***** num of bins = " << hcrosssection_clone->GetNbinsX() << ", size of vector = " << Cd114_ng_Energyjdl.size() << endl;  
  for(int i = 0; i < hcrosssection_clone->GetNbinsX(); i++){
    lowerEnbinedge = hcrosssection_clone->GetXaxis()->GetBinLowEdge(i);
    upperEnbinedge = hcrosssection_clone->GetXaxis()->GetBinUpEdge(i);    
    //CrossSectionVallow = tgcrosssection_merged->Eval(lowerEnbinedge);
    //CrossSectionVal = tgcrosssection_merged->Eval(upperEnbinedge);
    CrossSectionVal = hcrosssection_clone->GetBinContent(i);
    CrossSectionVallow = CrossSectionVal;
    CrossSectionValerr = hcrosssection_clone->GetBinError(i); 
    //if(std::isnan(CrossSectionVal)){
    //if(!std::isnan(CrossSectionVal)){
    //if(std::isinf(CrossSectionVal)){
    if(CrossSectionVal != CrossSectionVal){
      cout << "*****" << i << ", lowerEnbinedge = " << lowerEnbinedge << ", CS = " << CrossSectionVal << endl;
    }
    //cout << "lowerEnbinedge = " << lowerEnbinedge << ", CS = " << CrossSectionVal << endl;
    //if(lowerEnbinedge <= 0.602 && CrossSectionVal > 0.){
    //  cout << "elow = " << lowerEnbinedge << ", CS = " << CrossSectionVallow << ", ehigh = " << upperEnbinedge << ", CS high = " << CrossSectionVal << ", CS error = " << CrossSectionValerr << endl;
    // }  
    //if(Enebincenter <= 930000. && CrossSectionVal > 0.){
    //if(upperEnbinedge <= 930000. && CrossSectionVal > 0.){
    if(upperEnbinedge <= 300000.){
      if(CrossSectionVal <= 0.){
	CrossSectionVal = 0.0;
      }
      //if(std::isinf(CrossSectionVal)){
      if(CrossSectionVal != CrossSectionVal){
	CrossSectionVal = 0.0;
      }
      if(CrossSectionValerr != CrossSectionValerr){
	CrossSectionValerr = 0.0;
      }
      //output_file << upperEnbinedge << "  " << CrossSectionVal << "  " << CrossSectionValerr << endl;
      //output_file << lowerEnbinedge << "  " << CrossSectionVal << "  " << CrossSectionValerr << endl;            //good
      expt_and_JENDL5_Cd114ng->SetPoint(i,upperEnbinedge,CrossSectionVal);
      vEnergymerge.push_back(upperEnbinedge);
      vCrossSectionmege.push_back(CrossSectionVal);
    }else{
      //output_file << upperEnbinedge << "  " << CrossSectionVal << "  " << CrossSectionValerr << endl;               //
      break;
    }
  }
  for(Int_t i = 0; i < Cd114_ng_Energyjdl.size(); i++){
    //if(1000000*Cd114_ng_Energyjdl[i] > 930000.){
    if(1000000*Cd114_ng_Energyjdl[i] > 300000.){     
      lowerEnbinedge = 1000000*Cd114_ng_Energyjdl[i];
      CrossSectionVal = Cd114_ng_Countjdl[i]*ratio_histtotgraph;
      CrossSectionValerr = 0.0;
      output_file << lowerEnbinedge << "  " << CrossSectionVal << "  " << CrossSectionValerr << endl;
      expt_and_JENDL5_Cd114ng->SetPoint(i,upperEnbinedge,CrossSectionVal);
      vEnergymerge.push_back(upperEnbinedge);
      vCrossSectionmege.push_back(CrossSectionVal);
    }
  }
  //eval a tgraph
  /*for(int i = 0; i < hcrosssection_clone->GetNbinsX(); i++){
    lowerEnbinedge = hcrosssection_clone->GetXaxis()->GetBinLowEdge(i);
    upperEnbinedge = hcrosssection_clone->GetXaxis()->GetBinUpEdge(i);    
    CrossSectionVallow = tgcrosssection_merged->Eval(lowerEnbinedge);
    CrossSectionVal = tgcrosssection_merged->Eval(upperEnbinedge);
    CrossSectionValerr = hcrosssection_clone->GetBinError(i);    
    if(upperEnbinedge <= 300000.){
      if(CrossSectionVallow <= 0.){
	CrossSectionVallow = 0.0;
      }
      if(CrossSectionVallow != CrossSectionVallow){
	CrossSectionVal = 0.0;
      }
      if(CrossSectionValerr != CrossSectionValerr){
	CrossSectionValerr = 0.0;
      }
      //output_file << lowerEnbinedge << "  " << CrossSectionVal << "  " << CrossSectionValerr << endl;
      output_file << lowerEnbinedge << "  " << CrossSectionVallow << "  " << CrossSectionValerr << endl;
      
      expt_and_JENDL5_Cd114ng->SetPoint(i,upperEnbinedge,CrossSectionVal);
      vEnergymerge.push_back(upperEnbinedge);
      vCrossSectionmege.push_back(CrossSectionVal);
    }else{
      output_file << upperEnbinedge << "  " << CrossSectionVallow << "  " << CrossSectionValerr << endl;
      break;
    }
  }
  for(Int_t i = 0; i < Cd114_ng_Energyjdl.size(); i++){
    if(1000000*Cd114_ng_Energyjdl[i] > 300000.){    
      lowerEnbinedge = 1000000*Cd114_ng_Energyjdl[i];
      CrossSectionVallow = Cd114_ng_Countjdl[i]*ratio_histtotgraph;
      CrossSectionValerr = 0.0;
      output_file << lowerEnbinedge << "  " << CrossSectionVallow << "  " << CrossSectionValerr << endl;
      expt_and_JENDL5_Cd114ng->SetPoint(i,upperEnbinedge,CrossSectionVal);
      vEnergymerge.push_back(upperEnbinedge);
      vCrossSectionmege.push_back(CrossSectionVal);
    }
  }*/
  expt_and_JENDL5_Cd114ng->SetLineColor(kGreen);
  c401->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection_clone->Draw("hist");
  jendl5_Cd114ng_clone->Draw("same");
  expt_and_JENDL5_Cd114ng->Draw("same");

  c10000->cd();  
  
  //endf-8                                                                                       //*********************************************
  //first scale data to endf (so that we can use the endf when the expt data run out)           
  //ratio_histtotgraphend = tgraphintegralend/histintegral;
  //hcrosssection_clone2->Scale(ratio_histtotgraphend);
  ratio_histtotgraphend = histintegral/tgraphintegralend;
  cout << "***** hist integral = " << histintegral << ", tgraph integral (endf) = " << tgraphintegralend << ", scalefactor for endf = " << ratio_histtotgraphend << endl;

  for(Int_t i = 0; i < endf_Cd114ng_clone->GetN(); i++){
    endf_Cd114ng_clone->GetPoint(i,x,y);
    y = y * ratio_histtotgraphend;
    endf_Cd114ng_clone->SetPoint(i,x,y);
  }  
  c402->cd();
  hcrosssection_clone2->SetTitle("Expt - Black, ENDF8 - Red, Scaled ENDF8 - Blue;Neutron Energy [eV];Cross Section [b]");
  hcrosssection_clone2->GetXaxis()->SetRangeUser(0.005,20000000.);
  hcrosssection_clone2->GetYaxis()->SetRangeUser(0.0001,4000.0);
  endf_Cd114ng_clone->SetLineColor(kBlue);
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection_clone2->Draw("hist");
  endf_Cd114ng_clone->Draw("same");
  endf_Cd114ng->Draw("same");

  c10000->cd();                                                                                   

  //merge expt and endf                                                                          //*********************************************
  for(int i = 0; i < hcrosssection_clone2->GetNbinsX(); i++){
    Enebincenter = ((TAxis*)hcrosssection_clone2->GetXaxis())->GetBinCenter(i);
    CrossSectionVal = hcrosssection_clone2->GetBinContent(i);
    if(Enebincenter <= 930000. && CrossSectionVal > 0.){
      //output_file2 << Enebincenter << " " << CrossSectionVal << endl;                           //good
      expt_and_ENDF8_Cd114ng->SetPoint(i,Enebincenter,CrossSectionVal);
      //vEnergymerge.push_back(Enebincenter);
      //vCrossSectionmege.push_back(CrossSectionVal);
    }
  }
  for(Int_t i = 0; i < Cd114_ng_Energy.size(); i++){
    if(1000000*Cd114_ng_Energy[i] > 930000.0){
      Enebincenter = 1000000*Cd114_ng_Energy[i];
      CrossSectionVal = Cd114_ng_Count[i]*ratio_histtotgraphend;
      //output_file2 << Enebincenter << " " << CrossSectionVal << endl;                          //good
      expt_and_ENDF8_Cd114ng->SetPoint(i,Enebincenter,CrossSectionVal);
      //vEnergymerge.push_back(Enebincenter);
      //vCrossSectionmege.push_back(CrossSectionVal);
    }
  }
  expt_and_ENDF8_Cd114ng->SetLineColor(kGreen);
  c403->cd();
  gPad->SetLogx();
  gPad->SetLogy();
  hcrosssection_clone2->Draw("hist");
  endf_Cd114ng_clone->Draw("same");
  expt_and_ENDF8_Cd114ng->Draw("same");                                                           //*********************************************

  c10000->cd();


  /*/compare results to databases
  vector<Double_t> energyrange = {5,10,15,20,25,30,40,50,60,70,80,90,100}, energyrangeKadonis = {5,10,15,20,25,30,40,50,60,80,100};
  vector<Double_t> exptMACS = {301.4,209.0,164.0,137.2,119.6,107.0,90.8,80.6,73.8,68.9,65.1,62.2,59.8}; 
  vector<Double_t> exptMACSerr = {24.2,26.4,28.4,28.8,28.6,28.2,27.1,25.9,24.7,23.7,22.8,22.0,21.3};
  vector<Double_t> endfMACS = {422.0,287.5,226.7,190.8,167.0,150.2,128.1,114.7,105.9,99.9,95.6,92.3,89.8};
  vector<Double_t> jendlMACS = {440.0,273.4,208.9,173.5,150.9,135.4,115.3,103.2,95.1,89.4,85.2,82.0,79.4};
  vector<Double_t> kadonisMACS = {403.0,272.0,212.0,177.0,154.0,138.0,117.0,105.0,96.0,87.0,81.0};
  vector<Double_t> kadonisMACSerr = {23.0,7.0,4.0,3.0,2.0,2.0,2.0,1.0,2.0,2.0,3.0};*/
  
  /*TGraphErrors* tgexptmacs = new TGraphErrors();
  TGraphErrors* tgendfmacs = new TGraphErrors();
  TGraphErrors* tgjendlmacs = new TGraphErrors();
  TGraphErrors* tgkadonismacs = new TGraphErrors();  
  TCanvas *c500 = new TCanvas("c500_comparing_MACS_Expt__Black_ENDF__Red_JENDL__Blue_KADoNiS__Green","comparing_MACS_Expt__Black_ENDF__Red_JENDL__Blue_KADoNiS__Green");*/

  /*for(Int_t i = 0; i < energyrange.size(); i++){
    tgexptmacs->SetPoint(tgexptmacs->GetN(),energyrange.at(i),exptMACS.at(i));
    tgexptmacs->SetPointError(tgexptmacs->GetN(),0,exptMACSerr.at(i));    
    tgendfmacs->SetPoint(tgendfmacs->GetN(),energyrange.at(i),endfMACS.at(i));
    tgjendlmacs->SetPoint(tgjendlmacs->GetN(),energyrange.at(i),jendlMACS.at(i));
    cout << "energy = " << energyrange[i] << ", macs = " << exptMACS[i] << ", error = " << exptMACSerr[i] << endl;
  }
  for(Int_t i = 0; i < energyrangeKadonis.size(); i++){
    tgkadonismacs->SetPoint(tgkadonismacs->GetN(),energyrangeKadonis.at(i),kadonisMACS.at(i));
    tgkadonismacs->SetPointError(tgkadonismacs->GetN(),0,kadonisMACSerr.at(i));
  }  
  tgexptmacs->SetLineWidth(2);
  tgexptmacs->SetMarkerStyle(21);
  tgexptmacs->SetMarkerSize(5);
  tgexptmacs->SetLineColor(kBlack);
  //tgexptmacs->SetFillColor(6);
  //tgexptmacs->SetFillColor(kBlack);
  //tgexptmacs->SetFillStyle(3005);
  tgexptmacs->SetTitle("; kT [keV]; MACS [mb]");
  tgexptmacs->GetXaxis()->CenterTitle(true);
  tgexptmacs->GetYaxis()->CenterTitle(true);
  tgendfmacs->SetMarkerStyle(20);
  tgendfmacs->SetMarkerSize(0.5);
  tgendfmacs->SetLineColor(kRed);
  tgjendlmacs->SetMarkerStyle(23);
  tgjendlmacs->SetMarkerSize(0.5);
  tgjendlmacs->SetLineColor(kBlue);
  //tgkadonismacs->SetLineColor(kGreen);
  tgkadonismacs->SetFillColor(kGreen);
  tgkadonismacs->SetFillStyle(3005);  
  c500->cd();
  tgexptmacs->Draw("AP"); //a4
  //tgendfmacs->Draw("same");
  //tgjendlmacs->Draw("same");
  //tgkadonismacs->Draw("same");*/

  cout << endl << "***************************************************************************" << endl;


  













 
  fileout->cd();

  //check cross section input plots
  histofyield->Write();
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	vhprim_yield[qvwin][barange][vmult]->Write();
      }
    }
  }
  NeutronFluxfinal->Write();
  tgNeutronFluxfinal->Write();
  NeutronFlux_pereVfinal->Write();
  transmissionfactor->Write();
  hcrosssection->Write();
  c100->Write();
  c100a->Write();
  
  histofyield_rebinned->Write();
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	vhprim_yield_rebinned[qvwin][barange][vmult]->Write();
      }
    }
  }
  NeutronFluxfinal_rebinned->Write();
  NeutronFlux_pereVfinal_rebinned->Write();

  hcrosssection_rebinned->Write();
  c100c->Write();
  c100cc->Write();
  c100d->Write();
  c100e->Write();
  hcrosssection_edges->Write();
  for(Int_t qvwin = 0; qvwin < Cd114qvaluewinlow.size(); qvwin++){
    for(Int_t barange = 0; barange < Bariumrangelow.size(); barange++){
      for(Int_t vmult = 0; vmult < Multcutlow.size(); vmult++){
	vhcrosssectionclone[qvwin][barange][vmult]->Write();
	vhcrosssection[qvwin][barange][vmult]->Write();
      }
    }
  }
  c101->Write();  
  c102->Write();
  c103->Write();
  c104->Write();
  c105->Write();
  c106->Write();
  c107->Write();
  c108->Write();
  
  c200->Write();
  c201->Write();
  c202->Write();
  c203->Write();
  c204->Write();
  c205->Write();

  c301->Write();
  c302->Write();
  c303->Write();
  c304->Write();
  c305->Write();
  c306->Write();
  
  c400->Write();
  c401->Write();
  c402->Write();
  c403->Write();

  //c500->Write();

  fileout->Write();
}
