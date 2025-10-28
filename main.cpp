#include <iostream>
#include "main.h"
#include "protonscalers.h"
#include "subtract3D.h"
#include "beammonitors.h"
#include "read_assay.h"
#include "normfactor.h"
#include "subtractpb.h"
#include "transmission.h"
#include "cross_section.h"
#include "efficiencyfunction.h"

using namespace std;


int main(int argc, char* argv[]){   
  //gStyle->SetOptStat(01);
  //gStyle->SetTextFont();
  TFile *mainfout = new TFile("/data/lansce/analysis/yields/mainout.root","RECREATE");
  cout << endl << endl << "******************** READING IN HISTOGRAMS  *************************" << endl << endl;

  //first argument given on command line is an integer for the Cadmium isotope we want to use as the primary analysis
  //All other arguments will be used for subtraction from the primary analysis isotope
  if(argc < 3){
    cout << "Proper usage is: ./LANSCE_ANALYSIS # # # ... (at least 2 arguments required)" << endl;
    exit(-1);
  }
  
  //read in primary isotope number
  int primary = atoi(argv[1]); 
  //vector for secondary isotope numbers
  vector<int> secondary;

  cout << "primary analysis nucleus (Cd isotope) = " << primary << endl;
  
  //read in secondary isotopes
  for(int i = 2; i < argc; i++){
    secondary.push_back(atoi(argv[i]));
  }
  //print out secondary isotopes
  for(int i = 0; i < secondary.size(); i++){
    cout << "secondary analysis nucleus (Cd isotope) = " << secondary[i] << endl;
  }
  
  //histograms
  TH3D *Cd114_En_Etot_Mcl,*Cd113_En_Etot_Mcl,*Cd112_En_Etot_Mcl,*Cd111_En_Etot_Mcl,*Cd110_En_Etot_Mcl,*Pb208_En_Etot_Mcl;
  TH1D *histofyield,*histofyield_rebinned,*histofrawprim1D,*histofrawprim1D_rebinned,*NeutronFlux_pereVfinal,*NeutronFluxfinal,*NeutronFlux_pereVfinal_rebinned,*NeutronFluxfinal_rebinned;

  //3D vector of yield  
  vector<vector<vector<TH1D*>>> vhprim_yield,vhprim_yield_rebinned;

  //read in the primary 3D histogram and store it in the first element of hist3D 
  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018.root";
    string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018.root";
    string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018.root";
    string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  
    string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  
    string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_all_2018.root";*/

  /*string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
    string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
    string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";
    string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  //10 ns CW
    string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  //10 ns CW
    string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_5ns_CW_0ns_CBT_0ns_DEBT_all2018data_04272022.root";*/

  string Cd114_filepath = "/data/lansce/analysis/summed_files/Sum_114Cd_all_2018_threshold_180keV.root";
  string Cd113_filepath = "/data/lansce/analysis/summed_files/Sum_113Cd_all_2018_threshold_180keV.root";
  string Cd112_filepath = "/data/lansce/analysis/summed_files/Sum_112Cd_all_2018_threshold_180keV.root";
  string Cd111_filepath = "/data/lansce/analysis/summed_files/Sum_111Cd_all_2019.root";  //10 ns CW
  string Cd110_filepath = "/data/lansce/analysis/summed_files/Sum_110Cd_all_2019.root";  //10 ns CW
  string Pb208_filepath = "/data/lansce/analysis/summed_files/Sum_208Pb_all_2018_threshold_180keV.root";

  
  TFile *primary_file;
  vector<TFile*> secondary_file;
  if(primary == 114){
    primary_file = new TFile(Cd114_filepath.c_str());
  }else if(primary == 113){
    primary_file = new TFile(Cd113_filepath.c_str());
  }else if(primary == 112){
    primary_file = new TFile(Cd112_filepath.c_str());
  }else if(primary == 111){
    primary_file = new TFile(Cd111_filepath.c_str());
  }else if(primary == 110){
    primary_file = new TFile(Cd110_filepath.c_str());
  }else{
    cout << "Invalid primary nucleus!!! Currently we support 114, 113, 112, 111 or 110" << endl;
    exit(1);
  }

  //read in the secondary
  for(int i = 0; i < secondary.size(); i++){
    if(secondary[i] == 114){
      TFile *secondary_file_temp = new TFile(Cd114_filepath.c_str());
      secondary_file.push_back(secondary_file_temp);
    }else if(secondary[i] == 113){
      TFile *secondary_file_temp = new TFile(Cd113_filepath.c_str());
      secondary_file.push_back(secondary_file_temp);
    }else if(secondary[i] == 112){
      TFile *secondary_file_temp = new TFile(Cd112_filepath.c_str());
      secondary_file.push_back(secondary_file_temp);
    }else if(secondary[i] == 111){
      TFile *secondary_file_temp = new TFile(Cd111_filepath.c_str());
      secondary_file.push_back(secondary_file_temp);
    }else if(secondary[i] == 110){
      TFile *secondary_file_temp = new TFile(Cd110_filepath.c_str());
      secondary_file.push_back(secondary_file_temp);
    }else if(secondary[i] == 208){
      TFile *secondary_file_temp = new TFile(Pb208_filepath.c_str());
      secondary_file.push_back(secondary_file_temp);
    }else{
      cout << "Invalid secondary nucleus!!! Currently we support 114, 113, 112, 111 or 110 or 208" << endl;
      exit(1);
    }
  }

  //get primary 3d histogram
  TH3D* hist3D_primary;
  if(primary == 114){
    hist3D_primary  = (TH3D*)primary_file->Get("En_Etot_Mcl");
  }else if(primary == 113){
    hist3D_primary  = (TH3D*)primary_file->Get("En_Etot_Mcl");
  }else if(primary == 112){
    hist3D_primary  = (TH3D*)primary_file->Get("En_Etot_Mcl");
  }else if(primary == 111){
    hist3D_primary  = (TH3D*)primary_file->Get("En_Etot_Mcl");
  }else if(primary == 110){
    hist3D_primary  = (TH3D*)primary_file->Get("En_Etot_Mcl");
  }
  cout << "primary 3D histogram Cd = " << primary << " is loaded " << endl;


  //get secondary 3d histograms
  vector<TH3D*> hist3D_secondary;
  for(int i = 0; i < secondary.size(); i++){
    if(secondary[i] == 114){
      Cd114_En_Etot_Mcl  = (TH3D*)secondary_file[i]->Get("En_Etot_Mcl");
      hist3D_secondary.push_back(Cd114_En_Etot_Mcl);      
    }else if(secondary[i] == 113){
      Cd113_En_Etot_Mcl  = (TH3D*)secondary_file[i]->Get("En_Etot_Mcl");
      hist3D_secondary.push_back(Cd113_En_Etot_Mcl);     
    }else if(secondary[i] == 112){
      Cd112_En_Etot_Mcl  = (TH3D*)secondary_file[i]->Get("En_Etot_Mcl");
      hist3D_secondary.push_back(Cd112_En_Etot_Mcl);
    }else if(secondary[i] == 111){
      Cd111_En_Etot_Mcl  = (TH3D*)secondary_file[i]->Get("En_Etot_Mcl");
      hist3D_secondary.push_back(Cd111_En_Etot_Mcl);
    }else if(secondary[i] == 110){
      Cd110_En_Etot_Mcl  = (TH3D*)secondary_file[i]->Get("En_Etot_Mcl");
      hist3D_secondary.push_back(Cd110_En_Etot_Mcl);
    }else if(secondary[i] == 208){
      Pb208_En_Etot_Mcl  = (TH3D*)secondary_file[i]->Get("En_Etot_Mcl");
      hist3D_secondary.push_back(Pb208_En_Etot_Mcl);
    }
    cout << "secondary 3D histogram Cd = " << secondary[i]  << " is loaded " << endl;
  }
  
  cout << endl << "Beginning Analysis" << endl;
  
  //passing threshold runs vector to protonscaler
  vector<int> threshold_runs;
  vector<Double_t> ratios;
  for (int i = 0; i < secondary.size(); i++){
    ratios.push_back(protonscalers(primary,secondary[i]));
  }  

  //feed assay function
  read_assay(primary,secondary);

  //normfactor
  vector<Double_t> normfactors;
  for (int i = 0; i < secondary.size(); i++){
    normfactors.push_back(normfactor(primary,secondary[i]));
  }

  //now do the subtraction of contaminants
  Double_t kappa, kappa_uncertainty, numofatoms_Cd114, numofatoms_Cd114uncertainty;
  vector<Double_t> Cd114qvaluewinlow,Cd114qvaluewinhigh,Bariumrangelow,Bariumrangehigh;
  vector<Int_t> Multcutlow, Multcuthigh; 
  subtract3D(hist3D_primary, hist3D_secondary, primary, secondary, ratios, normfactors,histofyield,vhprim_yield,histofrawprim1D,histofyield_rebinned,vhprim_yield_rebinned,histofrawprim1D_rebinned,kappa,kappa_uncertainty,numofatoms_Cd114,numofatoms_Cd114uncertainty,Cd114qvaluewinlow,Cd114qvaluewinhigh,Bariumrangelow,Bariumrangehigh,Multcutlow,Multcuthigh);
  
  //beammonitors
  TGraphErrors *tgNeutronFluxfinal = new TGraphErrors();
  beammonitors(primary,NeutronFluxfinal,NeutronFlux_pereVfinal,tgNeutronFluxfinal,NeutronFlux_pereVfinal_rebinned,NeutronFluxfinal_rebinned);
  
  //transmission
  TGraphErrors *transmissionfactor = new TGraphErrors(); 
  TGraphErrors *transmissionfactor_rebinned = new TGraphErrors();
  transmission(primary,transmissionfactor,transmissionfactor_rebinned); 
   
  //efficiency
  Double_t efficiency, effuncertaintylow, effuncertaintyhigh;
  efficiencyfunction(efficiency, effuncertaintylow, effuncertaintyhigh);

  //cross section
  cross_section(histofyield,vhprim_yield,histofrawprim1D,histofyield_rebinned,vhprim_yield_rebinned,histofrawprim1D_rebinned,NeutronFluxfinal,NeutronFlux_pereVfinal,tgNeutronFluxfinal,NeutronFlux_pereVfinal_rebinned,NeutronFluxfinal_rebinned,transmissionfactor,transmissionfactor_rebinned,kappa,kappa_uncertainty,numofatoms_Cd114,numofatoms_Cd114uncertainty,efficiency,effuncertaintylow,effuncertaintyhigh,Cd114qvaluewinlow,Cd114qvaluewinhigh,Bariumrangelow,Bariumrangehigh,Multcutlow,Multcuthigh);











  cout << "In main: kappa = " << kappa << ", kappa uncertainty = " << kappa_uncertainty << ", numofatoms_Cd114 = " << numofatoms_Cd114 << ", numofatoms_Cd114 uncertainty = " << numofatoms_Cd114uncertainty << ", efficiency = " << efficiency << ", efficiency_uncertainty low = " << effuncertaintylow << ", efficiency_uncertainty high = " << effuncertaintyhigh << endl << endl;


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










  

  mainfout->cd();

  hist3D_primary->Write();
  histofrawprim1D->Write();
  histofyield->Write();
  NeutronFluxfinal->Write("NeutronFlux");
  NeutronFlux_pereVfinal->Write("NeutronFlux_per_eV");
  transmissionfactor->Write();  

  for(Int_t qvwin = 0; qvwin < vhprim_yield.size(); qvwin++){
    for(Int_t barange = 0; barange < vhprim_yield[0].size(); barange++){
      for(Int_t vmult = 0; vmult < vhprim_yield[0][0].size(); vmult++){
	vhprim_yield[qvwin][barange][vmult]->Write();
      }
    }
  }
  
  transmissionfactor_rebinned->Write();


  mainfout->Write();
  return 0;
}
