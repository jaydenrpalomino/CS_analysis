#include "protonscalers.h"


using namespace std;


Double_t protonscalers(int primary, int secondary){
  
  //string pathtofile = "/data/lansce/7862-A/analysis/stage1_root/";
  //string pathtofile = "/data/lansce/analysis/stage1_root/";
  string pathtofile = "/data2/lansce/analysis/stage0_root/";
  std:: string infile;
  
  //define ran ranges
  /*/vector<int> startrun_114Cd = {108038};
  //vector<int> endrun_114Cd = {108040};
  vector<int> startrun_114Cd = {108038,108255,108588}; ///actual runs
  vector<int> endrun_114Cd = {108122,108474,108772};
  
  //vector<int> startrun_113Cd = {108123};
  //vector<int> endrun_113Cd = {108125};
  vector<int> startrun_113Cd = {108123};
  vector<int> endrun_113Cd = {108179};

  //vector<int> startrun_112Cd = {108180};
  //vector<int> endrun_112Cd = {108182};
  vector<int> startrun_112Cd = {108180};
  vector<int> endrun_112Cd = {108254};

  vector<int> startrun_111Cd = {116416};
  vector<int> endrun_111Cd = {116444};

  vector<int> startrun_110Cd = {116388};
  vector<int> endrun_110Cd = {116415};

  //vector<int> startrun_208Pb = {107992};
  //vector<int> endrun_208Pb = {107994};
  vector<int> startrun_208Pb = {107991,108475};
  vector<int> endrun_208Pb = {108027,108561};

  //vector<int> startrun_114Cd = {108038};                          //few 2018                      //Cd 114
  //vector<int> endrun_114Cd = {108040};                            //few 2018
  //vector<int> startrun_114Cd = {108038,108255,108588};            //all 2018 data
  //vector<int> endrun_114Cd = {108122,108474,108772};              //all 2018 data
  //vector<int> startrun_114Cd = {116501};                          //all 2019 data
  //vector<int> endrun_114Cd = {116542};                            //all 2019 data
  //vector<int> startrun_114Cd = {108038,108255,108588,116501};     //all 2018 && 2019 data
  //vector<int> endrun_114Cd = {108122,108474,108772,116542};       //all 2018 && 2019 data
  vector<int> startrun_114Cd = {108038,108256,108589,116502,116524};     //all 2018 && 2019 data
  vector<int> endrun_114Cd = {108121,108473,108771,116522,116541};       //all 2018 && 2019 data

  //vector<int> startrun_113Cd = {108123};                           //few 2018                    //cd 113
  //vector<int> endrun_113Cd = {108125};                             //few 2018
  //vector<int> startrun_113Cd = {108123};                             //all 2018 data
  //vector<int> endrun_113Cd = {108179};                               //all 2018 data
  //vector<int> startrun_113Cd = {116487};                           //all 2019 data
  //vector<int> endrun_113Cd = {116500};                             //all 2019 data
  //vector<int> startrun_113Cd = {108123,116487};                    //all 2018 && 2019 data
  //vector<int> endrun_113Cd = {108179,116500};                      //all 2018 && 2019 data
  vector<int> startrun_113Cd = {108124,116488};                    //all 2018 && 2019 data
  vector<int> endrun_113Cd = {108178,116499};                      //all 2018 && 2019 data

  //vector<int> startrun_112Cd = {108180};                           //few 2018                    //cd 112
  //vector<int> endrun_112Cd = {108182};                             //few 2018
  //vector<int> startrun_112Cd = {108180};                             //all 2018 data 
  //vector<int> endrun_112Cd = {108254};                               //all 2018 data
  //vector<int> startrun_112Cd = {116268,116445};                    //all 2019 data               
  //vector<int> endrun_112Cd = {116362,116486};                      //all 2019 data
  //vector<int> startrun_112Cd = {108180,116268,116445};             //all 2018 && 2019 data
  //vector<int> endrun_112Cd = {108254,116362,116486};               //all 2018 && 2019 data
  vector<int> startrun_112Cd = {108181,116269,116446};             //all 2018 && 2019 data
  vector<int> endrun_112Cd = {108253,116361,116485};               //all 2018 && 2019 data

  vector<int> startrun_111Cd = {116417,116615};                      //2019 data                   //cd 111
  vector<int> endrun_111Cd = {116443,116631};                        //2019 data

  vector<int> startrun_110Cd = {116389,116586};                      //2019 data                   //cd 110
  vector<int> endrun_110Cd = {116414,116603};                        //2019 data

  //vector<int> startrun_208Pb = {107992};                           //few 2018                    //Pb 208
  //vector<int> endrun_208Pb = {107994};                             //few 2018
  //vector<int> startrun_208Pb = {107991,108475};                      //all 2018 data
  //vector<int> endrun_208Pb = {108027,108561};                        //all 2018 data
  //vector<int> startrun_208Pb = {114127,115834};                    //all 2019 data
  //vector<int> endrun_208Pb = {114179,115884};                      //all 2019 data
  //vector<int> startrun_208Pb = {107991,108475,114127,115834};      //all 2018 && 2019 data
  //vector<int> endrun_208Pb = {108027,108561,114179,115884};        //all 2018 && 2019 data
  vector<int> startrun_208Pb = {107992,108476,114128,115835};      //all 2018 && 2019 data
  vector<int> endrun_208Pb = {108026,108560,114178,115883};        //all 2018 && 2019 data*/



  vector<int> startrun_114Cd = {108038,108256,108589};                 //all 2018 data                //Cd 114
  vector<int> endrun_114Cd = {108121,108473,108771};                   //all 2018 data
  //vector<int> startrun_114Cd = {116502,116524};                          //all 2019 data
  //vector<int> endrun_114Cd = {116522,116541};                            //all 2019 data
  //vector<int> startrun_114Cd = {108038,108256,108589,116502,116524};     //all 2018 && 2019 data
  //vector<int> endrun_114Cd = {108121,108473,108771,116522,116541};       //all 2018 && 2019 data
  //vector<int> startrun_114Cd = {108038};                                   
  //vector<int> endrun_114Cd = {108058};
  //vector<int> startrun_114Cd = {116502};                                   
  //vector<int> endrun_114Cd = {116522};
  

  vector<int> startrun_113Cd = {108124};                             //all 2018 data                 //Cd 113
  vector<int> endrun_113Cd = {108178};                               //all 2018 data
  //vector<int> startrun_113Cd = {116488};                               //all 2019 data
  //vector<int> endrun_113Cd = {116499};                                 //all 2019 data
  //vector<int> startrun_113Cd = {108124,116488};                      //all 2018 && 2019 data
  //vector<int> endrun_113Cd = {108178,116499};                        //all 2018 && 2019 data
  //vector<int> startrun_113Cd = {108124}; 
  //vector<int> endrun_113Cd = {108144}; 
  //vector<int> startrun_113Cd = {116488}; 
  //vector<int> endrun_113Cd = {116499};

  vector<int> startrun_112Cd = {108181};                             //all 2018 data                 //Cd 112
  vector<int> endrun_112Cd = {108253};                               //all 2018 data
  //vector<int> startrun_112Cd = {108180};                             //all 2018 data                 ends kept
  //vector<int> endrun_112Cd = {108254};                               //all 2018 data                 ends kept
  //vector<int> startrun_112Cd = {116269,116446};                      //all 2019 data               
  //vector<int> endrun_112Cd = {116361,116485};                        //all 2019 data
  //vector<int> startrun_112Cd = {116268,116445};                        //all 2019 data                 ends kept            
  //vector<int> endrun_112Cd = {116362,116486};                          //all 2019 data                 ends kept
  //vector<int> startrun_112Cd = {108181,116269,116446};               //all 2018 && 2019 data
  //vector<int> endrun_112Cd = {108253,116361,116485};                 //all 2018 && 2019 data
  //vector<int> startrun_112Cd = {108181};
  //vector<int> endrun_112Cd = {108201};
  //vector<int> startrun_112Cd = {116446};
  //vector<int> endrun_112Cd = {116466};

  vector<int> startrun_111Cd = {116417,116615};                        //2019 data                     //cd 111
  vector<int> endrun_111Cd = {116443,116631};                          //2019 data

  vector<int> startrun_110Cd = {116389,116586};                        //2019 data                     //cd 110
  vector<int> endrun_110Cd = {116414,116603};                          //2019 data

  vector<int> startrun_208Pb = {107992,108476};                      //all 2018 data
  vector<int> endrun_208Pb = {108026,108560};                        //all 2018 data
  //vector<int> startrun_208Pb = {114128,115835};                        //all 2019 data
  //vector<int> endrun_208Pb = {114178,115883};                          //all 2019 data
  //vector<int> startrun_208Pb = {107992,108476,114128,115835};        //all 2018 && 2019 data
  //vector<int> endrun_208Pb = {108026,108560,114178,115883};          //all 2018 && 2019 data
  //vector<int> startrun_208Pb = {108476}; 
  //vector<int> endrun_208Pb = {108496};
  //vector<int> startrun_208Pb = {115835}; 
  //vector<int> endrun_208Pb = {115855};

  //define test parameters
  long primary_proton_scaler_total = 0;
  long primary_proton_scaler = 0;
  long secondary_proton_scaler_total = 0;
  long secondary_proton_scaler = 0;
  
  Double_t ratio = 0;

  int count_threshold = 1000000;
    
  //Cd114
  if(primary == 114 || secondary == 114){
    //cout << "primary or secondary = 114" << endl;
    for(int j = 0; j < startrun_114Cd.size(); j++){
      for(int i = startrun_114Cd[j]; i <= endrun_114Cd[j]; i++){
	
	//infile=pathtofile+"Stage1_Histograms_Run_"+i+"_5ns_CW_0ns_CBT_0ns_DEBT.root";
	infile=pathtofile+"Stage0_Histograms_Run_"+i+"_500ns_CW_0ns_CBT_0ns_DEBT.root";
	TFile* rootfiles = TFile::Open(infile.c_str());
	TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
	if(primary == 114){
	  //cout << "primary is 114" << endl;
	  
	  primary_proton_scaler = hScaler->GetBinContent(6);
	  if(primary_proton_scaler >= count_threshold){
	    primary_proton_scaler_total += primary_proton_scaler;
	    //threshold_runs->push_back(i);
	    //cout << "threshold runs = " << i << endl;
	    //cout << "primary_proton_scaler_total = " << primary_proton_scaler_total << endl;
	  }
	  //cout << "primary_proton_scaler_total =" << primary_proton_scaler_total << endl;
	}
	if(secondary == 114){
	  //cout << "secondary is 114" << endl;
	  
	  secondary_proton_scaler = hScaler->GetBinContent(6);
	  if(secondary_proton_scaler >= count_threshold){
	    secondary_proton_scaler_total += secondary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "secondary_proton_scaler_total =" << secondary_proton_scaler_total << endl;
	}
	rootfiles->Close();
      }
    }
  }//Cd113
  if(primary == 113 || secondary == 113){
    //cout << "primary or secondary = 113" << endl;
    for(int j = 0; j < startrun_113Cd.size(); j++){
      for(int i = startrun_113Cd[j]; i <= endrun_113Cd[j]; i++){
	
	//infile=pathtofile+"Stage1_Histograms_Run_"+i+"_5ns_CW_0ns_CBT_0ns_DEBT.root";
	infile=pathtofile+"Stage0_Histograms_Run_"+i+"_500ns_CW_0ns_CBT_0ns_DEBT.root";
	TFile* rootfiles = TFile::Open(infile.c_str());
	TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
	if(primary == 113){
	  //cout << "primary is 113" << endl;
	  primary_proton_scaler = hScaler->GetBinContent(6);
	  if(primary_proton_scaler >= count_threshold){
	    primary_proton_scaler_total += primary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "primary_proton_scaler_total =" << primary_proton_scaler_total << endl;
	}
	if(secondary ==113){
	  //cout << "scondary is 113" << endl;
	  secondary_proton_scaler = hScaler->GetBinContent(6);
	  if(secondary_proton_scaler >= count_threshold){
	    secondary_proton_scaler_total += secondary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "secondary_proton_scaler_total =" << secondary_proton_scaler_total << endl;
	}
	rootfiles->Close();
      }
    }
  }
  if(primary == 112 || secondary == 112){
    //cout << "Primary or secondary = 112" << endl;
    for(int j = 0; j < startrun_112Cd.size(); j++){
      for(int i = startrun_112Cd[j]; i <= endrun_112Cd[j]; i++){
	
	//infile=pathtofile+"Stage1_Histograms_Run_"+i+"_5ns_CW_0ns_CBT_0ns_DEBT.root";
	infile=pathtofile+"Stage0_Histograms_Run_"+i+"_500ns_CW_0ns_CBT_0ns_DEBT.root";
	TFile* rootfiles = TFile::Open(infile.c_str());
	TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
	if(primary == 112){
	  //cout << "Primary is 112" << endl;
	  primary_proton_scaler = hScaler->GetBinContent(6);
	  if(primary_proton_scaler >= 40000000){
	    primary_proton_scaler_total += primary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "primary_proton_scaler_total =" << primary_proton_scaler_total << endl;
	}
	if(secondary ==112){
	  //cout << "secondary is 112" << endl;
	  secondary_proton_scaler = hScaler->GetBinContent(6);
	  //cout << "prot scal 112 = " <<  secondary_proton_scaler << endl;
	  if(secondary_proton_scaler >= count_threshold){
	    secondary_proton_scaler_total += secondary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "secondary_proton_scaler_total =" << secondary_proton_scaler_total << endl;
	}
	rootfiles->Close();
      }
    }
  }
  if(primary == 111 || secondary == 111){
    //cout << "Primary or secondary = 111" << endl;
    for(int j = 0; j < startrun_111Cd.size(); j++){
      for(int i = startrun_111Cd[j]; i <= endrun_111Cd[j]; i++){
	
	//infile=pathtofile+"Stage1_Histograms_Run_"+i+"_5ns_CW_0ns_CBT_0ns_DEBT.root";
	infile=pathtofile+"Stage0_Histograms_Run_"+i+"_500ns_CW_0ns_CBT_0ns_DEBT.root";
	TFile* rootfiles = TFile::Open(infile.c_str());
	TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
	if(primary == 111){
	  //cout << "Primary is 111" << endl;
	  primary_proton_scaler = hScaler->GetBinContent(6);
	  if(primary_proton_scaler >= 40000000){
	    primary_proton_scaler_total += primary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "primary_proton_scaler_total =" << primary_proton_scaler_total << endl;
	}
	if(secondary ==111){
	  //cout << "secondary is 111" << endl;
	  secondary_proton_scaler = hScaler->GetBinContent(6);
	  //cout << "prot scal 111 = " <<  secondary_proton_scaler << endl;
	  if(secondary_proton_scaler >= count_threshold){
	    secondary_proton_scaler_total += secondary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "secondary_proton_scaler_total =" << secondary_proton_scaler_total << endl;
	}
	rootfiles->Close();
      }
    }
  }
  if(primary == 110 || secondary == 110){
    //cout << "Primary or secondary = 110" << endl;
    for(int j = 0; j < startrun_110Cd.size(); j++){
      for(int i = startrun_110Cd[j]; i <= endrun_110Cd[j]; i++){
	
	//infile=pathtofile+"Stage1_Histograms_Run_"+i+"_5ns_CW_0ns_CBT_0ns_DEBT.root";
	infile=pathtofile+"Stage0_Histograms_Run_"+i+"_500ns_CW_0ns_CBT_0ns_DEBT.root";
	TFile* rootfiles = TFile::Open(infile.c_str());
	TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
	if(primary == 110){
	  //cout << "Primary is 110" << endl;
	  primary_proton_scaler = hScaler->GetBinContent(6);
	  if(primary_proton_scaler >= 40000000){
	    primary_proton_scaler_total += primary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "primary_proton_scaler_total =" << primary_proton_scaler_total << endl;
	}
	if(secondary ==110){
	  //cout << "secondary is 110" << endl;
	  secondary_proton_scaler = hScaler->GetBinContent(6);
	  //cout << "prot scal 110 = " <<  secondary_proton_scaler << endl;
	  if(secondary_proton_scaler >= count_threshold){
	    secondary_proton_scaler_total += secondary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "secondary_proton_scaler_total =" << secondary_proton_scaler_total << endl;
	}
	rootfiles->Close();
      }
    }
  }
  if(primary == 208 || secondary == 208){
    //cout << "primary or secondary = 208" << endl;
    for(int j = 0; j < startrun_208Pb.size(); j++){
      for(int i = startrun_208Pb[j]; i <= endrun_208Pb[j]; i++){
	
	//infile=pathtofile+"Stage1_Histograms_Run_"+i+"_5ns_CW_0ns_CBT_0ns_DEBT.root";
	infile=pathtofile+"Stage0_Histograms_Run_"+i+"_500ns_CW_0ns_CBT_0ns_DEBT.root";
	TFile* rootfiles = TFile::Open(infile.c_str());
	TH1D* hScaler = (TH1D*)rootfiles->Get("Scalers");
	if(primary == 208){
	  //cout << "primary is 208" << endl;
	  primary_proton_scaler = hScaler->GetBinContent(6);
	  if(primary_proton_scaler >= count_threshold){
	    primary_proton_scaler_total += primary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "primary_proton_scaler_total =" << primary_proton_scaler_total << endl;
	}
	if(secondary ==208){
	  //cout << "secondary is 208" << endl;
	  secondary_proton_scaler = hScaler->GetBinContent(6);
	  if(secondary_proton_scaler >= count_threshold){
	    secondary_proton_scaler_total += secondary_proton_scaler;
	    //threshold_runs->push_back(i);
	  }
	  //cout << "secondary_proton_scaler_total =" << secondary_proton_scaler_total << endl;
	}
	rootfiles->Close();
      }
    }
  }
  
  //cout << "Number of runs that meet threshold = " << threshold_runs->size() << endl;
  //cout << "primary_proton_scaler_total = " << primary_proton_scaler_total << " " << "secondary_proton_scaler_total = " << secondary_proton_scaler_total << endl;
  
  ratio = (Double_t)primary_proton_scaler_total/secondary_proton_scaler_total;
  
  return ratio;

 
 
}
