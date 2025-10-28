#include "subtract3D.h"
#include "efficiencyfunction.h"
#include "subtractpb.h"

using namespace std;

//vector<Double_t> subtractpb(TH3D* &hprimary_sub_pb, TH3D* &hsecondary_Pb208_sub_pb, Double_t pb_mult_lower, Double_t pb_mult_upper, Double_t ba_low, Double_t ba_high){
//vector<Double_t> subtractpb(TH3D* &hprimary_sub_pb, TH3D* &hsecondary_Pb208_sub_pb, Double_t pb_mult_lower, Double_t pb_mult_upper, Double_t ba_low, Double_t ba_high, vector<Double_t> &scaling_array, vector<Double_t> &scaling_arrayE){
void subtractpb(TH3D* &hprimary_sub_pb, TH3D* &hsecondary_Pb208_sub_pb, Double_t pb_mult_lower, Double_t pb_mult_upper, Double_t ba_low, Double_t ba_high, vector<Double_t> &scaling_array, vector<Double_t> &scaling_arrayE){

 //define histograms
  //TH2D *hprimary_sub_pb_yx, *hsecondary_Pb208_sub_pb_yx,*hprimary_afterpbsub,*hsecondary_Pb208_unscaled,*hsecondary_Pb208_scaled; 
  //TH1D *hprimary_sub_pb_yx_projy,*hprimary_afterpbsub_projy,*hprimary_afterpbsub_projx,*hsecondary_Pb208_scaled_projy,*hsecondary_Pb208_unscaled_projy;
  TH2D *hprimary_sub_pb_yx, *hsecondary_Pb208_sub_pb_yx,*hsecondary_Pb208_unscaled,*hsecondary_Pb208_scaled; 
  TH1D *hprimary_sub_pb_yx_projy,*hsecondary_Pb208_scaled_projy,*hsecondary_Pb208_unscaled_projy;

  //x-axis range for the 2D projections from the 3D histograms
  //Double_t x_low = 0.8;                       
  //Double_t x_high = 5000000.0; //was 500000.0

  //define Ba peaks projection boundaries
  //Double_t lower_bound = 5.0;                      
  //Double_t upper_bound = 400000.0;
  Double_t lower_bound = 0.005;                      
  Double_t upper_bound = 5e6;
  
  //define integration boundaries                   
  //Double_t Ba_low = 7.5;             //old window (7.5 MeV - 9.5 MeV). Changed to (7.5 MeV - 8.6 MeV) on Sep 8th 2021. New window: 4.2 MeV - 5.0 MeV
  //Double_t Ba_high = 8.6;

  //q value windows
  Double_t Cd114_low = 5.1;     //5.5;
  Double_t Cd114_high = 6.8;    //6.8;

  //TGraph *scalef_vs_

  //writing Pb scaling array to file to be used for diceinput preparation
  ofstream output_file;
  output_file.open("/home/kta38/lansce/Analysis/diceboxinput/pbdiceinput.txt",ofstream::out);
  
  cout <<"multiplicity range = " <<(pb_mult_lower-1) << " " << (pb_mult_upper-1) << ", Ba peak integration range = " << ba_low << " MeV to " << ba_high << " MeV" << endl;
  //************************************************primary************************************************* 
  hprimary_sub_pb->GetZaxis()->SetRangeUser(pb_mult_lower,pb_mult_upper);
  //hprimary_sub_pb->GetZaxis()->SetRange(pb_mult_lower,pb_mult_upper);
  hprimary_sub_pb_yx = (TH2D*)hprimary_sub_pb->Project3D("yx");

  //get the q-value window
  TAxis *EsumAxis = hprimary_sub_pb_yx->GetYaxis();
  Int_t qvaluelow = EsumAxis->FindBin(Cd114_low);
  Int_t qvaluehigh = EsumAxis->FindBin(Cd114_high);
  
  //1D proj to get the integration range
  TAxis *xaxis = hprimary_sub_pb_yx->GetXaxis();
  Int_t binx1 = xaxis->FindBin(lower_bound);
  Int_t binx2 = xaxis->FindBin(upper_bound);
  hprimary_sub_pb_yx_projy = hprimary_sub_pb_yx->ProjectionY("hprimary_sub_pb_yx_projy",binx1,binx2);

  //Select a slice of the peak in the above histogram between 8-10MeV and integrate
  TAxis *xaxis1 = hprimary_sub_pb_yx_projy->GetXaxis();
  Int_t binx3 = xaxis1->FindBin(ba_low); 
  Int_t binx4 = xaxis1->FindBin(ba_high);
  
  //ProjectionY of primary bin by bin and integrating
  vector<TH1D*> primary_hist;
  vector<Double_t> primary_array;
  vector<Double_t> primary_error_array;
  Double_t primary_integral = 0;  
  Double_t primary_error = 0;
   
  for(int i = 0; i < hprimary_sub_pb_yx->GetXaxis()->GetNbins(); i++){  
    primary_hist.push_back(hprimary_sub_pb_yx->ProjectionY(Form("primary_%d",i),i,i+1));
    //primary_integral = primary_hist[i]->Integral(binx3,binx4);
    primary_integral = primary_hist[i]->IntegralAndError(binx3,binx4, primary_error, "");
    primary_array.push_back(primary_integral);
    primary_error_array.push_back(primary_error);
    /*if(primary_error > 0){
      cout << "**** primary = " << primary_integral << ", error = " << primary_error << endl;
    }*/
    delete (hprimary_sub_pb_yx->ProjectionY(Form("primary_%d",i),i,i+1));
  }
 
  //*************************************************Pb*****************************************************
  hsecondary_Pb208_sub_pb->GetZaxis()->SetRangeUser(pb_mult_lower,pb_mult_upper);
  //hsecondary_Pb208_sub_pb->GetZaxis()->SetRange(pb_mult_lower,pb_mult_upper);
  hsecondary_Pb208_sub_pb_yx = (TH2D*)hsecondary_Pb208_sub_pb->Project3D("yx");

  //ProjectionY of Pb bin by bin and integrating
  vector<TH1D*> Pb_hist;
  vector<Double_t> Pb208_array;
  vector<Double_t> Pb208_error_array;
  Double_t Pb_integral = 0; 
  Double_t Pb_error = 0;
  
  for(int i = 0; i < hsecondary_Pb208_sub_pb_yx->GetXaxis()->GetNbins(); i++){          
    Pb_hist.push_back(hsecondary_Pb208_sub_pb_yx->ProjectionY(Form("Pb_%d",i),i,i+1));
    //Pb_integral = Pb_hist[i]->Integral(binx3,binx4);
    Pb_integral = Pb_hist[i]->IntegralAndError(binx3,binx4, Pb_error, "");
    Pb208_array.push_back(Pb_integral);
    Pb208_error_array.push_back(Pb_error);
    /*if(Pb_error > 0){
      cout << "**** secondary = " << Pb_integral << ", error = " << Pb_error << endl;
    }*/
    delete (hsecondary_Pb208_sub_pb_yx->ProjectionY(Form("Pb_%d",i),i,i+1));
  }
  
  //**************************calculate scaling factor for each bin, pass it to subtract3D.cpp******************************
  for(size_t i = 0; i < primary_array.size(); i++){
    scaling_array.push_back((Double_t)primary_array[i]/(Double_t)Pb208_array[i]);   
    scaling_arrayE.push_back(sqrt(pow(((Double_t)primary_error_array[i]/(Double_t)primary_array[i]),2)+pow(((Double_t)Pb208_error_array[i]/(Double_t)Pb208_array[i]),2)));
    
    double inf = std::numeric_limits<double>::infinity();
    //if(i <= 50){
    /*if(scaling_array[i] > 0. && scaling_array[i] < inf){
      cout << "************ " << i << ", mult " << pb_mult_lower << "-" << pb_mult_upper <<  ", prim = " << primary_array[i] << ", error = " << primary_error_array[i] << ", Pb = " << Pb208_array[i] << ", error = " << Pb208_error_array[i] << ", scale f = " << scaling_array[i] << ", error = " << scaling_arrayE[i] << endl;
      //cout << "************ " << i << ", scale factor = " << scaling_array[i] << ", error = " << scaling_arrayE[i] << endl;
    }*/
    
    /*if(pb_mult_lower > 0 && pb_mult_lower < 2 && scaling_arrayE[i] > 0){
      cout << "****** " << i << ", prim array = " << primary_array[i] << ", error = " << primary_error_array[i] << ", Pb array = " << Pb208_array[i] << ", error = " << Pb208_error_array[i] << ", scaling factor = " << scaling_array[i] << ", error = " <<  scaling_arrayE[i] << endl;
    }*/   
  }
}
