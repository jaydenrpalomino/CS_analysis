#include "read_assay.h"


using namespace std;


void read_assay(int primary, vector<int> secondary) {
  
  int row = 4;
  int column = 8;
  Double_t full_array [4][8];
  //in assay_all.txt
  //line 1 = Cd114
  //line 2 = Cd113
  //line 3 = Cd112
  //line 4 = Pb208
  //columns: %114Cd %113Cd %112Cd %111Cd %110Cd %108Cd %106Cd %208Pb

  vector<Double_t> amt_of_sec_in_pri;

  ifstream assay_file("/home/kta38/lansce/Analysis/lansce_analysis/assay_all.txt");
  
  for(int i = 0; i < row; i ++){
    for(int j = 0; j < column; j++){
      assay_file >> full_array [i][j];
      //cout << full_array [i][j] << endl;
    }
  }
  //assay_file.close();
  //print out composition of primary target make a vector of comp of secs present
  //for (int i = 0; i < 8; i++){
  /*if(primary == 114){
      //cout<< full_array[0][i] <<endl;
      for(int j = 0; j = secondary.size(); j++){
	if(secondary[j]==113){
	  Double_t secon_in_prim = full_array[0][1];
	  amt_of_sec_in_pri.push_back(secon_in_prim);
	  //cout << "how many elements = " << amt_of_sec_in_pri[j] << endl;
	}else if(secondary[j]==112){
	  Double_t secon_in_prim = full_array[0][2];
	  amt_of_sec_in_pri.push_back(secon_in_prim);
	}else if(secondary[j]==208){
	  Double_t secon_in_prim = full_array[0][7];
	  amt_of_sec_in_pri.push_back(secon_in_prim);
	  }
      }
    }
    if(primary == 113){
      cout<< full_array[1][i] <<endl;
    }
    if(primary == 112){
      cout<< full_array[2][i] <<endl;
      }*/
}
