#include "TCanvas.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFile.h"
#include "TROOT.h"
#include <iostream>
#include <cmath>
#include <TH3.h>
#include <TH2.h>
#include <TH1.h>
#include <TStyle.h>
#include <TLegend.h>
#include <vector>
#include <string>
#include <cmath> // For sqrt


using namespace std;

TH1D* experimentalHistogram = nullptr; // Global pointer for the experimental histogram used in the fit function

// Constants for TOF background regions in nanoseconds (ns)
//const Int_t BACKGROUND_LOW_1 = 554500;
//const Int_t BACKGROUND_HIGH_1 = 590512;
//const Int_t BACKGROUND_LOW_2 = 734579;
//const Int_t BACKGROUND_HIGH_2 = 770596;

// First one
//const Int_t BACKGROUND_LOW_1 = 567500;
//const Int_t BACKGROUND_HIGH_1 = 600000;
//const Int_t BACKGROUND_LOW_2 = 730000;
//const Int_t BACKGROUND_HIGH_2 = 762500;

// NEW ONE  (trying!)
const Int_t BACKGROUND_LOW_1 = 555000;
const Int_t BACKGROUND_HIGH_1 = 590000;
const Int_t BACKGROUND_LOW_2 = 730000;
const Int_t BACKGROUND_HIGH_2 = 765000;

Bool_t reject;
Double_t fit_func(Double_t *x, Double_t *par){
  if(reject && x[0] > BACKGROUND_HIGH_1 && x[0] < BACKGROUND_LOW_2){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1]*x[0];
}

// Conversion constants for TOF to En
const Double_t massOfNeutron = 939.565413e6;  // neutron mass in eV/c^2
const Double_t danceFlightPath = 20.234;      // flight path in meters
const Double_t speedOfLight = 2.99792458e8;   // speed of light in m/s

Double_t tof2En(Double_t tof) {
    if (tof <= 0) {
        cout << "Warning: TOF value is zero or negative (" << tof << "). Returning 0 for En." << endl;
        return 0;  // Or another default value
    }
    return (0.5 * massOfNeutron * danceFlightPath * danceFlightPath) /
           ((tof / 1e9) * (tof / 1e9) * (speedOfLight * speedOfLight));
}

//convert En to TOF
Double_t En2tof(Double_t En1){
  //TOF = sqrt((0.5 * massofneutron * DANCE_flightpath * DANCE_flightpath)/(En1 * speedoflight * speedoflight))*1e9;
  return sqrt((0.5 * 939.565413e6 * 20.234 * 20.234)/(En1 * 2.99792458e8 * 2.99792458e8))*1e9;
}


// Custom fit function for ENDF scaling
Double_t CustomFitFunction(Double_t* x, Double_t* par) {
    Double_t energy = x[0];
    Int_t bin = experimentalHistogram->FindBin(energy);
    Double_t experimentalValue = experimentalHistogram->GetBinContent(bin);

    return par[0] * experimentalValue;
}

// Calculate normalization factor
void CalculateNormalization(Double_t scaleFactor) {
    const Double_t density_Au = 19.32;          // g/cm^3
    const Double_t thickness_Au = 4.925e-5;     // cm
    const Double_t molarMass_Au = 196.9665690;  // g/mol
    const Double_t avogadro = 6.02214076e23;
    Double_t N_Au = (density_Au * thickness_Au / molarMass_Au) * avogadro;
    Double_t kappa = scaleFactor / N_Au;
// It could be defined as scale factor = 1 / (kappa*N_Au)  *** make sure later!!
    cout << "Normalization Factor (kappa): " << kappa << endl;
}


//
// Fit ENDF data to experimental data
void FitENDFToExperimental(TGraph* endfGraph, TH1D* hist, Double_t fitMin, Double_t fitMax) {
    experimentalHistogram = hist;
    TF1* fitFunction = new TF1("fitFunction", CustomFitFunction, fitMin, fitMax, 1);
    fitFunction->SetParameter(0, 0.5);  // Initial guess for scaling
    fitFunction->SetLineColor(0);  // Set the line color to "none"
    fitFunction->SetLineWidth(0);  // Set the line width to 0
    
    endfGraph->Fit("fitFunction", "R");
    Double_t scaleFactor = fitFunction->GetParameter(0);
    cout << "Scaling Factor: " << scaleFactor << endl;

//    scaleFactor = 0.0293;
    
    // Clone the histogram for scaling
    TH1D* scaledHist = (TH1D*)hist->Clone("scaledHist");
    scaledHist->Scale(scaleFactor);

    TCanvas* canvas = new TCanvas("FitResult", "Fit Result", 800, 600);
    canvas->Clear();  // Clear any previously drawn objects
    
    
//    scaledHist->SetLineColor(0);        // Disable line color (set to none)
//    scaledHist->SetLineWidth(0);        // Remove line width
//    scaledHist->SetFillStyle(0);        // Disable any fill style
    scaledHist->SetMarkerStyle(20);     // Choose a marker style (e.g., 20 = filled circle)
    scaledHist->SetMarkerSize(1.0);     // Adjust marker size as needed
    scaledHist->SetMarkerColor(kRed);   // Set marker color

    scaledHist->Draw();  // Draw only points

    endfGraph->SetMarkerSize(4.0);     // Adjust marker size as needed
    endfGraph->SetLineColor(kBlack);
    endfGraph->Draw("L SAME");
    canvas->SetLogy();
    canvas->Update();

    CalculateNormalization(scaleFactor);
}


// Define range for Esum bins
const Double_t ESUM_MIN = 0.0;
const Double_t ESUM_MAX = 7.0;

void Au_TOF_analysis() {
    // Open the input ROOT file and retrieve the 3D histogram
    const char* input_file = "Au-summedHistograms_TOF.root";
    const char* Au_En_file = "Au-summedHistograms.root";
    const char* output_file = "Au_TOF_Background_Subtracted_Output_per_Esum.root";
    const char* endf_file = "ENDF_Au197_capture_broadened.txt";

    TFile *file = TFile::Open(input_file, "READ");
    TH3F *hAu_TOF3D = (TH3F*)file->Get("TOF_Etot_Mcl");

    TFile *file_En = TFile::Open(Au_En_file, "READ");
    TH3F *hAu_En3D = (TH3F*)file_En->Get("En_Esum_Mcl");

    
    // Get the number of Esum bins and limit to the specified range
    int numEsumBins = hAu_TOF3D->GetNbinsY();
    int LOWER_ESUM_BIN = hAu_TOF3D->GetYaxis()->FindBin(ESUM_MIN);
    int UPPER_ESUM_BIN = hAu_TOF3D->GetYaxis()->FindBin(ESUM_MAX);

    
    // Initialize cumulative histograms
    TH1D *hist_CumulativeBackgroundSubtracted = (TH1D*)hAu_TOF3D->ProjectionX("hist_CumulativeBackgroundSubtracted");
    hist_CumulativeBackgroundSubtracted->SetDirectory(0);
    hist_CumulativeBackgroundSubtracted->Reset(); // Clear contents for cumulative addition
  
    TH2D *hAu_Esum_vs_En = (TH2D*)hAu_En3D->Project3D("yx");
    TH1D *hist_En = (TH1D*)hAu_Esum_vs_En->ProjectionX("hist_En",LOWER_ESUM_BIN,UPPER_ESUM_BIN);
//    TH1D *hist_En = (TH1D*)hAu_En3D->Project3D("x");
    hist_En->SetDirectory(0);
    hist_En->Reset();  // Reset the histogram for clean filling

    TH1D *hist_CumulativeOriginal = (TH1D*)hAu_TOF3D->Project3D("x");
    hist_CumulativeOriginal->SetDirectory(0);

    // Loop over each Esum bin within specified range
    for (int esumBin = LOWER_ESUM_BIN; esumBin <= UPPER_ESUM_BIN; ++esumBin) {
        // Project TOF for the current Esum bin
        TH1D *hist_Original = hAu_TOF3D->ProjectionX(Form("hist_Original_EsumBin_%d", esumBin), esumBin, esumBin);
        hist_Original->SetDirectory(0);

        // Clone to create a background-subtracted histogram for the current Esum bin
        TH1D *hist_BackgroundSubtracted = (TH1D*)hist_Original->Clone(Form("hist_BackgroundSubtracted_EsumBin_%d", esumBin));
        hist_BackgroundSubtracted->Reset();

        

        // Define the linear fit function for the background
        TF1 *tofbgnd = new TF1(Form("tofbgnd_EsumBin_%d", esumBin), fit_func, BACKGROUND_LOW_1, BACKGROUND_HIGH_2, 2);
        tofbgnd->SetParameters(50, -0.00001); // Initial parameters for the fit

        // Set up rejection logic for excluding the peak region
        reject = kTRUE; // This should correspond to your rejection function implementation
        hist_Original->Fit(tofbgnd, "EFR0Q"); // Perform the fit
        reject = kFALSE;

        // Store the slope and intercept from the fit
        Double_t slope = tofbgnd->GetParameter(1);     // Slope (p1)
        Double_t intercept = tofbgnd->GetParameter(0); // Intercept (p0)

//        if (esumBin == 2) cout << "The slope is   "  << slope <<  "   and the intercept is   "  <<  intercept  <<endl;
        // Cleanup if necessary (depending on memory management strategy)
        delete tofbgnd;


        
        
        
// The following do a fit by averaging the number of content and the bins and have is as point in each backgraound region and then define simply the line by these two points
/*
        // Calculate average counts and TOF for the left background region
        Double_t sumCountsLeft = 0, sumTOFLeft = 0;
        int countLeft = 0;
        for (int i = hist_Original->FindBin(BACKGROUND_LOW_1); i <= hist_Original->FindBin(BACKGROUND_HIGH_1); ++i) {
            sumCountsLeft += hist_Original->GetBinContent(i);
            sumTOFLeft += hist_Original->GetBinCenter(i);
            countLeft++;
        }
        Double_t avgCountsLeft = sumCountsLeft / countLeft;
        Double_t avgTOFLeft = sumTOFLeft / countLeft;

        // Calculate average counts and TOF for the right background region
        Double_t sumCountsRight = 0, sumTOFRight = 0;
        int countRight = 0;
        for (int i = hist_Original->FindBin(BACKGROUND_LOW_2); i <= hist_Original->FindBin(BACKGROUND_HIGH_2); ++i) {
            sumCountsRight += hist_Original->GetBinContent(i);
            sumTOFRight += hist_Original->GetBinCenter(i);
            countRight++;
        }
        Double_t avgCountsRight = sumCountsRight / countRight;
        Double_t avgTOFRight = sumTOFRight / countRight;

        // Calculate the background line parameters
        Double_t slope = (avgCountsRight - avgCountsLeft) / (avgTOFRight - avgTOFLeft);
        Double_t intercept = avgCountsLeft - slope * avgTOFLeft;
         if (esumBin == 2) cout << "The slope is   "  << slope <<  "   and the intercept is   "  <<  intercept  <<endl;

*/
        
        
        // Subtract background and add to cumulative histogram
        for (int i = 1; i <= hist_Original->GetNbinsX(); ++i) {
            Double_t binCenter = hist_Original->GetBinCenter(i);
            Double_t binContent = hist_Original->GetBinContent(i);
            Double_t backgroundLevel = slope * binCenter + intercept;
            Double_t backgroundSubtractedValue = binContent - backgroundLevel;
            hist_BackgroundSubtracted->SetBinContent(i, backgroundSubtractedValue);
            hist_BackgroundSubtracted->SetDirectory(0);
            // Accumulate to cumulative histogram
            hist_CumulativeBackgroundSubtracted->AddBinContent(i, backgroundSubtractedValue);
        }
        
        
        // Create a TF1 to represent the linear background line for the current Esum bin
        TF1* backgroundLine = new TF1(Form("backgroundLine_EsumBin_%d", esumBin), "[0] + [1]*x", BACKGROUND_LOW_1, BACKGROUND_HIGH_2);
        backgroundLine->SetParameters(intercept, slope);
        backgroundLine->SetLineColor(kGreen);
        backgroundLine->SetLineStyle(2);
        backgroundLine->SetLineWidth(4);

        // Plotting for a specific Esum bin (e.g., EsumBin 43) to compare original and subtracted
        if (esumBin == 47) {
            TCanvas* c1 = new TCanvas(Form("c1_EsumBin_%d", esumBin), Form("TOF Analysis for Esum Bin %d", esumBin), 1000, 700);
            hist_Original->SetLineColor(kRed);
            hist_BackgroundSubtracted->SetLineColor(kBlue);
            hist_Original->Draw();
            backgroundLine->Draw("SAME");
            hist_BackgroundSubtracted->Draw("SAME");

            TLegend *legend1 = new TLegend(0.7, 0.7, 0.9, 0.9);
            legend1->AddEntry(hist_Original, "Original TOF Histogram", "l");
            legend1->AddEntry(hist_BackgroundSubtracted, "Background-Subtracted TOF", "l");
            legend1->AddEntry(backgroundLine, "Linear Background", "l");
            legend1->Draw();
        }
        
//        delete hist_Original;
//        delete hist_BackgroundSubtracted;
//        delete backgroundLine;
        
    }
   
    
    // Final cumulative plot comparing original and background-subtracted histograms
    TCanvas* c2 = new TCanvas("c2", "Cumulative TOF Background Subtraction", 1000, 700);
    hist_CumulativeOriginal->SetLineColor(kRed);
    hist_CumulativeBackgroundSubtracted->SetLineColor(kBlue);
    hist_CumulativeOriginal->Draw("HIST");
    hist_CumulativeBackgroundSubtracted->Draw("HIST SAME");


    TLegend *legend2 = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend2->AddEntry(hist_CumulativeOriginal, "Cumulative Original Histogram", "l");
    legend2->AddEntry(hist_CumulativeBackgroundSubtracted, "Cumulative Background-Subtracted Histogram", "l");
    legend2->Draw();

    
 

// *************
    Double_t minTOF = 567500;  // Manually set TOF range for your peak
    Double_t maxTOF = 752500;

//    Double_t minTOF = 1;  // Manually set TOF range for your peak
//    Double_t maxTOF = 1000000;


// Convert TOF range to En range
    Double_t minEn = tof2En(maxTOF);  // En corresponding to max TOF
    Double_t maxEn = tof2En(minTOF);  // En corresponding to min TOF
    
    cout << "TOF Range: Min = " << minTOF << ", Max = " << maxTOF << endl;
    cout << "En Range: Min = " << minEn << " eV, Max = " << maxEn << " eV" << endl;

    // Dynamically calculate the number of bins in the specified TOF range
    Int_t minBin = hist_CumulativeBackgroundSubtracted->FindBin(minTOF);
    Int_t maxBin = hist_CumulativeBackgroundSubtracted->FindBin(maxTOF);
    Int_t nEnBins = maxBin - minBin + 1;  // Total number of bins in the TOF range
    cout << "Number of TOF bins in range: " << nEnBins << endl;
    cout << "minBin is  : " << minBin   << "     maxBin is  : " << maxBin << endl;
    cout << "hist_CumulativeBackgroundSubtracted->GetNbinsX()  :  " << hist_CumulativeBackgroundSubtracted->GetNbinsX() << endl;

// Use TGraphErrors for storing center, yield, and error bars
    TGraphErrors* graph_En = new TGraphErrors();

 
//    int currentEnBinIndex  = 0;
    // Fill En histogram and graph with bin content and error bars
    int pointIndex = 0;
    for (int i = minBin; i <= maxBin; ++i) {
        // Get TOF bin properties
        Double_t tofLowEdge = hist_CumulativeBackgroundSubtracted->GetBinLowEdge(i);
        Double_t tofUpEdge = hist_CumulativeBackgroundSubtracted->GetBinLowEdge(i + 1);
        Double_t tofCenter = hist_CumulativeBackgroundSubtracted->GetBinCenter(i);
        
        // Convert TOF edges to En values
        Double_t enLowEdge = tof2En(tofUpEdge);  // TOF high edge corresponds to En low
        Double_t enUpEdge = tof2En(tofLowEdge); // TOF low edge corresponds to En high
        Double_t enCenter = tof2En(tofCenter);
        
        // Get yield values for the TOF bin
        Double_t yield = hist_CumulativeBackgroundSubtracted->GetBinContent(i);
        
        // Calculate yield range (error bars)
        Double_t minYield = hist_CumulativeBackgroundSubtracted->GetBinContent(i); // Initialize with center
        Double_t maxYield = minYield; // Initialize with center
        for (Double_t tof = tofLowEdge; tof <= tofUpEdge; tof += 1) { // Small step in TOF
            Double_t value = hist_CumulativeBackgroundSubtracted->GetBinContent(hist_CumulativeBackgroundSubtracted->FindBin(tof));
            if (value < minYield) minYield = value;
            if (value > maxYield) maxYield = value;
        }
        Double_t yieldError = (maxYield - minYield) / 1.0; // Half range as error
        
        // Add points to the graph
        graph_En->SetPoint(pointIndex, enCenter, yield);
        graph_En->SetPointError(pointIndex, 0, yieldError); // No x-error, only y-error
        pointIndex++;
        
//        int Enbinindex = currentEnBinIndex;
//        currentEnBinIndex = hist_En->FindBin(enCenter);
//        if (currentEnBinIndex == Enbinindex) continue;
         
//        cout << " i =  " << i << "  currentEnBinIndex =  " << currentEnBinIndex  << "  En  =  " <<  enCenter  <<  " yield =  " << yield  << endl;
        
//        double  stdDev = yield/2;

// Fill En histogram with mean yield
//        hist_En->Fill(enCenter, yield);
//        hist_En->SetBinError(currentEnBinIndex, stdDev); // Or `rangeError`

//        hist_En->Fill(enLowEdge, yield);
    }

    
    
    
    
    
/*
    for(Int_t i = 1; i < hist_CumulativeBackgroundSubtracted->GetNbinsX(); i++){
        double  bincenterval = hist_CumulativeBackgroundSubtracted->GetXaxis()->GetBinCenter(i);
        double  bincontent =  hist_CumulativeBackgroundSubtracted->GetBinContent(i);
        double  En = tof2En(bincenterval);
        hist_En->Fill(En,bincontent);}
 */

    
/*
    int currentEnBinIndex = 0;  // Current En bin index
    int count = 0;             // Counter for TOF bins mapping to the same En bin
    double sumcontent = 0;     // Sum of bin contents for the current En bin

    for (Int_t i = 1; i <= hist_CumulativeBackgroundSubtracted->GetNbinsX(); ++i) {
        // Get TOF bin center and content
        double bincenterval = hist_CumulativeBackgroundSubtracted->GetXaxis()->GetBinCenter(i);
        double bincontent = hist_CumulativeBackgroundSubtracted->GetBinContent(i);

        // Convert TOF to En
        double En = tof2En(bincenterval);
        hist_En->Fill(En, bincontent);
        
        // Get the En bin index
        int EnBinIndex = hist_En->FindBin(En);

        // Check if still within the same En bin
        if (EnBinIndex == currentEnBinIndex) {
            count++;                 // Increment counter
            sumcontent += bincontent; // Add content
        } else {
            // If new En bin is encountered, process the previous bin
            if (count > 0) {
                double avgcontent = sumcontent / count; // Average content
                hist_En->Fill(hist_En->GetBinCenter(currentEnBinIndex), avgcontent);
            }

            // Reset for the new En bin
            currentEnBinIndex = EnBinIndex;
            count = 1;  // Reset counter for the new bin
            sumcontent = bincontent; // Start sum for the new bin
        }
    }

    
    // Handle the last bin
    if (count > 0) {
        double avgcontent = sumcontent / count; // Average content
        hist_En->Fill(hist_En->GetBinCenter(currentEnBinIndex), avgcontent);

    }
*/
    
    
 /*
    // Improved code to assign the highest content value to a bin with multiple similar indices

    int count = 0;
    int Enbinindex = 0;
    int currentEnBinIndex = 0;
    double sumcont = 0;
    double maxvalue = 0;
    double minvalue = 1000000000;
//    for (Int_t i = 1; i < hist_CumulativeBackgroundSubtracted->GetNbinsX(); i++) {
        for (Int_t i = 1; i < hist_En->GetNbinsX(); i++) {
        // Retrieve bin content and center value from the histogram
        double bincontent = hist_CumulativeBackgroundSubtracted->GetBinContent(i);
        double bincenterval = hist_CumulativeBackgroundSubtracted->GetXaxis()->GetBinCenter(i);

        if (bincontent < 0) continue;
        // Convert bin center value to energy
        double En = tof2En(bincenterval);

                        
        // Update bin indices for the energy histogram
        Enbinindex = currentEnBinIndex;
        currentEnBinIndex = hist_En->FindBin(En);

            
        // If the current bin index matches the previous one, accumulate data
        if (currentEnBinIndex == Enbinindex) {
            count++;
            sumcont += bincontent;

            // Update Ence to track the energy value corresponding to the maximum bin content
            if (bincontent >= maxvalue) {
                maxvalue = bincontent;}
            if (bincontent < minvalue) {
                minvalue = bincontent;}
            continue;
        }
            
        // At the transition to a new bin, process the accumulated data
        if (count > 0) {
            sumcont /= count;  // Compute average content for the previous bin
            double error = maxvalue - minvalue;  // Estimate error as half of the maximum value

//            cout << "   Current En index =   " << currentEnBinIndex <<  "  The En index =   " << Enbinindex << " bincenterval  = " << bincenterval  << " bincontent  = "  <<  bincontent <<   " En  =  " << En << "   minvalue = " << minvalue  <<  " maxvalue = " << maxvalue  << endl;

            
            // Fill the energy histogram with the maximum content value
            hist_En->Fill(En, sumcont);
            hist_En->SetBinError(currentEnBinIndex, error);

            // Debug output for accumulated results
      //      cout << "counts = " << count
 //                << " Ence = " << Ence
        //         << " sumcont = " << sumcont << endl;
        }

        // Reset accumulators for the next bin
        count = 1;  // Start with the current bin content
        sumcont = 0;
        maxvalue = 0;
        minvalue = 1000000000;
    }
*/

    int count = 0;
    int Enbinindex = 0;
    int currentEnBinIndex = 0;
    double sumcont = 0;
    double maxvalue = 0;
    double minvalue = 1000000000;

    for (Int_t i = 1; i < hist_En->GetNbinsX(); i++) {
        // Retrieve bin content and center value from the histogram
        double bincontent = hist_CumulativeBackgroundSubtracted->GetBinContent(i);
        double bincenterval = hist_CumulativeBackgroundSubtracted->GetXaxis()->GetBinCenter(i);

        if (bincontent < 0) continue;
        // Convert bin center value to energy
        double En = tof2En(bincenterval);

        // Update bin indices for the energy histogram
        Enbinindex = currentEnBinIndex;
        currentEnBinIndex = hist_En->FindBin(En);

        // If the current bin index matches the previous one, accumulate data
        if (currentEnBinIndex == Enbinindex) {
            count++;
            sumcont += bincontent;

            // Update Ence to track the energy value corresponding to the maximum bin content
            if (bincontent >= maxvalue) {
                maxvalue = bincontent;
            }
            if (bincontent < minvalue) {
                minvalue = bincontent;
            }
            continue;
        }

//        cout << "   Current En index =   " << currentEnBinIndex <<  "  The En index =   " << Enbinindex << " bincenterval  = " << bincenterval  << " bincontent  = "  <<  bincontent <<   " En  =  " << En << "   minvalue = " << minvalue  <<  " maxvalue = " << maxvalue  << endl;

        
        // At the transition to a new bin, process the accumulated data
        if (count > 0) {
            // If there was more than one point, average the content
            if (count > 1) {
                sumcont /= count;
                double error = maxvalue - minvalue;
//                double error = sumcont/2;
                hist_En->Fill(En, sumcont);
                hist_En->SetBinError(currentEnBinIndex, error);
            }
            // For bins with only one point, just fill the histogram directly
            else {
                hist_En->Fill(En, bincontent);
                hist_En->SetBinError(currentEnBinIndex, 0);  // Set the error to 0 (no variance)
            }
        }

        // Reset accumulators for the next bin
        count = 1;  // Start with the current bin content
        sumcont = 0;
        maxvalue = 0;
        minvalue = 1000000000;
    }

    
    
    
/*
    for (Int_t i = 1; i < hist_CumulativeBackgroundSubtracted->GetNbinsX(); i++) {
//    for (Int_t i = 1; i < hist_En->GetNbinsX(); i++) {
        double En = hist_En->GetXaxis()->GetBinCenter(i);
        double tofvalue = En2tof(En);
        double bincontent = hist_CumulativeBackgroundSubtracted->GetBinContent(hist_CumulativeBackgroundSubtracted->FindBin(tofvalue));

        
        
 //               cout << " i =  " << i << "  En =  "  << En  <<  "  tofvalue  =  "  << tofvalue  <<   "  hist_CumulativeBackgroundSubtracted->FindBin(tofvalue)  =   "  <<  hist_CumulativeBackgroundSubtracted->FindBin(tofvalue)   <<  " bincontent =  "  <<  bincontent  << endl;
        double error = bincontent/2;
        hist_En->Fill(En, bincontent);
        hist_En->SetBinError( hist_En->FindBin(En), error);
    }
*/
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    // Draw the histogram and graph
    TCanvas* c_En = new TCanvas("c_En", "Yield vs Neutron Energy", 800, 600);
    hist_En->SetLineColor(kBlue);
    hist_En->GetXaxis()->SetTitle("Neutron Energy (eV)");
    hist_En->GetYaxis()->SetTitle("Yield");
    hist_En->GetXaxis()->SetRangeUser(4,6);
    hist_En->Draw("HIST");

    TCanvas* c_En_Graph = new TCanvas("c_En_Graph", "Yield vs Neutron Energy (Points)", 800, 600);
    graph_En->SetMarkerStyle(20);
    graph_En->SetMarkerColor(kRed);
    graph_En->SetLineColor(kRed);
    graph_En->SetTitle("Yield vs Neutron Energy;Neutron Energy (eV);Yield");
    graph_En->Draw("AP");
//*************
 
    
// Load ENDF data from text file
    vector<Double_t> endfEnergy, endfCrossSection;
    ifstream endfInput(endf_file);
    if (endfInput.is_open()) {
        string line;
        while (getline(endfInput, line)) {
            stringstream ss(line);
            Double_t energy, crossSection;
            ss >> energy >> crossSection;
            endfEnergy.push_back(energy);
            endfCrossSection.push_back(crossSection);
        }
        endfInput.close();
    }

    TGraph* endfGraph = new TGraph(endfEnergy.size(), &endfEnergy[0], &endfCrossSection[0]);
    endfGraph->SetTitle("ENDF Data;Neutron Energy (eV);Cross Section");
    endfGraph->SetLineColor(kBlue);
    endfGraph->SetLineWidth(4);
    TAxis *endf_xaxis = endfGraph->GetXaxis();
    endf_xaxis->SetLimits(3.0,7.5);

// Plot ENDF graph for debugging
    TCanvas* c_endf = new TCanvas("c_endf", "ENDF Data", 800, 600);
//    c_endf->SetLogx(); // Logarithmic x-axis
//    c_endf->SetLogy(); // Logarithmic y-axis
    endfGraph->Draw("AL");
    c_endf->Update();

    
    
// Fit ENDF data to experimental data
    FitENDFToExperimental(endfGraph, hist_En, 4.7, 5.1);
//    FitENDFToExperimental(endfGraph, hist_En, minEn, maxEn);


    
    // Save cumulative background-subtracted histogram to output file
    TFile *outputFile = new TFile(output_file, "RECREATE");
    hist_CumulativeBackgroundSubtracted->Write();
    c2->Write();
    c_En->Write();
    c_En_Graph->Write();
    endfGraph->Write();
    
    outputFile->Close();
    cout << "Background subtraction complete for each Esum bin. Cumulative data saved to " << output_file << endl;

    
    // Clean up memory
//    delete file;
//    delete outputFile;
}
