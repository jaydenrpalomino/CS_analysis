import ROOT
import numpy as np
from math import sqrt, pow, isinf

def subtractpb(hprimary_sub_pb, hsecondary_Pb208_sub_pb, pb_mult_lower, pb_mult_upper, ba_low, ba_high, scaling_array, scaling_arrayE):
    # Define Ba peak integration boundaries
    lower_bound = 0.005
    upper_bound = 5e6

    # Q-value windows
    Cd114_low = 5.1
    Cd114_high = 6.8

    # Write Pb scaling array to file
    with open("/home/kta38/lansce/Analysis/diceboxinput/pbdiceinput.txt", "w") as output_file:
        print(f"multiplicity range = {pb_mult_lower-1} {pb_mult_upper-1}, Ba peak integration range = {ba_low} MeV to {ba_high} MeV")

        # Primary histogram projection and processing
        hprimary_sub_pb.GetZaxis().SetRangeUser(pb_mult_lower, pb_mult_upper)
        hprimary_sub_pb_yx = hprimary_sub_pb.Project3D("yx")

        # Q-value window
        EsumAxis = hprimary_sub_pb_yx.GetYaxis()
        qvaluelow = EsumAxis.FindBin(Cd114_low)
        qvaluehigh = EsumAxis.FindBin(Cd114_high)

        # 1D projection to get the integration range
        xaxis = hprimary_sub_pb_yx.GetXaxis()
        binx1 = xaxis.FindBin(lower_bound)
        binx2 = xaxis.FindBin(upper_bound)
        hprimary_sub_pb_yx_projy = hprimary_sub_pb_yx.ProjectionY("hprimary_sub_pb_yx_projy", binx1, binx2)

        # ProjectionY of primary histogram bin by bin and integrate
        primary_hist = []
        primary_array = []
        primary_error_array = []
        
        for i in range(hprimary_sub_pb_yx.GetXaxis().GetNbins()):
            proj = hprimary_sub_pb_yx.ProjectionY(f"primary_{i}", i, i+1)
            primary_integral = proj.IntegralAndError(binx3, binx4, primary_error)
            primary_array.append(primary_integral)
            primary_error_array.append(primary_error)
            primary_hist.append(proj)
            proj.Delete()  # Deleting temporary histogram

        # Pb208 histogram projection and processing
        hsecondary_Pb208_sub_pb.GetZaxis().SetRangeUser(pb_mult_lower, pb_mult_upper)
        hsecondary_Pb208_sub_pb_yx = hsecondary_Pb208_sub_pb.Project3D("yx")

        Pb_hist = []
        Pb208_array = []
        Pb208_error_array = []

        for i in range(hsecondary_Pb208_sub_pb_yx.GetXaxis().GetNbins()):
            proj = hsecondary_Pb208_sub_pb_yx.ProjectionY(f"Pb_{i}", i, i+1)
            Pb_integral = proj.IntegralAndError(binx3, binx4, Pb_error)
            Pb208_array.append(Pb_integral)
            Pb208_error_array.append(Pb_error)
            Pb_hist.append(proj)
            proj.Delete()  # Deleting temporary histogram

        # Calculate scaling factors
        for i in range(len(primary_array)):
            scaling_factor = primary_array[i] / Pb208_array[i]
            scaling_array.append(scaling_factor)
            error = sqrt(pow(primary_error_array[i] / primary_array[i], 2) +
                         pow(Pb208_error_array[i] / Pb208_array[i], 2))
            scaling_arrayE.append(error)

            # If the scaling factor is valid (not infinity)
            if scaling_factor > 0 and not isinf(scaling_factor):
                print(f"Bin {i}, scaling factor = {scaling_factor}, error = {error}")

