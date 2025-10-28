


def read_assay(primaryisotope, subisotope):
    row = 7
    column = 7 #did not want to include pb208
    full_array = [[0.0] * column for _ in range(row)]

    #in assay_all.txt
    #line 1 = Cd114
    #line 2 = Cd110
    #line 3 = Cd111
    #line 4 = Cd112
    #line 5 = Cd113
    #line 6 = Cd106 
    #line 7 = Cd108
    #line 8 = Pb208 
    #columns: %primary %110Cd %111Cd %112Cd %113Cd %106Cd %108Cd %208Pb(not included)

    amt_of_sec_in_pri = []
    assay_file = open("/home/jr2514/Lansce\ Data\ Analysis/lansce_analysis/assay.txt", "r")

    for i in range(row):
        line = assay_file.readline().strip().split()
        for j in range(column):
            full_array[i][j] = float(line[j])