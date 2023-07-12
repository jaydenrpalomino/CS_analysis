


def read_assay(primaryisotope, subisotope):
    row = 3
    column = 7
    full_array = [[0.0] * column for _ in range(row)]

    #in assay_all.txt
    #line 1 = Cd114
    #line 2 = Cd113
    #line 3 = Cd112
    #line 4 = Pb208 (not included -jr2514)
    #columns: %114Cd %113Cd %112Cd %111Cd %110Cd %108Cd %106Cd %208Pb(not included)

    amt_of_sec_in_pri = []
    assay_file = open("/home/kta38/lansce/Analysis/lansce_analysis/assay_all.txt", "r")

    for i in range(row):
        for j in range(column):
            full_array[i][j] = float(assay_file.readline())
            # print(full_array[i][j])
