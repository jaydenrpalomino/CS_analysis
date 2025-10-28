########################################################
#   nuclei_in_samples.py tells you how many contaminant
#   nuclei are in a sample
#   JRP
########################################################

import math
import yaml
import sys

yaml_file = 'analysis_config.yml'
with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)

if len(sys.argv) < 2:
        print("Proper usage is: nuclei_in_samples.py sample(Cd 114) contaminant(112)") 
        exit(-1)

N_avogadro = 6.0221408 * 10**23
element = sys.argv[1]
sample_isotope = int(sys.argv[2])
contam_isotope = int(sys.argv[3])
sample = f'{sys.argv[1]}{sys.argv[2]}'
contam = f'{sys.argv[1]}{sys.argv[3]}'
print(sample)
print(contam)
print(f"***Determining no. of nuclei of {contam} in {sample} sample***")

sample_molarmass = info['molarmass'][f'{sample}']
contam_molarmass = info['molarmass'][f'{contam}']

sample_targmass = info['targetmass'][f'{sample}']
contam_targmass = info['targetmass'][f'{contam}']

contam_percent = info['assay'][f'percent_of_{contam}_in_{sample}_sample']

contam_mass_in_sample = sample_targmass * contam_percent/100
print(f"{contam_mass_in_sample} mg of {contam} in {sample} sample")

num_nuclei = (contam_mass_in_sample / 1000) * contam_molarmass * N_avogadro
print(f"There are {num_nuclei} {contam} nuclei in the {sample} sample")
scalefactors = []
isotopes = []
with open('scalefactors.txt', 'r') as file:
        for line in file:
                terms = line.split()  
                scalefactors.append(float(terms[0]))
                isotopes.append(int(terms[1]))


for i in range(len(scalefactors)):
        if isotopes[i] == contam_isotope:
                contam_sf = scalefactors[i]
                print(f"Scalefactor for {contam}:", contam_sf)
                break
        else: contam_sf = False
if contam_sf == False:
        print("There are no scale factors for the contaminant you entered.")    
           


