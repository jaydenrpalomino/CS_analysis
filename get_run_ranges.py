########################################################
#   get_run_ranges is a user-friendly function 
#   used to check the yaml file for run ranges and 
#   then verify them. helps avoid crashes
#   JRP
########################################################



import ROOT
import yaml
from pathlib import Path
from colorama import Fore, Style, init
import re
from get_directory import save_yaml, get_directory


#get run ranges
def get_run_ranges(primaryelement, primaryisotope, subisotope, primaryisotope_handled):

    yaml_file = 'primary_and_subordinate_isotope_info.yml'
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)

    yearofdata = info['yearofdata']

    all_primary_runs = []
    all_subisotope_runs = []




    if info['primary_and_subisotope_same'] == False: # if they are not the same, get files from yaml
        if f'year{yearofdata}' in info and 'runnums' in info[f'year{yearofdata}']:
            startrun_prim = info[f'year{yearofdata}']['runnums'][f'startrun_{primaryelement}{primaryisotope}']  
            endrun_prim =   info[f'year{yearofdata}']['runnums'][f'endrun_{primaryelement}{primaryisotope}']
            startrun_sub = info[f'year{yearofdata}']['runnums'][f'startrun_{primaryelement}{subisotope}'] 
            endrun_sub =   info[f'year{yearofdata}']['runnums'][f'endrun_{primaryelement}{subisotope}']
            #could verify
        else:
            print(f"'year{yearofdata}' or 'runnums' key not found in YAML.")
            


    
    else: # if they are the same
        key_path_start_prim = f'startrun_{primaryelement}{primaryisotope}_subset1'
        key_path_end_prim = f'endrun_{primaryelement}{primaryisotope}_subset1'
        key_path_start_sub = f'startrun_{primaryelement}{subisotope}_subset2'
        key_path_end_sub =  f'endrun_{primaryelement}{subisotope}_subset2'

        if f'year{yearofdata}' in info and 'runnums' in info[f'year{yearofdata}']:
            #if the key path exists in yaml, ask user if they want to use the associated runs
            ask_user_to_enter_runs = True
            if key_path_start_prim and key_path_end_prim in info[f'year{yearofdata}']['runnums'] and key_path_start_sub and key_path_end_sub in info[f'year{yearofdata}']['runnums']:
                while True:
                    user_verify_runs = input(Fore.CYAN +
                        f"\nWould you like to use the following run subsets? (y/n): "
                        f"\nPrimary: {info[f'year{yearofdata}']['runnums'][key_path_start_prim]} to {info[f'year{yearofdata}']['runnums'][key_path_end_prim]}"
                        f"\nSubisotope: {info[f'year{yearofdata}']['runnums'][key_path_start_sub]} to {info[f'year{yearofdata}']['runnums'][key_path_end_sub]}\n"
                    ).strip().lower()
                    
                    if user_verify_runs == 'y':
                        ask_user_to_enter_runs = False
                        startrun_prim = info[f'year{yearofdata}']['runnums'][key_path_start_prim]
                        endrun_prim = info[f'year{yearofdata}']['runnums'][key_path_end_prim]
                        startrun_sub = info[f'year{yearofdata}']['runnums'][key_path_start_sub]
                        endrun_sub = info[f'year{yearofdata}']['runnums'][key_path_end_sub]
                        # Additional code to verify the ranges are associated with the correct isotope
                        break  # Exit the loop if the user confirms
                    elif user_verify_runs == 'n':
                        ask_user_to_enter_runs = True
                        break  # Exit the loop if the user declines
                    else:
                        print(Fore.YELLOW + "Invalid input. Please enter y or n.")

            
            #otherwise, ask the user what runs they want to use and save them in yaml
            if ask_user_to_enter_runs == True:
                # get primary runs (subset1)
                while True:
                    user_choice_primary = input(Fore.CYAN +
                        "\nWhat runs would you like to use for the PRIMARY ISOTOPE? (format: '[start1 end1] [start2 end2]' or '[108040 108043] [108500 108503]')\n"
                    ).strip()
                    try:
                        # Extract all numbers from the input
                        numbers = list(map(int, re.findall(r"\d+", user_choice_primary)))
                        # Validate that we have an even number of values
                        if len(numbers) % 2 != 0:
                            raise ValueError(Fore.YELLOW + "Uneven number of values. Each entry must be a pair [start, end]. Please try again.\n")

                        # Split the numbers into start and end runs
                        startrun_prim = numbers[::2]  # even-indexed numbers are start runs
                        endrun_prim = numbers[1::2]    # odd-indexed numbers are end runs

                        # Verify that the run range is associated with the correct isotope (given that the correct full run ranges are in the yaml file)
                        # get all valid primary runs
                        primary_start = info[f'year{yearofdata}']['runnums'][f'startrun_{primaryelement}{primaryisotope}']
                        primary_end = info[f'year{yearofdata}']['runnums'][f'endrun_{primaryelement}{primaryisotope}']
                        for i in range(len(primary_start)):
                            for run in range(primary_start[i], primary_end[i]+1):
                                all_primary_runs.append(run)
                        
                        # verify that the user's run range is valid
                        for i in range(len(startrun_prim)):
                            for run in range(startrun_prim[i],endrun_prim[i]+1):
                                if run in all_primary_runs:
                                    continue
                                else:
                                    raise ValueError(Fore.YELLOW + f"The run {run} is not associated with {primaryelement}{primaryisotope}. Please enter a valid run range or verify valid run ranges in '{yaml_file}'.\n")
                        
                        info[f'year{yearofdata}']['runnums'][key_path_start_prim] = startrun_prim
                        info[f'year{yearofdata}']['runnums'][key_path_end_prim] = endrun_prim
                        save_yaml(yaml_file, info)
                        print(Style.RESET_ALL + f"Start Runs Primary: {startrun_prim}")
                        print(Style.RESET_ALL + f"End Runs Primary: {endrun_prim}")

                        # Exit the loop after successful parsing and saving
                        break

                    except ValueError as e:
                        print(Fore.YELLOW + f"\nInvalid input: {e}\n")

                # get subisotope runs (subset2)
                while True:
                    user_choice_sub = input(Fore.CYAN +
                                    "\nWhat runs would you like to use for the SUBORDINATE ISOTOPE? (format: '[start1 end1] [start2 end2]' or '[108040 108043] [108500 108503]')\n"
                                        ).strip()
                    try:
                        numbers = list(map(int, re.findall(r"\d+", user_choice_sub)))  # Extract all numbers
                        if len(numbers) % 2 != 0:
                            raise ValueError(Fore.YELLOW + "Uneven number of values. Each entry must be a pair [start, end]. Please try again.\n")

                        # Split the numbers into start and end runs
                        startrun_sub = numbers[::2]  # even indices
                        endrun_sub = numbers[1::2]    # odd indices

                        # Verify that the run range is associated with the correct isotope (given that the correct full run ranges are in the yaml file)
                        # get all valid subisotope runs
                        sub_start = info[f'year{yearofdata}']['runnums'][f'startrun_{primaryelement}{subisotope}']
                        sub_end = info[f'year{yearofdata}']['runnums'][f'endrun_{primaryelement}{subisotope}']
                        for i in range(len(sub_start)):
                            for run in range(sub_start[i], sub_end[i]+1):
                                all_subisotope_runs.append(run)
                        
                        # verify that the user's run range is valid
                        for i in range(len(startrun_sub)):
                            for run in range(startrun_sub[i],endrun_sub[i]+1):
                                if run in all_subisotope_runs:
                                    continue
                                else:
                                    raise ValueError(Fore.YELLOW + f"The run {run} is not associated with {primaryelement}{subisotope}. Please re-enter a valid run range. (Can verify valid run ranges in the yaml file: {yaml_file})\n")
                        
                        info[f'year{yearofdata}']['runnums'][key_path_start_sub] = startrun_sub
                        info[f'year{yearofdata}']['runnums'][key_path_end_sub] = endrun_sub
                        save_yaml(yaml_file, info)
                        print(Style.RESET_ALL + f"Start Runs Subisotope: {startrun_sub}")
                        print(Style.RESET_ALL + f"End Runs Subisotope: {endrun_sub}")

                        # Exit the loop after successful parsing and saving
                        break

                    except ValueError as e:
                        print(Fore.YELLOW +f"\n Invalid input: {e}\n")
                
        else:       
            print(f"Year 'year{yearofdata}' or 'runnums' key not found in YAML.")

    # verify summed hists exist
    if info['primary_and_subisotope_same'] == False:
        primary_keypath = f"sumfilepath_{primaryelement}{primaryisotope}"

    else:
        primary_keypath = f"sumfilepath_{primaryelement}{primaryisotope}_subset1"
    primarypath = Path(get_directory(yearofdata, info, primary_keypath, yaml_file, 'sumfile'))
    if primaryisotope_handled == False:
        while True:
            user_use_path = input(Fore.CYAN + f"Is this the correct file path to the primary isotope's ({primaryelement}{primaryisotope}) summed histograms? (y/n): '{primarypath}'\n").strip()
            if user_use_path == 'n' or user_use_path == 'N':
                userpath = input(Fore.CYAN + "Enter a correct file path for the primary isotope's summed histograms. (Summed histograms need not exist at this time.)\n").strip()
                info[f'year{yearofdata}']['filepaths'][primary_keypath] = userpath
                primarypath = Path(userpath)
                save_yaml(yaml_file,info)
                break
            elif user_use_path == 'y' or user_use_path == 'Y':
                break
            else:
                print(Fore.YELLOW + "Invalid input. Please enter y or n.\n")
            
        if not primarypath.exists():
            print(Fore.YELLOW + f"The sum file for {primaryelement}{primaryisotope} does not exist in the given run range.\n")
            user_sum = input(Fore.CYAN + f"Would you like to sum the histograms to this file: {primarypath}? (y/n)\n").strip()
            if user_sum == 'y' or user_sum == 'Y':
                info['subtraction_settings']['sumhists_primary'] = True
                save_yaml(yaml_file, info)
            else:
                print(Fore.YELLOW + "Continuing without sum file existence ... ")


    if info['primary_and_subisotope_same'] == False:
        sub_keypath = f"sumfilepath_{primaryelement}{subisotope}"
    else:
        sub_keypath = f"sumfilepath_{primaryelement}{subisotope}_subset2"            
    subpath = Path(get_directory(yearofdata, info, sub_keypath, yaml_file, 'sumfile'))
    while True:
        user_use_path = input(Fore.CYAN + f"Is this the correct file path to the subordinate isotope's ({primaryelement}{subisotope}) summed histograms? (y/n): '{subpath}'\n").strip()
        if user_use_path == 'n' or user_use_path == 'N':
            userpath = input(Fore.CYAN + f"Enter a correct file path for the subordinate isotope's ({primaryelement}{subisotope}) summed histograms. (Summed histograms need not exist at this time.)\n").strip()
            info[f'year{yearofdata}']['filepaths'][sub_keypath] = userpath
            subpath = Path(userpath)
            save_yaml(yaml_file,info)
            break
        elif user_use_path == 'y' or user_use_path == 'Y':
            break
        else:
            print(Fore.YELLOW + "Invalid input. Please enter y or n.\n")

    if not subpath.exists():
        print(Fore.YELLOW + f"The sum file path for {primaryelement}{subisotope} does not exist in the given run range.\n")
        user_sum = input(Fore.CYAN + f"Would you like to sum the histograms to this file: {subpath}? (y/n)\n").strip()
        if user_sum == 'y' or user_sum == 'Y':
            info['subtraction_settings']['sumhists_subisotope'] = True
            save_yaml(yaml_file, info)
        else:
            print(Fore.YELLOW + "Continuing without sum file existence ... ")

    return startrun_prim, endrun_prim, startrun_sub, endrun_sub
            

