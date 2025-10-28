########################################################
#   get_directory is a user-friendly function 
#   used to check the yaml file for filepaths and 
#   verify their existence. helps avoid crashes
#   JRP
########################################################



from pathlib import Path
import os
from ruamel.yaml import YAML
from colorama import Fore, Style, init
import yaml
import sys


def save_yaml(file_path, data):
    """Write updated data back to the YAML file."""
    yaml = YAML()
    yaml.preserve_quotes = True  # Preserves quotes around strings if present
    yaml.indent(mapping=2, sequence=4, offset=2)  # Maintain consistent indentation

    with open(file_path, 'w') as file:
        yaml.dump(data, file)



def get_directory(yearofdata, info, key_path, yaml_file, type):
    init(autoreset = True) # for coloring output
    """Get the directory path from YAML, verify it, and update if necessary."""
    with open(yaml_file,'r') as file:
        info = yaml.safe_load(file)
    if f'year{yearofdata}' in info and 'filepaths' in info[f'year{yearofdata}']:
        # Check if the key_path exists
        #if the key_path exists
        if key_path in info[f'year{yearofdata}']['filepaths']:
            dir_path = info[f'year{yearofdata}']['filepaths'][key_path]
            if type == 'get_summed_hists':
                path = Path(dir_path)  # Convert to a Path object
                if not path.exists():
                    print(f"Summed histograms not found in '{path}'. To sum primary histograms, change yaml file--> subtraction settings: sumhists_primary: True")
                    return None
                else:
                    return dir_path
            else:
                return dir_path  # Get the directory
        #if the key_path does not exist, make it
        else:
### get_summed_hists ###
            if type == 'get_summed_hists':
                key_prefix = "sumfilepath"  
                for year_key, year_data in info.items():
                    if isinstance(year_data, dict) and 'filepaths' in year_data:
                        for key, dir_path in year_data['filepaths'].items():
                            matching_keys = [key for key in info if key.startswith(key_prefix)]
                if not matching_keys:
                    suggested_path = None
                    suggested_key = None
                else:
                    suggested_key = matching_keys[0]  # For simplicity, use the first match
                    suggested_path = str(info[f'year{yearofdata}']['filepaths'][suggested_key])
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(Fore.CYAN +
                            "Would you like to:\n"
                            f"1. Enter a new directory name for the key '{key_path}'. \n"
                            f"(Suggested path format based on similar key '{suggested_key}': '{suggested_path}')\n"
                            "2. Skip\n"
                            "Enter choice (1/2): "
                        ).strip()
                        
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    #new_path.mkdir(parents=True, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(Fore.GREEN + f"Saved new directory path: {new_path}")
                    return new_path
                    
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                    
                else:
                    print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2.")
                    return None
### contam_subtr ###
            elif type == 'contam_subtr':
                if info['primary_and_subisotope_same'] == False:
                    key_prefix = "contam_subtr"

                else:
                    key_prefix = "self_subtr"
                if "minus" in key_path:
                    matching_keys =  [key for key in info[f'year{yearofdata}']['filepaths'] if "minus" in key]
                else:
                    matching_keys = [key for key in info if key.startswith(key_prefix)]

                if not matching_keys:
                    suggested_key = None
                    suggested_path = None
                else:
                    suggested_key = matching_keys[0]  # For simplicity, use the first match
                    suggested_path = str(info[f'year{yearofdata}']['filepaths'][suggested_key])
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(
                            "Would you like to:\n"
                            f"1. Enter a new directory name for the key '{key_path}'. \n"
                            f"(Suggested path format based on similar key '{suggested_key}': '{suggested_path}')\n"
                            "2. Skip\n"
                            "Enter choice (1/2): "
                        ).strip()
                        
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    if not new_path.exists():
                        os.makedirs(new_path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(Fore.GREEN + f"Saved new directory path: {new_path}")
                    return new_path
                    
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                    
                else:
                    print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2.")
                    return None
                
### backg_subtr ###
            elif type == 'backg_subtr':
                key_prefix = "backg_subtr"
                for year_key, year_data in info.items():
                    if isinstance(year_data, dict) and 'filepaths' in year_data:
                        for key, dir_path in year_data['filepaths'].items():
                            matching_keys = [key for key in info if key.startswith(key_prefix)]
                if not matching_keys:
                    suggested_path = None
                    suggested_key = None
                else:
                    suggested_key = matching_keys[0]  # For simplicity, use the first match
                    suggested_path = str(info[f'year{yearofdata}']['filepaths'][suggested_key])
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(Fore.CYAN + 
                            "Would you like to:\n"
                            f"1. Enter a new directory name for the key '{key_path}'. \n"
                            f"(Suggested path format based on similar key '{suggested_key}': '{suggested_path}')\n"
                            "2. Skip\n"
                            "Enter choice (1/2): "
                        ).strip()
                        
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    os.makedirs(new_path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(Fore.GREEN + f"Saved new directory path: {new_path}")
                    return new_path
                    
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                    
                else:
                    print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2.")
                    return None
                
### forsum ###
            elif type == 'forsum':
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(Fore.CYAN + 
                        "Would you like to:\n"
                        "1. Enter a new directory name -- stage 1 histograms for summing?\n"
                        "2. Skip\n"
                        "Enter choice (1/2): "
                        ).strip()
                    
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    #os.makedirs(new_path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(Fore.GREEN + f"Saved new directory path: {new_path}")
                    return new_path
                
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                
                else:
                    print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2")
                    return None

### forprotonscalers ###               
            elif type == 'forprotonscalers':
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(Fore.CYAN + 
                        "Would you like to:\n"
                        "1. Enter a new directory name -- stage 0 histograms for proton scalers? \n"
                        "2. Skip\n"
                        "Enter choice (1/2): "
                        ).strip()
                    
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    #new_path.mkdir(parents=True, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(Fore.GREEN + f"Saved new directory path: {new_path}")
                    return new_path
                
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                
                else:
                    print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2.")
                    return None

### sumfile ###
            elif type == 'sumfile':
                if info['primary_and_subisotope_same'] == True:
                    key_prefix = "sumfilepath" 
                    key_suffix_options = ["subset1", "subset2"] 
                    for year_key, year_data in info.items():
                        if isinstance(year_data, dict) and 'filepaths' in year_data:
                            # Find keys that match the prefix and any of the suffix options
                            matching_keys = [key for key in year_data['filepaths'] if key.startswith(key_prefix) and any(key.endswith(suffix) for suffix in key_suffix_options)]

                    if not matching_keys:
                        suggested_path = None
                        suggested_key = None
                    else:
                        suggested_key = matching_keys[0]  # For simplicity, use the first match
                        suggested_path = str(info[f'year{yearofdata}']['filepaths'][suggested_key])
                    print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                    user_choice = input(Fore.CYAN + 
                                "Would you like to:\n"
                                f"1. Enter a new directory name for the key '{key_path}'. \n"
                                f"(Suggested path format based on similar key '{suggested_key}': '{suggested_path}')\n"
                                "(Jayden's suggested format: '/data2/lansce/jr2514/summed_files/Sum_Cd111_startRun#_endRun#.root')\n"
                                "2. Skip\n"
                                "Enter choice (1/2): "
                            ).strip()
                            
                    if user_choice == '1':
                        # Let user input new directory path
                        new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                        new_path = Path(new_dir)
                        #new_path.mkdir(parents=True, exist_ok=True)
                        info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                        save_yaml(yaml_file, info)  # Save the updated YAML
                        print(Fore.GREEN + f"Saved new directory path: {new_path}")
                        return new_path
                        
                    elif user_choice == '2':
                        print("Skipping directory creation.")
                        return None
                        
                    else:
                        print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2.")
                        return None

                else:
                    key_prefix = "sumfilepath"  
                    for year_key, year_data in info.items():
                        if isinstance(year_data, dict) and 'filepaths' in year_data:
                            for key, dir_path in year_data['filepaths'].items():
                                matching_keys = [key for key in info if key.startswith(key_prefix)]
                    if not matching_keys:
                        suggested_path = None
                        suggested_key = None
                    else:
                        suggested_key = matching_keys[0]  # For simplicity, use the first match
                        suggested_path = str(info[f'year{yearofdata}']['filepaths'][suggested_key])
                    print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                    user_choice = input(Fore.CYAN + 
                                "Would you like to:\n"
                                f"1. Enter a new directory name for the key '{key_path}'. \n"
                                f"(Suggested path format based on similar key '{suggested_key}': '{suggested_path}')\n"
                                "2. Skip\n"
                                "Enter choice (1/2): "
                            ).strip()
                            
                    if user_choice == '1':
                        # Let user input new directory path
                        new_dir = input(Fore.CYAN + "Enter the new directory path: ").strip()
                        new_path = Path(new_dir)
                        #new_path.mkdir(parents=True, exist_ok=True)
                        info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                        save_yaml(yaml_file, info)  # Save the updated YAML
                        print(Fore.GREEN + f"Saved new directory path: {new_path}")
                        return new_path
                        
                    elif user_choice == '2':
                        print("Skipping directory creation.")
                        return None
                        
                    else:
                        print(Fore.YELLOW + "Invalid choice. Please enter 1 or 2.")
                        return None



    
    else:       
        print(f"Year 'year{yearofdata}' or 'filepaths' key not found in YAML.")
        return None  # Return None if the structure is not found  
        


            

            