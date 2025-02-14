from pathlib import Path
import os
import yaml
from ruamel.yaml import YAML
import sys


def save_yaml(file_path, data):
    """Write updated data back to the YAML file."""
    yaml = YAML()
    yaml.preserve_quotes = True  # Preserves quotes around strings if present
    yaml.indent(mapping=2, sequence=4, offset=2)  # Maintain consistent indentation

    with open(file_path, 'w') as file:
        yaml.dump(data, file)



def get_directory(yearofdata, info, key_path, yaml_file, type, primaryelement, primaryisotope, subisotope):
    """Get the directory path from YAML, verify it, and update if necessary."""
    yaml = YAML()
    yaml.preserve_quotes = True
    if f'year{yearofdata}' in info and 'filepaths' in info[f'year{yearofdata}']:
        # Check if the key_path exists
        #if the key_path exists
        if key_path in info[f'year{yearofdata}']['filepaths']:
            dir_path = info[f'year{yearofdata}']['filepaths'][key_path]
            return dir_path  # Get the directory
        #if the key_path does not exist, make it
        else:
            if type == 'get_summed_hists':
                path = Path(info[f'year{yearofdata}']['filepaths'][key_path])  # Convert to a Path object
                if not path.exists():
                    print(f"Summed histograms not found in '{path}'. To sum primary histograms, change yaml file--> sumhists_primary: True")
                else:
                    key_prefix = "sumfilepath"  
                    for year_key, year_data in info.items():
                        if isinstance(year_data, dict) and 'filepaths' in year_data:
                            for key, dir_path in year_data['filepaths'].items():
                                if key.startswith(key_prefix):
                                    suggested_path = str(Path(dir_path).parent)+"/Sum_"+str(primaryelement)+"{isotope}_"+str(yearofdata)+".root"  # Add the parent directory path  

                    print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                    user_choice = input(
                            "Would you like to:\n"
                            f"1. Enter a new directory for the key '{key_path}'? (suggested directory: '{suggested_path}' )\n"
                            "2. Skip\n"
                            "Enter choice (1/2): "
                            ).strip()
                        
                    if user_choice == '1':
                        # Let user input new directory path
                        new_dir = input("Enter the new directory path: ").strip()
                        new_path = Path(new_dir)
                        #new_path.mkdir(parents=True, exist_ok=True)
                        info[f'year{yearofdata}']['filepaths'][key_path] = new_path
                        save_yaml(yaml_file, info)  # Save the updated YAML
                        print(f"Saved new directory path: {new_path}")
                        return new_path
                    
                    elif user_choice == '2':
                        print("Skipping directory creation.")
                        return None
                    
                    else:
                        print("Invalid choice. Please enter 1, or 2.")
                        return None



            elif type == 'contam_subtr':
                key_prefix = "contam_subtr"  
                for year_key, year_data in info.items():
                    if isinstance(year_data, dict) and 'filepaths' in year_data:
                        for key, dir_path in year_data['filepaths'].items():
                            if key.startswith(key_prefix):
                                suggested_path = str(Path(dir_path).parent)+"/"+str(primaryelement)+str(primaryisotope)+"_contamsubtract_"+str(yearofdata)+".root"  # Add the parent directory path  

                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(
                        "Would you like to:\n"
                        f"1. Create this suggested directory '{suggested_path}' for the key '{key_path}'\n"
                        "2. Enter a new directory name\n"
                        "3. Skip\n"
                        "Enter choice (1/2/3): "
                        ).strip()
                    
                if user_choice == '1':
                    # create the path
                    path = Path(suggested_path)
                    os.makedirs(path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(suggested_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(f"Saved directory path: {suggested_path}")
                    return suggested_path
                
                elif user_choice == '2':
                    # Let user input new directory path
                    new_dir = input("Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    os.makedirs(new_path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(f"Saved new directory path: {new_path}")
                    return new_path
                
                elif user_choice == '3':
                    print("Skipping directory creation.")
                    return None
                
                else:
                    print("Invalid choice. Please enter 1, 2, or 3.")
                    return None

            elif type == 'backg_subtr':
                key_prefix = "backg_subtr"
                for year_key, year_data in info.items():
                    if isinstance(year_data, dict) and 'filepaths' in year_data:
                        for key, dir_path in year_data['filepaths'].items():
                            if key.startswith(key_prefix):
                                suggested_path = str(Path(dir_path).parent)+"/"+str(primaryelement)+str(primaryisotope)+"_contam_and_backg_subtracted_"+str(yearofdata)+".root"

                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(
                        "Would you like to:\n"
                        f"1. Create this suggested directory '{suggested_path}' for the key '{key_path}'\n"
                        "2. Enter a new directory name\n"
                        "3. Skip\n"
                        "Enter choice (1/2/3): "
                        ).strip()
                    
                if user_choice == '1':
                    # create the path
                    path = Path(suggested_path)
                    os.makedirs(path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(suggested_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(f"Saved directory path: {suggested_path}")
                    return suggested_path
                
                elif user_choice == '2':
                    # Let user input new directory path
                    new_dir = input("Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    os.makedirs(new_path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(f"Saved new directory path: {new_path}")
                    return new_path
                
                elif user_choice == '3':
                    print("Skipping directory creation.")
                    return None
                
                else:
                    print("Invalid choice. Please enter 1, 2, or 3.")
                    return None
                

            elif type == 'forsum':
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(
                        "Would you like to:\n"
                        "1. Enter a new directory name -- stage 1 histograms for summing?\n"
                        "2. Skip\n"
                        "Enter choice (1/2): "
                        ).strip()
                    
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input("Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    #os.makedirs(new_path, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(f"Saved new directory path: {new_path}")
                    return new_path
                
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                
                else:
                    print("Invalid choice. Please enter 1 or 2")
                    return None
                
            elif type == 'forprotonscalers':
                print(f"Key '{key_path}' not found in 'filepaths' in the yaml file.")
                user_choice = input(
                        "Would you like to:\n"
                        "1. Enter a new directory name -- stage 0 histograms for proton scalers? \n"
                        "2. Skip\n"
                        "Enter choice (1/2): "
                        ).strip()
                    
                if user_choice == '1':
                    # Let user input new directory path
                    new_dir = input("Enter the new directory path: ").strip()
                    new_path = Path(new_dir)
                    #new_path.mkdir(parents=True, exist_ok=True)
                    info[f'year{yearofdata}']['filepaths'][key_path] = str(new_path)
                    save_yaml(yaml_file, info)  # Save the updated YAML
                    print(f"Saved new directory path: {new_path}")
                    return new_path
                
                elif user_choice == '2':
                    print("Skipping directory creation.")
                    return None
                
                else:
                    print("Invalid choice. Please enter 1 or 2.")
                    return None
    else:       
        print(f"Year 'year{yearofdata}' or 'filepaths' key not found in YAML.")
        return None  # Return None if the structure is not found  
        


            

            