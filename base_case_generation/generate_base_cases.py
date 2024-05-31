import os
from jinja2 import Environment, FileSystemLoader
import shutil

function_files_name = "base_cases"
function_files_source_dir = "function_files"
function_files_destination_dir = '../src/generated_functions/base_cases'

template_directory = "templates"
env = Environment(loader=FileSystemLoader(template_directory), trim_blocks=True, lstrip_blocks=True)
class_name = "Base_cases"


# suffix combinations for variable names
def generate_suffixes(len):
    if len == 0:
        return [""]

    res_prev = generate_suffixes(len-1)

    res = []

    for s in res_prev:
        res.append(s + "p")
    for s in res_prev:
        res.append(s + "m")
    return res

def g_var(n,i):
    return f"g{n}_{i}"

def x_var(num,suffix):
    return f"x{num}" + suffix


def make_base_case(target_file_name, p):
    func_name = f'fft_base_case{2**p}'

    # Load template
    source_template = env.get_template('base_case_template.j2')

    # Render template with context
    source_content = source_template.render(class_name=class_name, func_name=func_name, p=p, x_var=x_var, generate_suffixes=generate_suffixes, g_var=g_var)

    # Write the rendered content to files
    with open(target_file_name, 'a') as target_file:
        target_file.write(source_content)


def make_scaled_base_case(target_file_name, p):
    func_name = f'fft_scaled{2**p}'

    # Load template
    source_template = env.get_template('scaled_template.j2')

    # Render template with context
    source_content = source_template.render(class_name=class_name, func_name=func_name, p=p, x_var=x_var, generate_suffixes=generate_suffixes, g_var=g_var)

    # Write the rendered content to files
    with open(target_file_name, 'a') as target_file:
        target_file.write(source_content)


def main():
    # Define the source and destination file paths
    source_code_file =  os.path.join(function_files_source_dir, function_files_name + ".cpp")
    source_header_file = os.path.join(function_files_source_dir, function_files_name + ".h")
    target_code_file = os.path.join(function_files_destination_dir, function_files_name + ".cpp")
    target_header_file = os.path.join(function_files_destination_dir, function_files_name + ".h")

    # Ensure the destination directory exists
    os.makedirs(function_files_destination_dir, exist_ok=True)

    # Copy the base_case function files to destination for compilation
    try:
        shutil.copy(source_code_file, target_code_file)
        print(f"File '{source_code_file}' successfully copied to '{target_code_file}'")
    except FileNotFoundError:
        print(f"Source file '{source_code_file}' does not exist.")
    except PermissionError:
        print(f"Permission denied: unable to copy file to '{target_code_file}'")
    except Exception as e:
        print(f"An error occurred: {e}")


    try:
        shutil.copy(source_header_file, target_header_file)
        print(f"File '{source_header_file}' successfully copied to '{target_header_file}'")
    except FileNotFoundError:
        print(f"Source file '{source_header_file}' does not exist.")
    except PermissionError:
        print(f"Permission denied: unable to copy file to '{target_header_file}'")
    except Exception as e:
        print(f"An error occurred: {e}")

    # Generate base cases for powers of two from 2 till 64
    for p in range(1,7):
        make_base_case(target_code_file, p)
    print(f"Base cases generated")

    # Generate scaled base cases for powers of two from 2 till 64
    for p in range(1,7):
        make_scaled_base_case(target_code_file, p)
    print(f"Scaled base cases generated")

if __name__ == "__main__":
    main()



