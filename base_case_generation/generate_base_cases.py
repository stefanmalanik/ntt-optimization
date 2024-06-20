import os
from jinja2 import Environment, FileSystemLoader
import shutil
from collections import namedtuple
from pathlib import Path
import sys

LOGN_GENERATIONS = 9    
basecase_list = [1, 3, 4, 5, 6]
use_radix_4 = False

base_cases_function = namedtuple('base_cases_function', ['function_name', 'class_name', 'base_case_template_name', 'scaled_template_name'])

# Create a list of the instances
function_list = [
    # base_cases_function('base_cases',"Base_cases", 'base_case_template.cpp.j2', 'scaled_template.cpp.j2'),
    base_cases_function('base_cases_g_enhanced',"Base_cases_enhanced", 'base_case_template_enhanced.cpp.j2', 'scaled_template_enhanced.cpp.j2'),
    # base_cases_function('base_cases_bit_reversed_enhanced',"Base_cases_bit_reversed_enhanced", 'base_case_template_bit_reversed_enhanced.cpp.j2', 'scaled_template_bit_reversed_enhanced.cpp.j2'),
]

cpp_template_functions =[
    base_cases_function('base_cases_simd',"Base_cases_simd", 'base_case_template_simd.cpp.j2', 'scaled_template_simd.cpp.j2')
]

function_files_source_dir = "function_files"
function_files_destination_dir = '../src/generated_functions/base_cases'

template_directory = "templates"
env = Environment(loader=FileSystemLoader(template_directory), trim_blocks=True, lstrip_blocks=True)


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


def make_source(template_name, target_file_name, class_name):
    # Load template
    source_template = env.get_template(template_name)

    # Render template with context
    source_content = source_template.render(file_name=Path(target_file_name).stem, class_name=class_name, 
                                            max_logn=LOGN_GENERATIONS, base_case_list=basecase_list, use_radix_4=use_radix_4)

    # Write the rendered content to files
    with open(target_file_name, 'w') as target_file:
        target_file.write(source_content)


def make_base_case(template_name, class_name, target_file_name, p):
    func_name = f'fft_base_case{2**p}'

    # Load template
    source_template = env.get_template(template_name)

    # Render template with context
    source_content = source_template.render(class_name=class_name, func_name=func_name, p=p, generate_suffixes=generate_suffixes)

    # Write the rendered content to files
    with open(target_file_name, 'a') as target_file:
        target_file.write(source_content)


def make_scaled_base_case(template_name, class_name, target_file_name, p):
    func_name = f'fft_scaled{2**p}'

    # Load template
    source_template = env.get_template(template_name)

    # Render template with context
    source_content = source_template.render(class_name=class_name, func_name=func_name, p=p, generate_suffixes=generate_suffixes)

    # Write the rendered content to files
    with open(target_file_name, 'a') as target_file:
        target_file.write(source_content)


def generate_base_case_function(function_name, class_name, base_case_template_name, scaled_template_name):
    generate_base_case_function_variable_path(function_name, class_name, base_case_template_name, scaled_template_name, os.path.join(function_files_source_dir, function_name + ".cpp"))



def generate_base_case_function_variable_path(function_name, class_name, base_case_template_name, scaled_template_name, source_code_file):
    # Define the source and destination file paths
    source_header_template = os.path.join('headers/', function_name + ".h.j2")
    target_code_file = os.path.join(function_files_destination_dir, function_name + ".cpp")
    target_header_file = os.path.join(function_files_destination_dir, function_name + ".h")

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

    make_source(source_header_template, target_header_file, class_name)
    print(f"Header file generated")
    
    # Generate base cases for powers of two from 2 till 64
    for p in range(1,9):
        make_base_case(base_case_template_name, class_name, target_code_file, p)
    print(f"Base cases generated")

    # Generate scaled base cases for powers of two from 2 till 64
    for p in range(1,7):
        make_scaled_base_case(scaled_template_name, class_name, target_code_file, p)
    print(f"Scaled base cases generated")

def generate_base_case_no_append(function_name, class_name):
    # Define the source and destination file paths
    source_code_template =  os.path.join('sources/', function_name + ".cpp.j2")
    source_header_template = os.path.join('headers/', function_name + ".h.j2")
    target_code_file = os.path.join(function_files_destination_dir, function_name + ".cpp")
    target_header_file = os.path.join(function_files_destination_dir, function_name + ".h")

    # Ensure the destination directory exists
    os.makedirs(function_files_destination_dir, exist_ok=True)

    make_source(source_code_template, target_code_file, class_name)

    make_source(source_header_template, target_header_file, class_name)
    print(f".cpp and .h files generated for {function_name}")

def main():
    global basecase_list
    global use_radix_4
    if len(sys.argv) != 5:
        print("Wrong usage! Please provide the base case size, radix, base case SIMD size, and radix SIMD size as arguments.")
        sys.exit(1)

    base_case_size = int(sys.argv[1])
    radix = int(sys.argv[2])
    base_case_simd_size = int(sys.argv[3])
    radix_simd = int(sys.argv[4])

    if base_case_simd_size != -1:
        basecase_list = [1] + [i for i in range(3, base_case_simd_size + 1)]
    if radix_simd != -1:
        use_radix_4 = (radix_simd == 2)

    if base_case_size != -1:
        print("Generating base cases for size", base_case_size)
        generate_base_case_function_variable_path('base_cases', "Base_cases", 'base_case_template.cpp.j2', 'scaled_template.cpp.j2', os.path.join("sizes_radices", f"base_cases_b{base_case_size}.cpp"))
    elif radix != -1:
        print("Generating base cases for radix", radix)
        generate_base_case_function_variable_path('base_cases', "Base_cases", 'base_case_template.cpp.j2', 'scaled_template.cpp.j2', os.path.join("sizes_radices", f"base_cases_r{radix}.cpp"))

    for fn in function_list:
        generate_base_case_function(fn.function_name, fn.class_name, fn.base_case_template_name, fn.scaled_template_name)
    for fn in cpp_template_functions:
        generate_base_case_no_append(fn.function_name, fn.class_name)


if __name__ == "__main__":
    main()



