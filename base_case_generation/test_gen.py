import os
from jinja2 import Environment, FileSystemLoader
import shutil
from collections import namedtuple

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


def make_base_case(template_name, class_name, target_file_name, p):
    func_name = f'fft_base_case{2**p}'

    # Load template
    source_template = env.get_template(template_name)

    # Render template with context
    source_content = source_template.render(class_name=class_name, func_name=func_name, p=p, generate_suffixes=generate_suffixes)

    # Write the rendered content to files
    with open(target_file_name, 'w') as target_file:
        target_file.write(source_content)

def main():
    make_base_case("base_case_template_simd.cpp.j2", "Class", "test_gen_function_base_case.cpp", 5)


if __name__ == "__main__":
    main()



