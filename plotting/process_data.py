from math import log2
from matplotlib import pyplot as plt
from matplotlib import cm
import matplotlib as mpl
mpl.rcParams['text.usetex'] = False
# mpl.rcParams['text.latex.preamble'] = [r'\usepackage{amsmath}']
from matplotlib import patheffects
from plot_utils import Plotting
from line_annot import line_annotate
import os
import pandas as pd

from pathlib import Path
import csv
import re
import argparse
import json

labels_path = "plotting/labels.json"


#FIXED!!
def get_standardized_op_count(n):
    return 9 * n * log2(n) / 2 + 14 * n

def build_dict_structure(root_dir):
    results = {}

    root_path = Path(root_dir)
    for csv_path in root_path.rglob("*.csv"):
        match = re.match(r"(.*)_(\d+)", csv_path.stem)
        function_name, n = match.groups()
        n = int(n)

        if function_name not in results:
            results[function_name] = {}

        with open(csv_path, 'r') as csvfile:
            csvreader = csv.reader(csvfile)
            try:
                next(csvreader)  # Skip header row
            except StopIteration:
                continue
            for row in csvreader:
                if n not in results[function_name]:
                    results[function_name][n] = {"cycles": [], "perf": []}
                if len(row) == 0:
                    continue
                curr_cycle_cnt = float(row[0])
                standardized_op_cnt = 9 * (n // 2) * log2(n) + 14 * n
                results[function_name][n]["cycles"].append(standardized_op_cnt / curr_cycle_cnt)
                results[function_name][n]["perf"].append(float(row[1]))

    processed_results = {}

    for fname in results.keys():
        processed_results[fname] = {"cycles": [], "perf": []}
        n_arr = list(results[fname].keys())
        n_arr.sort()

        processed_results[fname]["n_arr"] = n_arr
        for n in n_arr:
            processed_results[fname]["cycles"].append(list(results[fname][n]["cycles"]))
            processed_results[fname]["perf"].append(list(results[fname][n]["perf"]))

    return processed_results

def build_dataframe(root_dir):
    results = pd.DataFrame()

    root_path = Path(root_dir)
    for csv_path in root_path.rglob("*.csv"):
        match = re.match(r"(.*)_(\d+)", csv_path.stem)
        function_name, n = match.groups()
        n = int(n)

        with open(csv_path, 'r') as csvfile:
            part_df = pd.read_csv(csvfile)
            part_df.columns = part_df.columns.str.replace(' ', '')
            part_df.columns = part_df.columns.str.upper()
            part_df["N"] = n
            part_df["FUNCTION_NAME"] = function_name
            part_df = part_df.groupby(['N', 'FUNCTION_NAME']).mean().reset_index()
            results = pd.concat([results, part_df], ignore_index=True)
        
    results = results.sort_values(by=['FUNCTION_NAME', 'N'], ignore_index=True)
    results["STD_INS"] = results["N"].apply(get_standardized_op_count)
    results["STD_PERF"] = results["STD_INS"] / results["CYCLES"]
    return results

def create_cache_line(n, label, lw):
    plt.axvline(x=n, color='darkred' ,alpha=0.7, linestyle='-', linewidth=lw)

    # Add a label at the bottom
    annot_opts = {'xytext': (5, 5), 'style': 'italic', 'textcoords': 'offset points', 'ha': 'left', 'va': 'bottom', 'fontsize': 11}
    text = plt.annotate(label, (n, 0), color='darkred', **annot_opts)
    text.set_path_effects([patheffects.Stroke(linewidth=1.5, foreground='white'), patheffects.Normal()])

def main():
    parser = argparse.ArgumentParser(description='Plot from data.')
    parser.add_argument('input_path', type=str, help='Path to the input directory containing CSV files')
    parser.add_argument('output_path', type=str, help='Path to the output directory to save plot(s)')
    args = parser.parse_args()

    # colors = ['#6A6A6A', '#2C3539', '#008080', 'blue', 'red']
    linestyles = ["-", "--", "-.", ":"]
    markers = ["o", "v", "^", ">", "<", "h", "s", "*"]

    # data = build_dict_structure(args.input_path)
    data = build_dataframe(args.input_path)
    num_versions = 10
    color_palette = cm.get_cmap('Set1', num_versions).colors
    # Average data (without error bars) for now

    # for fname in data.keys():
    #     for k in data[fname].keys():
    #         data[fname][k] = [(sum(l) / len(l) if isinstance(l, list) else l) for l in data[fname][k]]

    # load the function labels
    if not os.path.exists(args.output_path):
        # Create the directory if it doesn't exist
        os.makedirs(args.output_path)
    label_files = {}
    labels_dir = Path('./plotting/labels').glob('*.json')
    for json_file in labels_dir:
        file_name = str(json_file.stem)
        with open(json_file, 'r') as f:
            json_content = json.load(f)
            label_files[file_name] = json_content

    # make the plots
    for file_name, labels in label_files.items():
        print("Processing ", file_name)
        Plotting.set_plot(labels['figsize'] if 'figsize' in labels else (6, 4))
        
        y_max = 0
        for version in labels:
            if version == "figsize":
                continue
            elif version not in data['FUNCTION_NAME'].values:
                print("Skipping ", version)
                continue

            d = data[data['FUNCTION_NAME'] == version].reset_index()
            x = d['N']
            y = d['PERF'] if version == 'ibm' else d['STD_PERF']

            y_max = max(max(y), y_max)

            curr_lab = labels[version]

            kargs_idx = curr_lab['index'] if 'index' in curr_lab else 0
            # kargs = kargs_plot[kargs_idx]
            kargs = {}
            kargs['label'] = curr_lab['label']
            kargs['color'] = color_palette[kargs_idx] if 'color' not in curr_lab else curr_lab['color']
            if 'colortab' in curr_lab:
                kargs['color'] = cm.tab20b(int(curr_lab['colortab']))
            if 'alpha' in curr_lab:
                kargs['color'] = (kargs['color'][0], kargs['color'][1], kargs['color'][2], curr_lab['alpha'])
            kargs['marker'] = markers[int(kargs_idx) % len(markers)] if 'marker' not in curr_lab else curr_lab['marker']
            kargs['linestyle'] = linestyles[(kargs_idx) % len(linestyles)] if 'linestyle' not in curr_lab else curr_lab['linestyle']
            kargs['linewidth'] = 1.5 if 'linewidth' not in curr_lab else curr_lab['linewidth'] 
            kargs['markersize'] = 4
            line, = plt.plot(x, y, **kargs)
            xytext = (5, 5) if 'xytext' not in curr_lab else curr_lab['xytext']

            annot_opts = {'xytext': xytext, 'textcoords': 'offset points', 'fontsize': 10}
            if 'angled' in curr_lab:
                text = line_annotate(kargs['label'], line, x[curr_lab["offset"]], **annot_opts, c=kargs['color'])
                text.set_path_effects([patheffects.Stroke(linewidth=1.5, foreground='white'), patheffects.Normal()])
            else:
                annot_opts['ha'] = 'center'
                closest_index = curr_lab["offset"]
                text = plt.annotate(kargs['label'], (x[closest_index], y[closest_index]), **annot_opts, c=(kargs['color'][0], kargs['color'][1], kargs['color'][2], 0.7 if kargs['color'][3] != 1.0 else 1.0))
                text.set_path_effects([patheffects.Stroke(linewidth=1.5, foreground='white'), patheffects.Normal()])
            kargs_idx += 1

        # plt.legend()
        # Set proper y ranges
        plt.ylim(0, y_max * 1.1)
        create_cache_line(2**10, 'L1', 1)
        create_cache_line(2**13, 'L2', 1.5)
        create_cache_line(2**18, 'L3', 2)
        plt.savefig(os.path.join(args.output_path, file_name + '.pdf'), bbox_inches='tight')

if __name__ == '__main__':
    main()

