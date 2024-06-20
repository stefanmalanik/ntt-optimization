from math import log2
import os
from matplotlib import pyplot as plt
from matplotlib import cm
from plot_utils import Plotting
from line_annot import line_annotate

from pathlib import Path
import csv
import re
import argparse
import json

labels_path = "plotting/labels.json"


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
                standardized_op_cnt = 9 * n * log2(n) + 14 * n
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

def main():
    parser = argparse.ArgumentParser(description='Plot from data.')
    parser.add_argument('input_path', type=str, help='Path to the input directory containing CSV files')
    parser.add_argument('output_path', type=str, help='Path to the output directory to save the plot(s)')
    args = parser.parse_args()


    # colors = ['#6A6A6A', '#2C3539', '#008080', 'blue', 'red']
    linestyles = ["-", "--", "-."]
    markers = ["", "o", "v", "^", ">", "<", "8", "s", "p", "P", "*", "h", "H", "X", "D"]

    # load the function labels
    with open(labels_path, 'r') as file:
        labels = json.load(file)


    data = build_dict_structure(args.input_path)
    num_versions = len(data)
    color_palette = cm.get_cmap('tab10', num_versions).colors
    # Average data (without error bars) for now

    for fname in data.keys():
        for k in data[fname].keys():
            data[fname][k] = [(sum(l) / len(l) if isinstance(l, list) else l) for l in data[fname][k]]



    if not os.path.exists(args.output_path):
        # Create the directory if it doesn't exist
        os.makedirs(args.output_path)

    kargs_idx = 0
    for version in data:
        if version not in labels:
            print(version, " not in labels, skipping.")
            continue
        
        Plotting.set_plot()
        d = data[version]
        x = d['n_arr']
        y = d['cycles']
        # kargs = kargs_plot[kargs_idx]
        kargs = {}
        kargs['color'] = color_palette[kargs_idx]
        kargs['marker'] = markers[(kargs_idx) % len(markers)]
        kargs['linestyle'] = linestyles[(kargs_idx) % len(linestyles)]
        kargs['linewidth'] = 1.5
        kargs['markersize'] = 5
        line, = plt.plot(x, y, **kargs, label=labels[version]["label"])
        # plt.legend()
        line_annotate(labels[version]["label"], line, x[labels[version]["offset"]], xytext=(5, 5), textcoords='offset points', fontsize=9, color=color_palette[kargs_idx])

        plt.savefig(os.path.join(args.output_path, version), bbox_inches='tight')

if __name__ == '__main__':
    main()

