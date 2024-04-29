from matplotlib import pyplot as plt
from plot_utils import Plotting
from line_annot import line_annotate

from pathlib import Path
import csv
import re
import argparse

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
            next(csvreader)  # Skip header row
            for row in csvreader:
                if n not in results[function_name]:
                    results[function_name][n] = {"cycles": [], "perf": []}
                results[function_name][n]["cycles"].append(float(row[0]))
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
    parser.add_argument('output_file', type=str, help='Path to the output file to save plot')
    args = parser.parse_args()


    colors = ['#6A6A6A', '#2C3539', '#008080']

    kargs_plot = {
        0: {
            'color': 'black',
            'linestyle': '-',
            'marker': 'o',
            'linewidth': 1.5,
            'markersize':0
        },
        1: {
            'color': colors[1],
            'linestyle': '--',
            'marker': '^',
            'linewidth': 1.5,
            'markersize':0
        },
        2: {
            'color': colors[2],
            'linestyle': '-',
            'marker': 's',
            'linewidth': 2,
            'markersize':0
        },
    }

    line_configs = {
        "basic-ntt": {
            "kargs": 0,
            "label": "Basic NTT",
            "using_annot": True
        }
    }

    data = build_dict_structure(args.input_path)

    # Average data (without error bars) for now

    for fname in data.keys():
        for k in data[fname].keys():
            data[fname][k] = [(sum(l) / len(l) if isinstance(l, list) else l) for l in data[fname][k]]

    Plotting.set_plot()

    for fname, d in data.items():
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[line_configs[fname]["kargs"]]
        line, = plt.plot(x, y, **kargs)
        if(line_configs[fname]['using_annot']):
            line_annotate(line_configs[fname]["label"], line, x[-2], xytext=(5, 5), textcoords='offset points', fontsize=11)

    plt.savefig(args.output_file, bbox_inches='tight')




if __name__ == '__main__':
    main()

