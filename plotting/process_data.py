from math import log2
from matplotlib import pyplot as plt
from matplotlib import colormaps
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
    parser.add_argument('output_file', type=str, help='Path to the output file to save plot')
    args = parser.parse_args()


    # colors = ['#6A6A6A', '#2C3539', '#008080', 'blue', 'red']
    linestyles = ["-", "--", "-."]
    markers = ["", "o", "v", "^", ">", "<", "8", "s", "p", "P", "*", "h", "H", "X", "D"]

    labels = {"basic-ntt": "Basic NTT",
              "recursive-ntt-2": "Recursive NTT",
              "scott-ntt": "Scott NTT",
              "scott-ntt-prec": "Precomputations",
              "scott-ntt-prec-sr": "Precomputations + Strength Reduction",
              "scott-ntt-redopt": "Optimized Reduction",
              "scott-ntt-barrett": "Barrett Reduction",
              "scott-ntt-plus": "Strided G Access",
              "scott-ntt-bite": "Bit Inversed Inputs",
              "base-cases-bc-16-r-2": "Base Case 16, Radix 2",
              "base-cases-g-enhanced-bc-16-r-2": "Enhanced G, Base Case 16, Radix 2",
              "scott-ntt-simd": "Scott NTT SIMD",
              "scott-ntt-inv-simd": "SIMD w/ Bit Inversed Inputs",
              "scott-ntt-buffered": "Scott NTT Buffered",
              "base-cases-simd-1-3-4-5-6": "SIMD with Generated BCs 1, 3-6",
              "base-cases-simd-3-4-5-6": "SIMD with Generated BCs 3-6",
              "simd-based-8": "SIMD with BC 8",
              "simd-based-16a" : "SIMD with BC 16 Variant A",
              "simd-based-16b" : "SIMD with BC 16 Variant B",
              "simd-based": "SIMD"}

    data = build_dict_structure(args.input_path)
    num_versions = len(data)
    color_palette = colormaps.get_cmap('tab10').colors[:num_versions]
    # Average data (without error bars) for now

    for fname in data.keys():
        for k in data[fname].keys():
            data[fname][k] = [(sum(l) / len(l) if isinstance(l, list) else l) for l in data[fname][k]]

    Plotting.set_plot()

    kargs_idx = 0
    for version in data:
        if version not in labels:
            print(version, " not in labels, skipping.")
            continue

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
        line, = plt.plot(x, y, **kargs, label=labels[version])
        kargs_idx += 1

    plt.legend()

    plt.savefig(args.output_file, bbox_inches='tight')


if __name__ == '__main__':
    main()

