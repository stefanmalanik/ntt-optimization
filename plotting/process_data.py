from math import log2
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
    parser.add_argument('output_file', type=str, help='Path to the output file to save plot')
    args = parser.parse_args()


    # colors = ['#6A6A6A', '#2C3539', '#008080', 'blue', 'red']
    linestyles = ["-", "--", "-.", ":"]
    markers = ["o", "v", "^", ">", "<", "h", "s", "*"]

    # load the function labels
    labels = {
        # "basic-ntt": {"label": "Basic (iterative) NTT", "offset": 5, "index": 0},
        # "recursive-ntt-2": {"label": "Recursive NTT", "offset": 5, "index": 1},
        # "scott-ntt": {"label": "SNTT", "offset": 5, "index": 2},
        # "scott-ntt-prec": {"label": "SNTT Precomputations", "offset": 5, "index": 3},
        # "scott-ntt-prec-sr": {"label": "SNTT Precomputations + Strength Reduction", "offset": 5, "index": 4},
        # "scott-ntt-redopt": {"label": "SNTT Optimized Reduction", "offset": 5, "index": 5},
        # "scott-ntt-barrett": {"label": "SNTT Barrett Reduction", "offset": 5, "index": 6},
        # "scott-ntt-plus": {"label": "SNTT Strided G Access", "offset": 5, "index": 7},
        # "scott-ntt-bite": {"label": "SNTT Bit Inversed Inputs", "offset": 5, "index": 8},
        # "base-cases-bc-8-r-2": {"label": "Base Case 8, Radix 2", "offset": 5, "index": 9},
        # "base-cases-bc-16-r-2": {"label": "Base Case 16, Radix 2", "offset": 5, "index": 10},
        # "base-cases-bc-32-r-2": {"label": "Base Case 32, Radix 2", "offset": 5, "index": 11},
        # "base-cases-bc-64-r-2": {"label": "Base Case 64, Radix 2", "offset": 5, "index": 12},
        # "base-cases-bc-16-r-4": {"label": "Base Case 16, Radix 4", "offset": 5, "index": 13},
        # "base-cases-g-enhanced-bc-8-r-2": {"label": "BC 8, Radix 2, Strided G", "offset": 5, "index": 14},
        # "base-cases-g-enhanced-bc-16-r-2": {"label": "BC 16, Radix 2, Strided G", "offset": 5, "index": 15},
        # "base-cases-g-enhanced-bc-32-r-2": {"label": "BC 32, Radix 2, Strided G", "offset": 5, "index": 16},
        # "base-cases-g-enhanced-bc-64-r-2": {"label": "BC 64, Radix 2, Strided G", "offset": 5, "index": 17},
        # "base-cases-g-enhanced-bc-16-r-4": {"label": "BC 16, Radix 4, Strided G", "offset": 5, "index": 18},
        "scott-ntt-simd": {"label": "SNTT SIMD", "offset": 5, "index": 8},
        "scott-ntt-inv-simd": {"label": "SNTT SIMD Bit Inversed Inputs", "offset": 15, "xytext": [0, 10],  "index": 24},
        "scott-ntt-buffered": {"label": "SNTT Buffered", "offset": 4, "index": 27},
        # "simd-based-8": {"label": "BC 8, Radix 2, SIMD", "offset": 5, "index": 13},
        # "simd-based-16a" : {"label": "BC 16, Radix 2, SIMD a)", "offset": 5, "index": 23},
        # "simd-based-16b" : {"label": "BC 16, Radix 2, SIMD b)", "offset": 5, "index": 24},
        # "base-cases-simd-4": {"label": "BC 16, Radix 2, SIMD", "offset": 5, "index": 25},
        # "base-cases-simd-1-3-4-5-6": {"label": "BCs (1, 3-6), Radix 2, SIMD", "offset": 5, "index": 26},
        # "base-cases-simd-3-4-5-6": {"label": "BCs 3-6, Radix 2, SIMD", "offset": 5, "index": 27},
        # "base-cases-simd-1-3-4-5-6-r4": {"label": "BCs (1, 3-6), Radix 4, SIMD", "offset": 5, "index": 28},
        "ibm": {"label": "IBM", "offset": 3, "linewidth": 2, "index": 0},
        # "fntt": {"label": "Faster NTT", "offset": 5, "index": 13},
        # "fntt-avx2": {"label": "Faster NTT (AVX2)", "offset": 5, "index": 19}
    }


    data = build_dict_structure(args.input_path)
    num_versions = 40
    color_palette = cm.get_cmap('tab10', num_versions).colors
    # Average data (without error bars) for now

    for fname in data.keys():
        for k in data[fname].keys():
            data[fname][k] = [(sum(l) / len(l) if isinstance(l, list) else l) for l in data[fname][k]]

    Plotting.set_plot()

    for version in data:
        if version not in labels:
            print("Skipping ", version)
            continue

        d = data[version]
        x = d['n_arr']
        y = d['perf'] if version == 'ibm' else d['cycles']
        kargs_idx = labels[version]['index']
        # kargs = kargs_plot[kargs_idx]
        kargs = {}
        kargs['color'] = color_palette[kargs_idx]
        kargs['marker'] = markers[int(kargs_idx) % len(markers)]
        kargs['linestyle'] = linestyles[(kargs_idx) % len(linestyles)]
        kargs['linewidth'] = 1.5 if 'linewidth' not in labels[version] else labels[version]['linewidth']
        kargs['markersize'] = 4
        line, = plt.plot(x, y, **kargs, label=labels[version]["label"])
        xytext = (5, 5) if 'xytext' not in labels[version] else labels[version]['xytext']
        line_annotate(labels[version]["label"], line, x[labels[version]["offset"]], xytext=xytext, textcoords='offset points', fontsize=9, color=color_palette[kargs_idx])
        kargs_idx += 1

    # plt.legend()

    plt.savefig(args.output_file, bbox_inches='tight')


if __name__ == '__main__':
    main()

