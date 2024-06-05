from math import log2
from matplotlib import pyplot as plt
from matplotlib import cm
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


    colors = ['#6A6A6A', '#2C3539', '#008080', 'blue', 'red']
    color_palette = cm.get_cmap('viridis', 10).colors

    kargs_plot = {
        0: {
            'color': 'black',
            'linestyle': '-',
            'marker': 'o',
            'linewidth': 1.5,
            'markersize':5
        },
        1: {
            'color': colors[1],
            'linestyle': '--',
            'marker': '^',
            'linewidth': 1.5,
            'markersize':5
        },
        2: {
            'color': colors[2],
            'linestyle': '-',
            'marker': 's',
            'linewidth': 2,
            'markersize':0
        },
        3: {
            'color': colors[1],
            'linestyle': '--',
            'marker': 'x',
            'linewidth': 1.5,
            'markersize':0
        },
        4: {
            'color': colors[3],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        5: {
            'color': colors[4],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        6: {
            'color': colors[1],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        7: {
            'color': colors[0],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        8: {
            'color': color_palette[0],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        9: {
            'color': color_palette[1],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        10: {
            'color': color_palette[2],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        11: {
            'color': color_palette[3],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        12: {
            'color': color_palette[4],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        13: {
            'color': color_palette[5],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        14: {
            'color': color_palette[6],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        15: {
            'color': color_palette[7],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        16: {
            'color': color_palette[8],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
        17: {
            'color': color_palette[9],
            'linestyle': '-',
            'marker': 'v',
            'linewidth': 1.5,
            'markersize':0
        },
    }

    data = build_dict_structure(args.input_path)

    # Average data (without error bars) for now

    for fname in data.keys():
        for k in data[fname].keys():
            data[fname][k] = [(sum(l) / len(l) if isinstance(l, list) else l) for l in data[fname][k]]

    Plotting.set_plot()

    try:
        d = data['basic-ntt-modif']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[0]
        line, = plt.plot(x, y, **kargs, label="Basic NTT")
        # line_annotate("Basic NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['ibm']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[2]
        line, = plt.plot(x, y, **kargs, label="_IBM NTT")
        line_annotate("IBM NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['fntt']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[8]
        line, = plt.plot(x, y, **kargs, label="_FasterNTT")
        line_annotate("FasterNTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['fntt-avx2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[10]
        line, = plt.plot(x, y, **kargs, label="_FasterNTT AVX2")
        line_annotate("FasterNTT AVX2", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    # try:
    #     d = data['recursive-ntt']
    #     x = d['n_arr']
    #     y = d['cycles']
    #     kargs = kargs_plot[1]
    #     line, = plt.plot(x, y, **kargs, label="Recursive NTT")
    #     # line_annotate("Recursive NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    # except KeyError:
    #     pass

    try:
        d = data['recursive-ntt-2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="Recursive w/o copy")
        # line_annotate("Recursive NTT 2", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[4]
        line, = plt.plot(x, y, **kargs, label="Scott")
        # line_annotate("Scott NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-bite']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[6]
        line, = plt.plot(x, y, **kargs, label="Scott Bit-inversed")
        # line_annotate("Scott NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-buffered']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[5]
        line, = plt.plot(x, y, **kargs, label="Scott Buffered")
        # line_annotate("Scott NTT Buffered", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-simd']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[6]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-inv-simd']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[2]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD With Bit Inversion")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['simd-based']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD + Base8")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['simd-based-8']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD + Base8")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['simd-based-16a']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[2]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD + Base16 Variant A")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['simd-based-16b']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[1]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD + Base16 Variant B")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base-cases-simd-1-3-4-5-6']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[7]
        line, = plt.plot(x, y, **kargs, label="SIMD Base Cases")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['simd-scaled-4']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="SIMD Scaled 4")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-prec']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="Scott PreComp")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-plus']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[7]
        line, = plt.plot(x, y, **kargs, label="Scott PLus")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base-cases-bc-r-2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[17]
        line, = plt.plot(x, y, **kargs, label="Base cases Bnone R2")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base-cases-bc-2-r-2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[8]
        line, = plt.plot(x, y, **kargs, label="Base cases B2 R2")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base-cases-bc-4-r-2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[9]
        line, = plt.plot(x, y, **kargs, label="Base cases B4 R2")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    # try:
    #     d = data['base-cases-bc-8-r-2']
    #     x = d['n_arr']
    #     y = d['cycles']
    #     kargs = kargs_plot[10]
    #     line, = plt.plot(x, y, **kargs, label="Base cases B8 R2")
    #     # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    # except KeyError:
    #     pass

    try:
        d = data['base-cases-g-enhanced-bc-16-r-2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[12]
        line, = plt.plot(x, y, **kargs, label="Base cases g-enhanced B16 R2")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base-cases-bc-16-r-2']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[11]
        line, = plt.plot(x, y, **kargs, label="Base cases B16 R2")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass



    # try:
    #     d = data['base-cases-bc-32-r-2']
    #     x = d['n_arr']
    #     y = d['cycles']
    #     kargs = kargs_plot[12]
    #     line, = plt.plot(x, y, **kargs, label="Base cases B32 R2")
    #     # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    # except KeyError:
    #     pass


    # try:
    #     d = data['base-cases-bc-64-r-2']
    #     x = d['n_arr']
    #     y = d['cycles']
    #     kargs = kargs_plot[13]
    #     line, = plt.plot(x, y, **kargs, label="Base cases B64 R2")
    #     # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    # except KeyError:
    #     pass

    # try:
    #     d = data['base-cases-bc-2-4-8-16-32-64-r-2']
    #     x = d['n_arr']
    #     y = d['cycles']
    #     kargs = kargs_plot[14]
    #     line, = plt.plot(x, y, **kargs, label="Base cases Ball R2")
    #     # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    # except KeyError:
    #     pass

    try:
        d = data['base-cases-bc-16-r-4']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[15]
        line, = plt.plot(x, y, **kargs, label="Base cases B16 R4")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base-cases-bc-16-r-64']
        x = d['n_arr']
        y = d['cycles']
        kargs = kargs_plot[16]
        line, = plt.plot(x, y, **kargs, label="Base cases B16 R64")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    plt.legend()


    plt.savefig(args.output_file, bbox_inches='tight')




if __name__ == '__main__':
    main()

