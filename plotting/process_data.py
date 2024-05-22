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
            try:
                next(csvreader)  # Skip header row
            except StopIteration:
                continue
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


    colors = ['#6A6A6A', '#2C3539', '#008080', 'blue', 'red']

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
        y = d['perf']
        kargs = kargs_plot[0]
        line, = plt.plot(x, y, **kargs, label="Basic NTT")
        # line_annotate("Basic NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    # try:
    #     d = data['ibm']
    #     x = d['n_arr']
    #     y = d['perf']
    #     kargs = kargs_plot[2]
    #     line, = plt.plot(x, y, **kargs)
    #     line_annotate("IBM NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    # except KeyError:
    #     pass

    try:
        d = data['recursive-ntt']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[1]
        line, = plt.plot(x, y, **kargs, label="Recursive NTT")
        # line_annotate("Recursive NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['recursive-ntt-2']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="Recursive w/o copy")
        # line_annotate("Recursive NTT 2", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[4]
        line, = plt.plot(x, y, **kargs, label="Scott")
        # line_annotate("Scott NTT", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass
    
    try:
        d = data['scott-ntt-buffered']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[5]
        line, = plt.plot(x, y, **kargs, label="Scott Buffered")
        # line_annotate("Scott NTT Buffered", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-simd']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[6]
        line, = plt.plot(x, y, **kargs, label="Scott SIMD")
        # line_annotate("Scott NTT SIMD", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-prec']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[3]
        line, = plt.plot(x, y, **kargs, label="Scott PreComp")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['scott-ntt-prec-sr']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[6]
        line, = plt.plot(x, y, **kargs, label="Scott PreComp+SR")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    try:
        d = data['base_cases']
        x = d['n_arr']
        y = d['perf']
        kargs = kargs_plot[7]
        line, = plt.plot(x, y, **kargs, label="Base cases")
        # line_annotate("Scott NTT Prec", line, x[5], xytext=(5, 5), textcoords='offset points', fontsize=11)
    except KeyError:
        pass

    plt.legend()


    plt.savefig(args.output_file, bbox_inches='tight')




if __name__ == '__main__':
    main()

