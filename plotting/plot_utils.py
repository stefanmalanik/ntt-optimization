import matplotlib.pyplot as plt
from matplotlib import ticker, transforms
import numpy as np


import math
import re
import json 
import os


class Plotting:

    def set_plot(size):
        plt.rcParams['font.family'] = 'Serif'
        plt.rcParams['mathtext.fontset'] = 'cm'

        plt.figure(figsize=size)
        plt.title('NTT on Intel i5-9300H, 2.4 GHz', fontsize=11, fontweight='bold', loc='right')
        plt.xlabel('Size of input [$\mathrm{int64}$ elements]', fontsize=10)
        # plt.ylabel('Performance (ops/cycle)', rotation=0, ha='right', va='center', labelpad=20)
        plt.text(0, 1, 'Performance [op/cycle]', rotation=0, va='bottom', ha='left', transform=plt.gca().transAxes, fontsize=10)
        
        ax = plt.gca()

        ax.yaxis.grid(True, color='white', linestyle='-', linewidth=1)
        # ax.yaxis.grid(True, color='white', which='minor', linestyle='--', linewidth=0.5)
        ax.xaxis.grid(False, which='minor')
        ax.xaxis.grid(False)

        ax.set_facecolor('lightgray')
        # plt.margins(0.05)
        plt.xlim(2**2, 2**25)
        # plt.ylim(0, 4)

        ax.set_xscale('log')
        
        ax.xaxis.set_major_locator(ticker.LogLocator(base=2.0, subs=[1])) 
        ax.xaxis.set_minor_locator(ticker.LogLocator(base=2.0, subs=np.arange(1,2, 1)))

        # ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5)) 

        ax.xaxis.set_minor_formatter(ticker.NullFormatter())
        ax.yaxis.set_minor_formatter(ticker.NullFormatter())

        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"${x:.2f}$"))
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"$2^{{{int(math.ceil(math.log2(x)))}}}$"))

        ax.tick_params(axis='x', which='major', labelsize=12)
        ax.tick_params(axis='y', which='major', labelsize=10)
        ax.spines['right'].set_visible(False)
        ax.spines['left'].set_visible(False)

    

