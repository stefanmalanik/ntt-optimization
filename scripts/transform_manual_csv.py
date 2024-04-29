from pathlib import Path
import csv
import re
import argparse


csv_path = Path('scripts/ibm_perf.csv')
with csv_path.open('r') as csvfile:
    n_arr = []
    cycles = []
    perf = []
    csvreader = csv.reader(csvfile)
    next(csvreader)  # Skip header row
    for row in csvreader:
        n_arr.append(int(row[0]))
        cycles.append(float(row[1]))
        perf.append(float(row[3]))

n_arr = [2**i for i in n_arr]
    
write_dir = Path('results') / 'ibm'
write_dir.mkdir(parents=True, exist_ok=True)
for i in range(len(n_arr)):
    curr_file = write_dir / f'ibm_{n_arr[i]}.csv'
    with curr_file.open('w') as csvfile:
        csvwriter = csv.writer(csvfile)
        csvwriter.writerow(['cycles', 'perf'])
        csvwriter.writerow([cycles[i], perf[i]])