#!/bin/bash

set -eux
set -o pipefail

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <res_dir> <plot_dir>"
    exit 1
fi

res_dir=$1
plot_dir=$2

python3 plotting/process_data.py $res_dir $plot_dir