#!/bin/bash

set -eux
set -o pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <res_dir>"
    exit 1
fi

res_dir=$1

python3 plotting/process_data.py $res_dir $res_dir/plot.png