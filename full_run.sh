#!/bin/bash

set -eux
set -o pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <res_dir>"
    exit 1
fi

make

bin/nttrun -t -b $1

./plot_script.sh $1


