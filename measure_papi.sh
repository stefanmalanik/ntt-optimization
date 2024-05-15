#!/bin/bash

# set -eux
# set -o pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <res_dir>"
    exit 1
fi

make

export PAPI_DIR=$(pwd)/papi/src/install

mkdir -p $PAPI_DIR
cd $(pwd)/papi/src && ./configure --prefix=$(pwd)/install && make && make install && cd -

export PATH=${PAPI_DIR}/bin:$PATH
export LD_LIBRARY_PATH=${PAPI_DIR}/lib:$LD_LIBRARY_PATH
export PAPI_REPORT=1
export PAPI_HL_THREAD_MULTIPLE=0
export PAPI_OUTPUT_DIRECTORY=$(pwd)/measurements/$1

mkdir -p $PAPI_OUTPUT_DIRECTORY

echo "Measuring cycle counters.."

PAPI_EVENTS="PAPI_TOT_CYC,PAPI_STL_ICY,PAPI_FUL_ICY" bin/nttrun -m > $PAPI_OUTPUT_DIRECTORY/cycles.json

echo "Measuring cycle/TLB counters.."

PAPI_EVENTS="PAPI_STL_CCY,PAPI_FUL_CCY,PAPI_TLB_DM" bin/nttrun -m > $PAPI_OUTPUT_DIRECTORY/tlb.json

echo "Measuring instruction counters.."

PAPI_EVENTS="PAPI_LD_INS,PAPI_SR_INS,PAPI_TOT_INS" bin/nttrun -m > $PAPI_OUTPUT_DIRECTORY/instr.json

echo "Measuring cache counters.."

PAPI_EVENTS="PAPI_L1_DCM,PAPI_L2_DCM,PAPI_L3_TCM" bin/nttrun -m > $PAPI_OUTPUT_DIRECTORY/cache.json

echo "Measuring stall counters.."

PAPI_EVENTS="PAPI_MEM_WCY,PAPI_RES_STL" bin/nttrun -m > $PAPI_OUTPUT_DIRECTORY/stall.json








