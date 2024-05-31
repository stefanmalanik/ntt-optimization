# Team 42 - Number Theoretic Transform


## Description

This project implements a program that calculates number theoretic transforms (NTTs), which are Fast Fourier Transforms in the ring Z/pZ for a prime p instead of in the field of complex numbers. 

The entire NTT algorithm is wrapped into a class structure that performs validation and benchmarks multiple implementations. 


We start with an iterative Cooley-Tuckey NTT algorithm from https://eprint.iacr.org/2017/727.pdf (algorithm 1, page 4) and then transform it into a recursive version, taking inspiration from https://users.ece.cmu.edu/franzf/papers/gttse07.pdf (pages 52-53).

The compiler that is used is `g++`.

## Building the project

### From the project root:
`make`

This includes code generation.

### Explicitly run code generation:
`make regen`

### For generating test cases:
`cd tests`

`python3 generate_tests.py`

## Usage

bin/basic-ntt [-t] [-b <results_folder>] [-f <static_function_name1> <static_function_name2> ...] [-r \<min:max\>]

- `t`: 
    Run tests

- `b`: 
    Run benchmark and output in corresponding folder

- `f`: 
    Consider only a subset of functions by listing their static name. 

    If omitted, all functions are included.

- `r`: 
    Specify a range representing the logarithmic input size (e.g. 5:8 -> inputs of size 32, 64, 128). 
    Only relevant for benchmarking.

    If omitted, a default range of 3:25 is selected.   

