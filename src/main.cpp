#include "benchmarking/benchmark.h"
#include "functions/naive_ntt.cpp"

#include <iostream>

using namespace std;

int main(int argc, char** argv){
    Benchmark B;

    NaiveNTT ntt(8, 17, 3);

    for (int i = 0; i < 8; i++)
    {
        cout << ntt.x[i] << " ";
    }
    cout << endl;

    int n_runs = 1;
    cout << B.evaluate(ntt, n_runs) << endl;

    for (int i = 0; i < 8; i++)
    {
        cout << ntt.x[i] << " ";
    }
    cout << endl << n_runs << endl;

    cout << B.get_perf(ntt, n_runs) << endl;


    return 0;
}