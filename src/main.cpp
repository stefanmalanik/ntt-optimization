#include "benchmarking/benchmark.h"
#include "testing/test.h"
#include "functions/basic_ntt.cpp"

#include <iostream>
#include <random>
#include <chrono>
#include <string>

using namespace std;

int main(int argc, char** argv){
    if(argc < 2){
        cout << "Usage: ./basic-ntt <folder_to_write>" << endl;
        return 1;
    }
    srand(time(NULL));
    Benchmark B;

    // BasicNTT ntt(8, 17, 3);
    BasicNTT_Modif modif_ntt = BasicNTT_Modif();
    test_function(modif_ntt);

    // B.perform_test_and_write("results/basic-ntt", ntt, 10);
    for(int i = 3; i < 25; i++){
        int n = 1 << i;
        BasicNTT ntt(n, 17, 3);
        B.perform_test_and_write(string(argv[1]) + "/basic-ntt", ntt, 5);
        cout << "Finished n = " << n << endl;
    }

    return 0;
}