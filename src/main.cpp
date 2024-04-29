#include "functions/basic_ntt.h"
#include "benchmarking/benchmark.h"
#include "testing/test.h"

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
    cout << "Testing starting...\n";
    bool success = testing::test_function<BasicNTT_Modif>();
    if(!success) 
    {
        cout << "Aborting\n";
        return -1;
    }
    else cout << "Benchmarking starting...\n";

    // B.perform_test_and_write("results/basic-ntt", ntt, 10);
    for(int i = 3; i < 25; i++){
        BasicNTT ntt(i, 17, 3);
        B.perform_test_and_write(string(argv[1]) + "/basic-ntt", ntt, 5);
        cout << "Finished n = " << (1 << i) << endl;
    }

    return 0;
}