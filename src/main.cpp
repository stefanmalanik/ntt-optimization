#include "functions/basic_ntt.h"
#include "benchmarking/benchmark.h"
#include "testing/test.h"

#include <iostream>
#include <random>
#include <chrono>
#include <string>

using namespace std;

int main(int argc, char** argv){
    bool parsed_cli = false, test = false, benchmark = false;
    string test_flag = "-t", benchmark_flag = "-b", results_folder = "results/default";

    if(argc >= 2){
        int curr_arg_id = 1;
        parsed_cli = true;
        while(curr_arg_id < argc){
            if (argv[curr_arg_id] == test_flag)
            {
                test = true;
                curr_arg_id++;
            }
            else if(argv[curr_arg_id] == benchmark_flag)
            {
                benchmark = true;
                curr_arg_id++;
                // see if next argument exists and if is a folder and not a flag
                if(curr_arg_id < argc && argv[curr_arg_id][0] != '-'){
                    results_folder = argv[curr_arg_id];
                    curr_arg_id++;
                }
            }
            else
            {
                parsed_cli = false;
                break;
            }
        }
    }

    if(!parsed_cli){
        cout << "Usage: './basic-ntt [-t] [-b <results_folder>]' (at least one of -t, -b should be present)" << endl;
        return 1;
    }


    srand(time(NULL));

    if(test)
    {
        cout << "Testing starting...\n";
        bool success = testing::test_function<RecursiveNTT>();
        if (!success)
        {
            cout << "Aborting\n";
            return -1;
        }
    }
    if(benchmark)
    {
        cout << "Benchmarking starting...\n";
        Benchmark B;
        for (int i = 3; i < 25; i++)
        {
            RecursiveNTT ntt(i, 17, 3);
            B.perform_test_and_write(results_folder + "/recursive-ntt", ntt, 5);
            cout << "Finished n = " << (1 << i) << endl;
        }
    }

    return 0;
}
