#include "functions/basic_ntt.h"
#include "functions/recursive_ntt.h"
#include "functions/scott_ntt.h"
#include "benchmarking/benchmark.h"
#include "testing/test.h"
#include "functions/scott_tp_stride_el_ntt.h"
#include "functions/base_cases.h"


#include <iostream>
#include <fstream>
#include <filesystem>
#include <random>
#include <chrono>
#include <string>
#include <map>

using namespace std;

void load_params(string path, map<ll, vector<ll>> &params){
    // Check if path exists
    if(!filesystem::exists(path))
    {
        cout << "Param file " << path << " does not exist" << endl;
        exit(1);
    }
    ifstream file(path);
    string line;
    while(getline(file, line)){
        vector<ll> curr = testing::get_lls_on_separator(line.c_str(), ',');
        params[curr[0]] = curr;
    }
}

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

    vector<unique_ptr<NTTFactoryBase>> factories;
    factories.push_back(make_unique<NTTFactory<BasicNTT_Modif>>());
    // factories.push_back(make_unique<NTTFactory<RecursiveNTT>>());
    factories.push_back(make_unique<NTTFactory<RecursiveNTT2>>());
    // factories.push_back(make_unique<NTTFactory<ScottNTT_TP_stride_el>>());
    // factories.push_back(make_unique<NTTFactory<ScottNTT_Prec>>());
    factories.push_back(make_unique<NTTFactory<ScottNTT>>());
    factories.push_back(make_unique<NTTFactory<ScottNTT_SIMD>>());
    factories.push_back(make_unique<NTTFactory<ScottNTT_Prec_SR>>());
    factories.push_back(make_unique<NTTFactory<Base_cases>>());

    // auto x = factories[1]->create(3, 17, 3);
    // x->reinitialize();

    // cout << "YES\n\n\n\n";
    // x->run();

    // exit(0);

    for (auto &factory : factories)
    {
        cout << "Factory registered: " << factory->get_name() << endl;
    }

    if(test)
    {
        cout << "Testing starting...\n";
        for (auto &factory : factories)
        {
            cout << "Testing: " << factory->get_name() << endl;
            bool success = testing::test_function(*factory);
            if (!success)
            {
                cout << "Aborting\n";
                return -1;
            }
        }
    }
    if(benchmark)
    {
        cout << "Benchmarking starting...\n";
        Benchmark B;

        map<ll, vector<ll>> params;

        load_params("tests/params.txt", params);

        for(auto& factory : factories){
            cout << "Benchmarking: " << factory->get_name() << endl;
            for (int logn = 3; logn < 25; logn++)
            {
                ll q = params[logn][1];
                ll w = params[logn][2];
                unique_ptr<BaseNTT> fun = factory->create(logn, q, w);
                B.perform_test_and_write(results_folder + "/runs", *fun, 5);
                cout << "Finished n = " << (1 << logn) << endl;
            }
        }

    }

    return 0;
}
