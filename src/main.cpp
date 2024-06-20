#include <iostream>
#include <fstream>
#include <filesystem>
#include <random>
#include <chrono>
#include <string>
#include <map>
#include <algorithm>

#include "functions/basic_ntt.h"
#include "functions/recursive_ntt.h"
#include "functions/scott_ntt.h"
#include "functions/scott_tp_stride_el_ntt.h"
#include "functions/scott_ntt_simd.h"
#include "functions/scott_ntt_inv_simd.h"
#include "functions/scott_ntt_plus.h"
#include "functions/scott_ntt_bite.h"
#include "functions/scott_ntt_barrett.h"

#include "functions/simd_based/simd_based_8.h"
#include "functions/simd_based/simd_scaled_4.h"
#include "functions/simd_based/simd_based_16.h"

#include "generated_functions/base_cases/base_cases.h"
#include "generated_functions/base_cases/base_cases_g_enhanced.h"
#include "generated_functions/base_cases/base_cases_simd.h"

#include "benchmarking/benchmark.h"
#include "testing/test.h"

using namespace std;

constexpr SIZ MAX_N_TESTING = 15;
constexpr SIZ MAX_N_BENCHMARKING = 25;

// Must follow the formula: actual_cache_size (bytes) * associativity
constexpr SIZ CACHE_SIZE = 32 * (1 << 20);

void load_params(string path, map<DAT, vector<DAT>> &params){
    // Check if path exists
    if(!filesystem::exists(path))
    {
        cout << "Param file " << path << " does not exist" << endl;
        exit(1);
    }
    ifstream file(path);
    string line;
    while(getline(file, line)){
        vector<DAT> curr = testing::get_lls_on_separator(line.c_str(), ',');
        params[curr[0]] = curr;
    }
}

void parse_range(const string& input, SIZ& x, SIZ& y) {
    size_t colon_pos = input.find(':');
    if (colon_pos != string::npos) {
        // Input is of the form x:y
        x = stoi(input.substr(0, colon_pos));
        y = stoi(input.substr(colon_pos + 1));
    } else {
        cerr << "Invalid range format." << endl;
        exit(1);
    }
}

int main(int argc, char** argv){
bool parsed_cli = false, test = false, benchmark = false;
    string test_flag = "-t", benchmark_flag = "-b", function_flag = "-f", range_flag = "-r";
    string results_folder = "results/default", range = "3:25";
    vector<string> function_names;

    if (argc >= 2) {
        int curr_arg_id = 1;
        parsed_cli = true;
        while (curr_arg_id < argc) {
            if (argv[curr_arg_id] == test_flag) {
                test = true;
                curr_arg_id++;
            } else if (argv[curr_arg_id] == benchmark_flag) {
                benchmark = true;
                curr_arg_id++;
                if (curr_arg_id < argc && argv[curr_arg_id][0] != '-') {
                    results_folder = argv[curr_arg_id];
                    curr_arg_id++;
                }
            } else if (argv[curr_arg_id] == function_flag) {
                curr_arg_id++;
                while (curr_arg_id < argc && argv[curr_arg_id][0] != '-') {
                    function_names.push_back(argv[curr_arg_id]);
                    curr_arg_id++;
                }
            } else if (argv[curr_arg_id] == range_flag) {
                curr_arg_id++;
                if (curr_arg_id < argc && argv[curr_arg_id][0] != '-') {
                    range = argv[curr_arg_id];
                    curr_arg_id++;
                }
            } else {
                parsed_cli = false;
                break;
            }
        }
    }

    if (!parsed_cli || (!test && !benchmark)) {
        cout << "Usage: 'bin/basic-ntt [-t] [-b <results_folder>] [-f <static_function_name1> <static_function_name2> ...] [-r <min:max>]'\n";
        cout << "Note: At least one of -t or -b should be present.\n";
        return 1;
    }

    SIZ min_n, max_n;
    parse_range(range, min_n, max_n);


    srand(time(NULL));

    vector<unique_ptr<NTTFactoryBase>> all_factories;
    // all_factories.push_back(make_unique<NTTFactory<BasicNTT_Modif>>());
    // all_factories.push_back(make_unique<NTTFactory<RecursiveNTT>>());
    all_factories.push_back(make_unique<NTTFactory<RecursiveNTT2>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_TP_stride_el>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_Prec_SR>>());    
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_RedOpt>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_Barrett>>());
    all_factories.push_back(make_unique<NTTFactory<Base_cases>>());
    all_factories.push_back(make_unique<NTTFactory<Base_cases_enhanced>>());
    all_factories.push_back(make_unique<NTTFactory<Base_cases_simd>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_SIMD>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_Inv_SIMD>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_Prec>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTTPlus>>());
    all_factories.push_back(make_unique<NTTFactory<ScottNTT_Bite>>());
    all_factories.push_back(make_unique<NTTFactory<SIMD_Based_8>>());
    all_factories.push_back(make_unique<NTTFactory<SIMD_Based_16A>>());
    all_factories.push_back(make_unique<NTTFactory<SIMD_Based_16B>>());
    all_factories.push_back(make_unique<NTTFactory<SIMD_Scaled_4>>());


    vector<unique_ptr<NTTFactoryBase>> factories;

    for (auto &factory : all_factories)
    {
        if (function_names.empty()){
            factories.push_back(move(factory));
            continue;
        }
        for(auto& name : function_names){
            if(factory->get_name().find(name) == 0){
                factories.push_back(move(factory));
                break;
            }
        }
    }

    for (auto &factory : factories)
    {
        cout << "Factory registered: " << factory->get_name() << endl;
    }

    if(test)
    {
        cout << "Testing starting...\n";
        Injector inj(1 << MAX_N_TESTING);
        vector<bool> results;
        for (auto &factory : factories)
        {
            cout << "Testing: " << factory->get_name() << endl;
            bool success = testing::test_function(*factory, inj);
            results.push_back(success);
        }
        bool abort = false;
        cout << "Results:" << endl;
        for (size_t i = 0; i < factories.size(); i++)
        {
            bool success = results[i];
            auto &factory = factories[i];
            if(success)
            {
                cout << factory->get_name() << ": OK" << endl;
            }
            else
            {
                cout << factory->get_name() << ": X" << endl;
                abort = true;
            }
        }
        if (abort)
        {
            cout << "Aborting\n";
            return -1;
        }
    }
    if(benchmark)
    {
        cout << "Benchmarking starting...\n";

        map<DAT, vector<DAT>> params;
        load_params("tests/params.txt", params);
        SIZ static_n = 0;
        DAT static_q = 0;
        DAT static_w = 0;
        for (SIZ i = 0; i < MAX_N_BENCHMARKING; i++)
        {
            if (params.find(i) != params.end())
            {
                static_n = i;
                static_q = params[i][1];
                static_w = params[i][2];
            }
        }

        DatagenInjector inj(static_q, CACHE_SIZE, 1 << MAX_N_BENCHMARKING);

        Benchmark B(inj);

        for(auto& factory : factories){
            cout << "Benchmarking: " << factory->get_name() << endl;
            for (SIZ logn = min_n; logn < max_n; logn++)
            {
                // ll q = params[logn][1];
                // ll w = params[logn][2];
                // Obtain partial w depending on current n
                DAT w = static_w;
                for(SIZ i = logn; i < static_n; i++){
                    w = (w * w) % static_q;
                }

                unique_ptr<BaseNTT> fun = factory->create(logn, static_q, w);
                B.perform_test_and_write(results_folder + "/runs", *fun, 5);
                cout << "Finished n = " << (1 << logn) << endl;
            }
        }

    }

    return 0;
}
