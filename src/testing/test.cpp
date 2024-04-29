#include "test.h"
#include <set>
#include <random>
#include <algorithm>
#include <vector>
#include <iostream>
#include <cassert>
#include <filesystem>
#include <fstream>
#include <stdlib.h>
#include <chrono>
#include <cstring>
#include <sys/stat.h>

#include "globals.h"
#include "evaluable_function/evaluable_function.h"

namespace testing{


using namespace std;

const char* testcases_path = "testcases";

// gets the name of the file from path - the string after the last "/"
char* get_name(const char* path)
{
    int ln = strlen(path);
    char* a = new char[ln];
    const char* start;
    for (int i = ln-1; i >= 0; i--)
    {
        if(path[i] == '/')
        {
            start = &(path[i]) + 1;
            break;
        }
    }
    strcpy(a, start);
    return a;
}

vector<ll> get_lls_on_separator(const char *s_p, char sep)
{
    int ln = strlen(s_p);
    char *s = new char[ln+1];
    strcpy(s, s_p);

    vector<ll> res;
    char *start = s;
    for (int i = 0; i < ln; i++)
    {
        if (s[i] == sep)
        {
            s[i] = 0;
            res.push_back(stoll(start));
            start = &(s[i])+1;
        }
    }
    
    res.push_back(stoll(start));

    return res;
}

string store_lls_with_separator(vector<ll> in, char sep)
{
    int ln = in.size();
    if(ln == 0) return "";

    string res = to_string(in[0]);
    for (int i = 1; i < ln; i++)
    {
        res = res + sep + to_string(in[i]);
    }

    return res;
}


bool equal(vector<ll> &x, vector<ll> &y)
{
    if(x.size() != y.size()) return false;
    int l = x.size();

    for (int i = 0; i < l; i++)
    {
        if (x[i] != y[i]) return false;
    }
    return true;
}

// return true if test passes
template <class T>
bool run_test(vector<ll> &inputs, vector<ll> &outputs, ll q, ll w, int log2n)
{   
    T f(log2n, q, w);
    f.set_input(inputs);
    f.run();
    vector<ll> f_outputs = f.get_output();

    if(equal(f_outputs, outputs)) 
    {
        cout << "OK\n";
        return true;
    }
    else {
        cout << "X\n";
        return false;
    }
}

// load tests, evaluate function on tests and given parameters, compare output
template <class T>
bool test_function()
{
    if(!std::filesystem::exists("tests/testcases")){
        cout << "TESTCASES NOT GENERATED\n";
        return false;
    }
    
    bool tested_successfully = true;
    for (const auto& size_dir : std::filesystem::directory_iterator("tests/testcases")) {
        auto size_dir_path = size_dir.path();
        for (const auto& actual_size_dir : std::filesystem::directory_iterator(size_dir_path)) {
            auto actual_size_dir_path = actual_size_dir.path();
                
            int log2n = stoi(get_name(actual_size_dir_path.string().c_str()));
            cout << "Testing for log2(n)=" << log2n << ":\n";
            
            string params_path = actual_size_dir_path.string() + "/params.txt";
            std::ifstream params_file = std::ifstream(params_path);
            string params_s;

            int tc = 0;
            while(true)
            {
                params_file >> params_s;

                if(params_file.eof()) break;
                
                string in_path = actual_size_dir_path.string() + "/" + to_string(tc) + "_" + store_lls_with_separator(get_lls_on_separator(params_s.c_str(), ','), '_') + ".in";
                string out_path = actual_size_dir_path.string() +"/" + to_string(tc) + "_" + store_lls_with_separator(get_lls_on_separator(params_s.c_str(), ','), '_') + ".out";
                std::ifstream in_file = std::ifstream(in_path);
                std::ifstream out_file = std::ifstream(out_path);

                string in_s, out_s;
                in_file >> in_s; out_file >> out_s;
                vector<ll> inputs = get_lls_on_separator(in_s.c_str(), ',');
                vector<ll> outputs = get_lls_on_separator(out_s.c_str(), ',');
                vector<ll> params = get_lls_on_separator(params_s.c_str(), ',');

                tested_successfully = tested_successfully && run_test<T>(inputs, outputs, params[0], params[1], log2n);

                tc++;
            }
        }
    }
    if(tested_successfully) cout << "\nALL TESTS PASSED\n";
    else cout << "\nTESTING FAILED\n";
    return tested_successfully;
}

// Instantiate template for all functions that are tested

template bool test_function<BasicNTT>();
template bool test_function<BasicNTT_Modif>();
template bool test_function<RecursiveNTT>();

};

