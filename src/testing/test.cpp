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
string get_name(const char* path)
{
    int ln = strlen(path);
    char a[ln];
    const char* start = nullptr;
    for (int i = ln-1; i >= 0; i--)
    {
        if(path[i] == '/')
        {
            start = &(path[i]) + 1;
            break;
        }
    }
    strcpy(a, start);
    return string(a);
}

vector<ll> get_lls_on_separator(const char *s_p, char sep)
{
    int ln = strlen(s_p);
    char s[ln+1];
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
    if(ln != 0){
        res.push_back(stoll(start));
    }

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
bool run_test(vector<ll> &inputs, vector<ll> &outputs, ll q, ll w, int log2n, NTTFactoryBase &factory)
{   
    unique_ptr<BaseNTT> f_ptr = factory.create(log2n, q, w);
    f_ptr->set_input(inputs);
    f_ptr->run();
    vector<ll> f_outputs = f_ptr->get_output();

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
bool test_function(NTTFactoryBase &factory)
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
            // if(log2n != 3) continue;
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
                if(!in_file.is_open()){
                    cout << "File not found: " << in_path << "\n";
                    exit(1);
                }
                std::ifstream out_file = std::ifstream(out_path);
                if(!out_file.is_open()){
                    cout << "File not found: " << out_path << "\n";
                    exit(1);
                }

                string in_s, out_s;
                in_file >> in_s; out_file >> out_s;
                vector<ll> inputs = get_lls_on_separator(in_s.c_str(), ',');
                vector<ll> outputs = get_lls_on_separator(out_s.c_str(), ',');
                vector<ll> params = get_lls_on_separator(params_s.c_str(), ',');
                
                if(!run_test(inputs, outputs, params[0], params[1], log2n, factory)){
                    tested_successfully = false;
                    break;
                }

                tc++;
            }
        }

    }
    if(tested_successfully) cout << "\nALL TESTS PASSED\n";
    else cout << "\nTESTING FAILED\n";
    return tested_successfully;
}

};

