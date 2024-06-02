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


namespace testing{


using namespace std;

const char* testcases_path = "testcases";

// gets the name of the file from path - the string after the last "/"
string get_name(const char* path)
{
    SIZ_SIGNED ln = strlen(path);
    char a[ln];
    const char* start = nullptr;
    for (SIZ_SIGNED i = ln-1; i >= 0; i--)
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

vector<DAT> get_lls_on_separator(const char *s_p, char sep)
{
    SIZ ln = strlen(s_p);
    char s[ln+1];
    strcpy(s, s_p);

    vector<DAT> res;
    char *start = s;
    for (SIZ i = 0; i < ln; i++)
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

string store_lls_with_separator(vector<DAT> in, char sep)
{
    SIZ ln = in.size();
    if(ln == 0) return "";

    string res = to_string(in[0]);
    for (SIZ i = 1; i < ln; i++)
    {
        res = res + sep + to_string(in[i]);
    }

    return res;
}


bool equal(vector<DAT> &x, vector<DAT> &y)
{
    if(x.size() != y.size()) return false;
    SIZ l = x.size();

    for (SIZ i = 0; i < l; i++)
    {
        if (x[i] != y[i]) return false;
    }
    return true;
}

// return true if test passes
bool run_test(vector<DAT> &inputs, vector<DAT> &outputs, DAT q, DAT w, SIZ log2n, NTTFactoryBase &factory, Injector& inj)
{   
    unique_ptr<BaseNTT> f_ptr = factory.create(log2n, q, w);
    inj.inject(*f_ptr);
    f_ptr->set_input(inputs);
    f_ptr->run();
    vector<DAT> f_outputs = f_ptr->get_output();

    return equal(f_outputs, outputs);
}

// load tests, evaluate function on tests and given parameters, compare output
bool test_function(NTTFactoryBase &factory, Injector& inj)
{
    std::string failure_message;
    if(!std::filesystem::exists("tests/testcases")){
        cout << "TESTCASES NOT GENERATED\n";
        return false;
    }
    
    bool tested_successfully = true;
    for (const auto& size_dir : std::filesystem::directory_iterator("tests/testcases")) {
        auto size_dir_path = size_dir.path();
        for (const auto& actual_size_dir : std::filesystem::directory_iterator(size_dir_path)) {
            auto actual_size_dir_path = actual_size_dir.path();
                
            SIZ log2n = stoi(get_name(actual_size_dir_path.string().c_str()));
            // if(log2n != 3) continue;
            failure_message += "Testing for log2(n)=";
            failure_message +=  std::to_string(log2n) + ":\n";
            
            string params_path = actual_size_dir_path.string() + "/params.txt";
            std::ifstream params_file = std::ifstream(params_path);
            string params_s;

            SIZ tc = 0;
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
                vector<DAT> inputs = get_lls_on_separator(in_s.c_str(), ',');
                vector<DAT> outputs = get_lls_on_separator(out_s.c_str(), ',');
                vector<DAT> params = get_lls_on_separator(params_s.c_str(), ',');
                
                if(!run_test(inputs, outputs, params[0], params[1], log2n, factory, inj)){
                    failure_message += "X\n";
                    tested_successfully = false;
                    break;
                }else{
                    failure_message += "OK\n";
                }

                tc++;
            }
        }

    }
    if(!tested_successfully){
        cout << failure_message;
        cout << "TESTING FAILED\n\n";
    }else{
        cout << "TESTING SUCCESSFUL\n\n";
    }
    return tested_successfully;
}

};

