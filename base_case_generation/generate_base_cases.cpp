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

using namespace std;

string indent = "\t";
string endline = ";\n";

string varg_name(int n, int i)
{
    return "g" + to_string(n) + "_" + to_string(i);
}

string reduce(string s)
{
    return "reduce("
            + s
            + ")";
}

string assignement(string t, string s)
{
    return indent + t + " = " + s + endline; 
}

string brackets(string s)
{
    return "("
            + s
            + ")";
}

string x_var(int num, string suffix)
{
    return "x" + to_string(num)+suffix;
}

vector<string> generate_combinations(int len)
{
    if(len == 0)
    {
        return {""};
    }

    vector<string> res_prev = generate_combinations(len-1);

    vector<string> res;

    for (string s : res_prev)
    {
        res.push_back(s + "p");
    }
    for (string s : res_prev)
    {
        res.push_back(s + "m");
    }

    return res;
}

void write_gs(std::ofstream &file, int p)
{
    int n = 1 << p;

    if(p == 2)
    {
        file << assignement("ll g4_1", "g[n >> 2]"); 
        return;
    }
    else
    {
        file << assignement("int g"+ to_string(n) +"_idx", "n >> " + to_string(p));
        for (int i = 1; i < (n >> 1); i++)
        {
            file << assignement("ll " + varg_name(n, i),  "g[g"+ to_string(n) +"_idx * " + to_string(i) + "]");
        }
    }
}

void write_reading(std::ofstream &file, int p)
{
    int n = 1 << p;

    file << assignement("ll x0", "curr_x[0]");
    for (int i = 1; i < n; i++)
    {
        file << assignement("ll x" + to_string(i), "curr_x[" + to_string(i) + " * stride]");
    }
}

void write_stage(std::ofstream &file, int p, int num)
{
    int n = 1 << p;

    int max_n = (n >> (num + 1));
    int highest_count = (n >> (2 + num));
    int stage_p = num + 2;
    int stage_n = (1 << stage_p);

    write_gs(file, stage_p);
    file << "\n";

    if (num == 0)
    {
        int i = 0;
        for (; i < max_n - highest_count; i++)
        {
            file << assignement("ll " + x_var(i, "p"), x_var(i, "") + " + " + x_var(i + max_n, ""));
            file << assignement("ll " + x_var(i, "m"), x_var(i, "") + " + q2 - " + x_var(i + max_n, ""));
        }

        for (; i < max_n; i++)
        {
            file << assignement("ll " + x_var(i, "p"), x_var(i, "") + " + " + x_var(i + max_n, ""));
            file << assignement("ll " + x_var(i, "m"), reduce(brackets(x_var(i, "") + " + q2 - " + x_var(i + max_n, "")) + " * " + "g4_1"));
        }
    }
    else
    {
        vector<string> prefixes = generate_combinations(num);

        int i = 0;
        for (; i < max_n - highest_count; i++)
        {
            for (string pref : prefixes)
            {
                file << assignement("ll " + x_var(i, pref + "p"), x_var(i, pref) + " + " + x_var(i + max_n, pref));
            }
            for (string pref : prefixes)
            {
                file << assignement("ll " + x_var(i, pref + "m"), x_var(i, pref) + " + q2 - "+ x_var(i + max_n, pref));
            }
        }

        for (; i < max_n; i++)
        {
            int counter = 0;
            for (string pref : prefixes)
            {
                if(counter == 0) file << assignement("ll " + x_var(i, pref + "p"), x_var(i, pref) + " + " + x_var(i + max_n, pref));
                else file << assignement("ll " + x_var(i, pref + "p"), reduce(brackets(x_var(i, pref) + " + " + x_var(i + max_n, pref)) +  " * " + varg_name(stage_n, counter)));

                counter++;
            }
            for (string pref : prefixes)
            {
                file << assignement("ll " + x_var(i, pref + "m"), reduce(brackets(x_var(i, pref) + " + q2 - "+ x_var(i + max_n, pref)) + " * " + varg_name(stage_n, counter)));
                counter++;
            }
        }
    }
}

void write_assignement(std::ofstream &file, int p, int num)
{
    int n = 1 << p;

    vector<string> prefixes = generate_combinations(num);

    int counter = 0;
    for (string pref : prefixes)
    {
        file << assignement("curr_y[" + to_string(counter) + "]", x_var(0, pref) + " + " + x_var(1, pref));
        counter++;
    }
    for (string pref : prefixes)
    {
        file << assignement("curr_y[" + to_string(counter) + "]", x_var(0, pref) + " + q2 - "+ x_var(1, pref));
        counter++;
    }
}

void write_header(std::ofstream &file, int p)
{
    int n = 1 << p;
    file << "void Base_cases::fft_base_case" + to_string(n) + "(ll* curr_x, ll* curr_y, int q2, int stride)" + "\n";
}



void write_body(std::ofstream &file, int p)
{
    int n = 1 << p;

    file << indent << "// Stage 1: \n";
    write_reading(file, p);
    file << "\n";

    for (int i = 0; i < p-1; i++)
    {
        file << indent << "// Stage " + to_string(i+2) + ": " + "\n";
        write_stage(file, p, i);
        file << "\n";
    }

    file << indent << "// Stage " + to_string(p+1) + ": " + "\n";
    write_assignement(file, p, p-1);
    file << "\n";
}

void write_func(std::ofstream &file, int p)
{
    int n = 1 << p;

    write_header(file, p);
    file << "{" << "\n";
    write_body(file, p);
    file << "}" << "\n";
}

void write_aux(std::ofstream &file)
{
    // file << "typedef long long ll" << endline;
    // file << "int n" << endline;
    // file << "ll* g" << endline;
    // file << "int q" << endline;
    // file << "ll reduce(ll s){return 0;}" << endline;
    // file << "int r2" << endline;
    // file << "#include \"../functions/base_cases.h\"" << "\n";
    file << "\n";
}

// Scaled version for radices
void write_scaled_reading(std::ofstream &file, int p)
{
    int n = 1 << p; 

    file << assignement("ll x0", "curr_y[0]");
    file << indent << "int g_idx = 0" << endline;
    for (int i = 1; i < n; i++)
    {
        file << assignement("g_idx", "g_idx + idx");
        file << assignement("ll x" + to_string(i), reduce("curr_y[" + to_string(i) + " * stride] * " + "g[g_idx]"));
    }
}

void write_scaled_assignement(std::ofstream &file, int p, int num)
{
    int n = 1 << p;

    vector<string> prefixes = generate_combinations(num);

    int counter = 0;
    for (string pref : prefixes)
    {   
        if(counter == 0) file << assignement("curr_y[0]", x_var(0, pref) + " + " + x_var(1, pref));
        else file << assignement("curr_y[" + to_string(counter) + " * stride]", x_var(0, pref) + " + " + x_var(1, pref));
        counter++;
    }
    for (string pref : prefixes)
    {
        file << assignement("curr_y[" + to_string(counter) + " * stride]", x_var(0, pref) + " + q2 - "+ x_var(1, pref));
        counter++;
    }
}

void write_scaled_header(std::ofstream &file, int p)
{
    int n = 1 << p;
    file << "void Base_cases::fft_scaled" + to_string(n) + "(ll* curr_y, int q2, int stride, int idx)" + "\n";
}



void write_scaled_body(std::ofstream &file, int p)
{
    int n = 1 << p;

    file << indent << "// Stage 1: \n";
    write_scaled_reading(file, p);
    file << "\n";

    for (int i = 0; i < p-1; i++)
    {
        file << indent << "// Stage " + to_string(i+2) + ": " + "\n";
        write_stage(file, p, i);
        file << "\n";
    }

    file << indent << "// Stage " + to_string(p+1) + ": " + "\n";
    write_scaled_assignement(file, p, p-1);
    file << "\n";
}



void write_scaled_func(std::ofstream &file, int p)
{
    int n = 1 << p;

    write_scaled_header(file, p);
    file << "{" << "\n";
    write_scaled_body(file, p);
    file << "}" << "\n";
}


void copy_file(std::ifstream &source, std::ofstream &target)
{
    string buf;
    while (true)
    {
        if(!getline(source, buf)) break;
        target << buf << "\n";
    }
}


int main()
{
    std::string bc_dir = "../src/generated_functions/base_cases";
    if(!std::filesystem::exists(bc_dir)){
        std::filesystem::create_directories(bc_dir);
    }

    std::string target_filename = bc_dir + "/"
                                + "base_cases";
    std::string source_filename = "base_cases";
    
    std::ifstream sourcefile(source_filename + ".cpp");
    std::ofstream targetfile(target_filename + ".cpp");

    std::ifstream sourcefileh(source_filename + ".h");
    std::ofstream targetfileh(target_filename + ".h");

    copy_file(sourcefile, targetfile);
    copy_file(sourcefileh, targetfileh);

    targetfile << "\n\n";

    write_aux(targetfile);

    // base cases for unrolling
    for (int p = 1; p <= 6; p++)
    {
        int n = 1 << p;

        write_func(targetfile, p);
        targetfile << "\n\n";
    }

    // scaled base cases for radices
    for (int p = 1; p <= 6; p++)
    {
        int n = 1 << p;

        write_scaled_func(targetfile, p);
    }
    targetfile.close();
}