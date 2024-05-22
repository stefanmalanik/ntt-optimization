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

string vart_name(string prefix, int p, int b, int i)
{
    int n = 1 << p;
    return prefix + "CASE" + to_string(n) + "_" + to_string(b) + "_t" + to_string(i);
}

string varu_name(string prefix, int p, int b, int i)
{
    int n = 1 << p;
    return prefix + "CASE" + to_string(n) + "_" + to_string(b) + "_u" + to_string(i);
}

void write_stride(std::ofstream &file, int p)
{   
    file << assignement("int curr_stride", to_string(1 << (p-2)) + " * stride");
    file << indent << "int s" << endline;
}

void write_gs(std::ofstream &file, int p)
{
    int n = 1 << p;

    if(p == 2)
    {
        file << assignement("ll g0", reduce("g[0] * r2")); 
        file << assignement("ll g4_1", reduce("g[n >> 2] * r2")); 
        return;
    }

    write_gs(file, p-1);

    for (int i = 1; i < (n >> 1); i++)
    {
        file << assignement("ll " + varg_name(n, i),  reduce("g[(n >> " + to_string(p) + ") * " + to_string(i) + "] * r2"));
    }
}

void write_core(std::ofstream &file, int p, string prefix, int b, vector<int> curr_stride_shifts)
{
    int n = 1 << p;

    
    string ext_prefix = prefix+"CASE"+to_string(n)+"_"+to_string(b)+"_";

    if(p == 2)
    {   
        string curr_sum = "0";
        for (int i = 0; i < curr_stride_shifts.size(); i++)
        {
            curr_sum = curr_sum + " + (curr_stride >> " + to_string(curr_stride_shifts[i]) + ")";
        }
        
        file << assignement("s", curr_sum);

        file << assignement ("ll " + vart_name(ext_prefix, p-1, 1, 1), "curr_x[s]");
        file << indent << "s += curr_stride" << endline;
        file << assignement("ll " + vart_name(ext_prefix, p-1, 2, 1), "curr_x[s]");
        file << indent << "s += curr_stride" << endline;
        file << assignement("ll " + varu_name(ext_prefix, p-1, 1, 1), reduce("curr_x[s] * g0"));
        file << indent << "s += curr_stride" << endline;
        file << assignement("ll " + varu_name(ext_prefix, p-1, 2, 1), reduce("curr_x[s] * g0"));

        file << assignement("ll " + vart_name(prefix, p, b, 1), vart_name(ext_prefix, p-1, 1, 1) + " + " + varu_name(ext_prefix, p-1, 1, 1));
        file << assignement("ll " + vart_name(prefix, p, b, 2), vart_name(ext_prefix, p-1, 1, 1) + " + 2*q - " + varu_name(ext_prefix, p-1, 1, 1) );
        file << assignement("ll " + varu_name(prefix, p, b, 1), reduce("("+vart_name(ext_prefix, p-1, 2, 1) + " + " + varu_name(ext_prefix, p-1, 2, 1) + ") * g0"));
        file << assignement("ll " + varu_name(prefix, p, b, 2), reduce("("+vart_name(ext_prefix, p-1, 2, 1) + " + 2*q - " + varu_name(ext_prefix, p-1, 2, 1)+ ") * g4_1"));
        return;
    }


    write_core(file, p-1, ext_prefix, 1, curr_stride_shifts);
    file << "\n\n";

    curr_stride_shifts.push_back((p-2));
    write_core(file, p-1, ext_prefix, 2, curr_stride_shifts);
    file << "\n\n";

    for (int i = 1; i <= (n >> 2); i++)
    {
        file << assignement("ll "+ vart_name(prefix, p, b, i), vart_name(ext_prefix, p-1, 1, i) + " + " + varu_name(ext_prefix, p-1, 1, i));
    }
    for (int i = 1; i <= (n >> 2); i++)
    {
        file << assignement("ll "+ vart_name(prefix, p, b, (n >> 2) + i), vart_name(ext_prefix, p-1, 1, i) + " + 2*q - " + varu_name(ext_prefix, p-1, 1, i));
    }

    for (int i = 1; i <= (n >> 2); i++)
    {
        if(i == 1) file << assignement("ll "+ varu_name(prefix, p, b, i), reduce(brackets(vart_name(ext_prefix, p-1, 2, i) + " + " + varu_name(ext_prefix, p-1, 2, i)) + " * g0"));
        else file << assignement("ll "+ varu_name(prefix, p, b, i), reduce(brackets(vart_name(ext_prefix, p-1, 2, i) + " + " + varu_name(ext_prefix, p-1, 2, i)) + " * " + varg_name(n, i-1)));
    }
    for (int i = 1; i <= (n >> 2); i++)
    {
        file << assignement("ll "+ varu_name(prefix, p, b, (n >> 2) + i), reduce(brackets(vart_name(ext_prefix, p-1, 2, i) + " + 2*q - " + varu_name(ext_prefix, p-1, 2, i)) + " * " + varg_name(n, (n >> 2) + i-1)));
    }
    
}



void write_assignement(std::ofstream &file, int p, string prefix, int b)
{
    int n = 1 << p;

    for (int i = 1; i <= (n >> 1); i++)
    {
        file << assignement("curr_y["+to_string(i-1)+"]", vart_name(prefix,p,b,i) + " + " +  varu_name(prefix,p,b,i));
    }

    for (int i = 1; i <= (n >> 1); i++)
    {
        file << assignement("curr_y["+to_string((n >> 1) + i-1)+"]", vart_name(prefix,p,b,i) + " + 2*q - " +  varu_name(prefix,p,b,i));
    }
}

void write_header(std::ofstream &file, int p)
{
    int n = 1 << p;
    file << "void Base_cases::fft_base_case" + to_string(n) + "(ll* curr_x, ll* curr_y, int stride)" + "\n";
}

void write_body(std::ofstream &file, int p)
{
    int n = 1 << p;
    file << indent << "// The stride\n\n";
    write_stride(file, p);
    file <<"\n";
    file << indent << "// The g-s\n\n";
    write_gs(file, p);
    file <<"\n";
    file << indent << "// The core\n\n";
    write_core(file, p, "", 1, vector<int>());
    file <<"\n";
    file << indent << "// The assignement\n\n";
    write_assignement(file, p, "", 1);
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
    file << "#include \"../functions/base_cases.h\"" << "\n";
    file << "\n";
}

int main()
{
    for (int p = 2; p <= 6; p++)
    {
        int n = 1 << p;

        std::string bc_dir = "../src/base_case_functions";
        if(!std::filesystem::exists(bc_dir)){
            std::filesystem::create_directories(bc_dir);
        }
        std::string filename = bc_dir + "/"
                            + "fft_base_case"
                            + std::to_string(n);

        std::ofstream file(filename + ".cpp");

        write_aux(file);
        write_func(file, p);

        file.close();
    }
}