#include "base_cases.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include<array> 

using namespace std;

#define base_case(num) \
     case num: \
        if(use_base_case##num()) {fft_base_case##num(curr_x, curr_y, q2, stride); return;}\
        else break;\

#define scaled_case(num) \
    case num: \
        for (int k = 0, g_idx = 0; k < m; k++, g_idx += g_stride)\
        {\
            fft_scaled##num(curr_y + k, q2, m, g_idx);\
        }\
        break;\

Base_cases::Base_cases(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size) ;
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;

    for(int i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }
}


Base_cases::~Base_cases()
{

}

std::string Base_cases::get_name_base_cases()
{
    string res = "-bc";
    if(use_base_case2()) res = res + "-2";
    if(use_base_case4()) res = res + "-4";
    if(use_base_case8()) res = res + "-8";
    if(use_base_case16()) res = res + "-16";
    if(use_base_case32()) res = res + "-32";
    if(use_base_case64()) res = res + "-64";
    return res;
}

std::string Base_cases::get_name_radix()
{
    return "-r-" + to_string(1 << get_log_radix());
}

std::string Base_cases::get_name(){
    return get_static_name() + get_name_base_cases() + get_name_radix() + "_" + to_string(n);
}

std::string Base_cases::get_static_name()
{
    return "base-cases";
}

ull Base_cases::get_ops()
{
    return 18*n + get_ops_rec(n);
    // return 6*n*log2n + 5*n;
}

void Base_cases::print_status(){
    cout << "x:";
    for (int i = 0; i < n; i++)
    {
        cout << x[i] << " ";
    }
    cout << endl;
    cout << "y:";
    for (int i = 0; i < n; i++)
    {
        cout << y[i] << " ";
    }
    cout << endl;
}

ull Base_cases::get_ops_rec(ll curr_n){
    ull ops = 9;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (int k = 0; k < curr_n / 2; k++)
    {
        ops += 14;
    }
    return ops;
}


vector<ll> Base_cases::get_output()
{
    return y;
}

void Base_cases::run()
{
    // Start recursion
    for(int i = 0; i < n; i++){
        x[i] = reduce(x[i] * r2);
    }

    fft_rec(n, log2n, 2*q, x.data(), y.data(), 1);

    for(int i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}


bool Base_cases::use_base_case64()
{
    return true;
}

bool Base_cases::use_base_case32()
{
    return false;
}

bool Base_cases::use_base_case16()
{
    return false;
}

bool Base_cases::use_base_case8()
{
    return false;
}

bool Base_cases::use_base_case4()
{
    return false;
}

bool Base_cases::use_base_case2()
{
    return false;
}

int Base_cases::get_log_radix()
{
    return 1;
}

ll Base_cases::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void Base_cases::fft_rec(int curr_n, int log2_curr_n, int q2,  ll* curr_x, ll* curr_y, int stride)
{
    switch (curr_n)
    {
        base_case(2);
        base_case(4);
        base_case(8);
        base_case(16);
        base_case(32);
        base_case(64);
        case 1:
            curr_y[0] = curr_x[0];
            return;
        default:
            break;
    }

    int log_radix = get_log_radix();
    if(log_radix > log2_curr_n) log_radix = log2_curr_n;

    int m = curr_n >> log_radix;


    int radix = 1 << log_radix;
    int iters = 1 << (log_radix - 1);

    // unrolled loop (to allow ILP) - unroll more?
    for (int i = 0,s1=0,s2=0; i < iters; i++, s1+=stride+stride, s2+=m+m)
    {
        fft_rec(m, log2_curr_n - log_radix, q2,  curr_x + s1, curr_y + s2, stride << log_radix);
        fft_rec(m, log2_curr_n - log_radix, q2,  curr_x + s1+stride, curr_y + s2 + m, stride << log_radix);
    }
    

    int g_stride = n >> log2_curr_n;

    
    switch (radix)
    {
        scaled_case(2);
        scaled_case(4);
        scaled_case(8);
        scaled_case(16);
        scaled_case(32);
        scaled_case(64);
        default:
            break;
    }
}