#include "base_cases_bit_reversed_enhanced.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include <array> 

using namespace std;

#define base_case(num) \
     case num: \
        if(use_base_case##num()) {fft_base_case##num(curr_x, curr_y); return;}\
        else break;\

#define scaled_case(num) \
    case num: \
        for (SIZ k = 0; k < m; k++)\
        {\
            fft_scaled##num(curr_y + k, m, g_strided, k);\
        }\
        break;\

Base_cases_bit_reversed_enhanced::Base_cases_bit_reversed_enhanced(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    for(SIZ i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }

    for(SIZ i = 0; i < 2 * n; i++){
        g_enhanced[i] = reduce(g_enhanced[i] * r2);
    }
}


Base_cases_bit_reversed_enhanced::~Base_cases_bit_reversed_enhanced()
{

}

std::string Base_cases_bit_reversed_enhanced::get_name_base_cases()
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

std::string Base_cases_bit_reversed_enhanced::get_name_radix()
{
    return "-r-" + to_string(1 << get_log_radix());
}

std::string Base_cases_bit_reversed_enhanced::get_name(){
    return get_static_name() + get_name_base_cases() + get_name_radix() + "_" + to_string(n);
}

std::string Base_cases_bit_reversed_enhanced::get_static_name()
{
    return "base-cases-bit-reversed-enhanced";
}

ULL Base_cases_bit_reversed_enhanced::get_ops()
{
    return 18*n + get_ops_rec(n);
    // return 6*n*log2n + 5*n;
}

void Base_cases_bit_reversed_enhanced::print_status(){
    cout << "x:";
    for (SIZ i = 0; i < n; i++)
    {
        cout << x_in[i] << " ";
    }
    cout << endl;
    cout << "y:";
    for (SIZ i = 0; i < n; i++)
    {
        cout << y[i] << " ";
    }
    cout << endl;
}

ULL Base_cases_bit_reversed_enhanced::get_ops_rec(DAT curr_n){
    ULL ops = 9;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (SIZ k = 0; k < curr_n / 2; k++)
    {
        ops += 14;
    }
    return ops;
}

void Base_cases_bit_reversed_enhanced::run()
{
    efficient_bit_reverse_permute(x_in, log2n);
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec(n, log2n, 2*q, x_in, y);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}


bool Base_cases_bit_reversed_enhanced::use_base_case64()
{
    return false;
}

bool Base_cases_bit_reversed_enhanced::use_base_case32()
{
    return false;
}

bool Base_cases_bit_reversed_enhanced::use_base_case16()
{
    return false;
}

bool Base_cases_bit_reversed_enhanced::use_base_case8()
{
    return false;
}

bool Base_cases_bit_reversed_enhanced::use_base_case4()
{
    return false;
}

bool Base_cases_bit_reversed_enhanced::use_base_case2()
{
    return false;
}

SIZ Base_cases_bit_reversed_enhanced::get_log_radix()
{
    return 2;
}

DAT Base_cases_bit_reversed_enhanced::reduce(DAT x){
    ULL m = (mu * x) & R;
    DAT res = (m * q + x) >> word_size;
    return res;
}

void Base_cases_bit_reversed_enhanced::fft_rec(SIZ curr_n, SIZ log2_curr_n, SIZ q2,  DAT* curr_x, DAT* curr_y)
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

    SIZ log_radix = get_log_radix();
    if(log_radix > log2_curr_n) log_radix = log2_curr_n;

    SIZ m = curr_n >> log_radix;


    SIZ radix = 1 << log_radix;
    SIZ iters = 1 << (log_radix - 1);

    // unrolled loop (to allow ILP) - unroll more?
    for (SIZ i = 0,s1=0,s2=0; i < iters; i++, s1+=m+m, s2+=m+m)
    {
        fft_rec(m, log2_curr_n - log_radix, q2,  curr_x + s1, curr_y + s2);
        fft_rec(m, log2_curr_n - log_radix, q2,  curr_x + s1 + m, curr_y + s2 + m);
    }
    

    DAT* g_strided = getStridePointer(log2n - log2_curr_n);

    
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