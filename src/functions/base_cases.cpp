#include "base_cases.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include<array> 

using namespace std;

Base_cases::Base_cases(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
}

std::string Base_cases::get_base_cases()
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

std::string Base_cases::get_radix()
{
    return "-r-" + to_string(choose_radix());
}

std::string Base_cases::get_name(){
    return get_static_name() + get_base_cases() + get_radix() + "_" + to_string(n);
}

std::string Base_cases::get_static_name()
{
    return "base-cases";
}

ull Base_cases::get_ops()
{
    // return 16*n + get_ops_rec(n);
    return 4*n*log2n + 4*n;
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
    ull ops = 0;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (int k = 0; k < curr_n / 2; k++)
    {
        ops += 16;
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

    fft_rec(n, x.data(), y.data(), 1);

    for(int i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}


bool Base_cases::use_base_case64()
{
    return false;
}

bool Base_cases::use_base_case32()
{
    return false;
}

bool Base_cases::use_base_case16()
{
    return true;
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

int Base_cases::choose_radix()
{
    return 2;
}

ll Base_cases::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void Base_cases::fft_rec(int curr_n, ll* curr_x, ll* curr_y, int stride)
{
    // print_status();
    if(curr_n == 64 && use_base_case64())
    {
        fft_base_case64(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 32 && use_base_case32())
    {
        fft_base_case32(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 16 && use_base_case16())
    {
        fft_base_case16(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 8 && use_base_case8())
    {
        fft_base_case8(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 4 && use_base_case4())
    {
        fft_base_case4(curr_x, curr_y, stride);
        return;
    }
    else if(curr_n == 2 && use_base_case2())
    {
        fft_base_case2(curr_x, curr_y, stride);
        return;
    }
    else if (curr_n == 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }

    int radix = choose_radix();
    if(curr_n < radix) radix = 2;
    int m = curr_n / radix;

    // Split on tasks
    for (int i = 0; i < radix; i++)
    {
        fft_rec(m, curr_x + i*stride, curr_y + i*m, radix * stride);
    }

    // Calculate DFT
    if(radix == 2)
    {
        for (int k = 0; k < m; k++)
        {
            fft_scaled2(curr_y + k, m, k, curr_n);
        }
    }
    else if(radix == 4)
    {
        for (int k = 0; k < m; k++)
        {
            fft_scaled4(curr_y + k, m, k, curr_n);
        }
    }
    else if(radix == 8)
    {
        for (int k = 0; k < m; k++)
        {
            fft_scaled8(curr_y + k, m, k, curr_n);
        }
    }
    else if(radix == 16)
    {
        for (int k = 0; k < m; k++)
        {
            fft_scaled16(curr_y + k, m, k, curr_n);
        }
    }
    else if(radix == 32)
    {
        for (int k = 0; k < m; k++)
        {
            fft_scaled32(curr_y + k, m, k, curr_n);
        }
    }
    else if(radix == 64)
    {
        for (int k = 0; k < m; k++)
        {
            fft_scaled64(curr_y + k, m, k, curr_n);
        }
    }
}