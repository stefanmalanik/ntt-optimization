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

std::string Base_cases::get_name(){
    return get_static_name() + "_" + to_string(n);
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
    for (int k = 0; k < m; k++)
    {
        fft_scaled(radix, curr_y + k, m, k, curr_n);
    }
}

void Base_cases::fft_scaled(int radix, ll* curr_y, int stride, int k, int curr_n)
{
    if(radix == 2)
    {
        ll CASE2_1_t1 = curr_y[0];
        ll CASE2_1_u1 = reduce(curr_y[stride] * reduce(g[(n/curr_n)*k] * r2));

        curr_y[0] = CASE2_1_t1 + CASE2_1_u1;
        curr_y[stride] = CASE2_1_t1 + 2*q - CASE2_1_u1;
    }
    else if(radix == 4)
    {   
        // remove the multiplication with g if k is 0
        // precompute n/curr_ns

        // The stride
        int curr_stride1 = 1 * stride;
        int curr_stride2 = curr_stride1 + curr_stride1;
        int curr_stride3 = curr_stride2 + curr_stride1;

        // The g-s

        ll g0 = reduce(g[0] * r2);
        ll g4_1 = reduce(g[n >> 2] * r2);

        // The core

        int s = 0;
        ll CASE4_1_CASE2_1_t1 = curr_y[s];
        ll CASE4_1_CASE2_2_t1 = reduce(curr_y[s + curr_stride1] * reduce(g[n/curr_n*k] * r2));
        ll CASE4_1_CASE2_1_u1 = reduce(reduce(curr_y[s + curr_stride2] * reduce(g[n/curr_n*k*2] * r2)) * g0);
        ll CASE4_1_CASE2_2_u1 = reduce(reduce(curr_y[s + curr_stride3] * reduce(g[n/curr_n*k*3] * r2)) * g0);
        ll CASE4_1_t1 = CASE4_1_CASE2_1_t1 + CASE4_1_CASE2_1_u1;
        ll CASE4_1_t2 = CASE4_1_CASE2_1_t1 + 2*q - CASE4_1_CASE2_1_u1;
        ll CASE4_1_u1 = reduce((CASE4_1_CASE2_2_t1 + CASE4_1_CASE2_2_u1) * g0);
        ll CASE4_1_u2 = reduce((CASE4_1_CASE2_2_t1 + 2*q - CASE4_1_CASE2_2_u1) * g4_1);

        // The assignement

        curr_y[0] = CASE4_1_t1 + CASE4_1_u1;
        curr_y[stride] = CASE4_1_t2 + CASE4_1_u2;
        curr_y[2*stride] = CASE4_1_t1 + 2*q - CASE4_1_u1;
        curr_y[3*stride] = CASE4_1_t2 + 2*q - CASE4_1_u2;
    }
}


// remove g0-s

// there are no WAW nor WAR cases
// scalar repplacement done for g and not required for other arrays
// ILP/scheduling - separation into stages (compute as much as you can in one stage and then go to another) (uses that all computations in a stage depend on the previous one)
// register spills minimization - compute till the end (assignement) with all data you need and so on ... (incompatible with the ILP solution)


// inline the reduce and optimize
// reduce g accesses
// change g to array
// merge the loop for fft_scaled into just one function?
// the buffering
// the vectorization



// void Base_cases::fft_base_case8(ll* curr_x, ll* curr_y, int stride)
// {

// 	// nfors determines the number of 4-base_cases used
	
// 	// STAGE 1: Load n x-s
// 	ll x0 = curr_x[0]; //0
// 	ll x1 = curr_x[1 * stride]; //1
// 	ll x2 = curr_x[2 * stride]; //2
// 	ll x3 = curr_x[3 * stride]; //3
// 	ll x4 = curr_x[4 * stride]; //4
// 	ll x5 = curr_x[5 * stride]; //5
// 	ll x6 = curr_x[6 * stride]; //6
// 	ll x7 = curr_x[7 * stride]; //7

// 	// STAGE 2: combinations of previous stage vars separated by nfors
//     // xnum of 2 highest nums is multiplied (continues with multiplication by 2) (n >> 2), (n >> 1) ... atd
// 	ll g4_1 = reduce(g[n >> 2] * r2);

// 	ll x0p = x0 + x4;
// 	ll x0m = x0 + 2*q - x4;
//     ll x1p = x1 + x5;
// 	ll x1m = x1 + 2*q - x5;
//     ll x2p = x2 + x6;
// 	ll x2m = reduce((x2 + 2*q - x6) * g4_1);
//     ll x3p = x3 + x7;
// 	ll x3m = reduce((x3 + 2*q - x7) * g4_1);

// 	// STAGE 3: combinations of previous stage vars separated by nfors/2 and of the same ending
//     // xnum of highest num is multiplied (first is left out and the rest is multiplied in the order of first pluses then minuses, among themselves they are ordered in the same way but taking history into account)
// 	ll g8_1 = reduce(g[(n >> 3) * 1] * r2);
// 	ll g8_2 = reduce(g[(n >> 3) * 2] * r2);
// 	ll g8_3 = reduce(g[(n >> 3) * 3] * r2);

// 	ll x0pp = x0p + x2p;
// 	ll x0mp = x0m + x2m;
// 	ll x0pm = x0p + 2*q - x2p;
// 	ll x0mm = x0m + 2*q - x2m;
// 	ll x1pp = x1p + x3p;
// 	ll x1mp = reduce((x1m + x3m) * g8_1);
// 	ll x1pm = reduce((x1p + 2*q - x3p) * g8_2);
// 	ll x1mm = reduce((x1m + 2*q - x3m) * g8_3);

// 	// STAGE 4: combinations of previous stage vars separated by nfors/4 and of the same ending
// 	// and assignement
// 	curr_y[0] = x0pp + x1pp;
// 	curr_y[1] = x0mp + x1mp;
// 	curr_y[2] = x0pm + x1pm;
// 	curr_y[3] = x0mm + x1mm;
// 	curr_y[4] = x0pp + 2*q - x1pp;
// 	curr_y[5] = x0mp + 2*q - x1mp;
// 	curr_y[6] = x0pm + 2*q - x1pm;
// 	curr_y[7] = x0mm + 2*q - x1mm;
// }
