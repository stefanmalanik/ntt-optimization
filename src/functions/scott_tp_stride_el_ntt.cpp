#include "scott_tp_stride_el_ntt.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include<array> 

using namespace std;

ScottNTT_TP_stride_el::ScottNTT_TP_stride_el(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
    BS = 8;                                                         // cache block size in #long longs 
}

std::string ScottNTT_TP_stride_el::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_TP_stride_el::get_static_name()
{
    return "scott-ntt-buffered";
}

ull ScottNTT_TP_stride_el::get_ops()
{
    return 16*n + get_ops_buf(n,2);
}

void ScottNTT_TP_stride_el::print_status(){
    cout << "x:";
    for (int i = 0; i < n; i++)
    {
        cout << x_in[i] << " ";
    }
    cout << endl;
    cout << "y:";
    for (int i = 0; i < n; i++)
    {
        cout << y[i] << " ";
    }
    cout << endl;
}

ull ScottNTT_TP_stride_el::get_ops_rec(ll curr_n){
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

ull ScottNTT_TP_stride_el::get_ops_buf(ll curr_n, int th){
    ull ops = 0;
    if (curr_n <= 1)
    {
        return 0;
    }

    int radix = 2;
    int m = curr_n / radix;

    if(curr_n > th)
    {
        ops += get_ops_buf(curr_n / 2, th);
        ops += get_ops_buf(curr_n / 2, th);
    }
    else
    {
        ops += get_ops_rec(curr_n / 2);
        ops += get_ops_rec(curr_n / 2);
    }

    for (int j1 = 0; j1 < m; j1+=BS)
    {
        ops += 1;
        for (int k = 0; k < BS && k < m - j1; k++)
        {
            ops+=6;
        }
        
        for (int j2 = 0; j2 < BS && j2 < m - j1; j2++)
        {      
            ops += 23;
        }

        for (int k = 0; k < BS && k < m - j1; k++)
        {
            ops += 6;
        }
    }
    return ops;
}

vector<ll> ScottNTT_TP_stride_el::get_output()
{
    return y;
}

void ScottNTT_TP_stride_el::run()
{
    // Start recursion
    for(int i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec_buf(n, x_in.data(), y.data(), 1, 2);

    for(int i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

ll ScottNTT_TP_stride_el::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT_TP_stride_el::fft_rec(int curr_n, ll* curr_x, ll* curr_y, int stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    int radix = 2;
    int m = curr_n / radix;

    // Split on tasks
    fft_rec(m, curr_x, curr_y, radix * stride);
    fft_rec(m, curr_x + stride, curr_y + m, radix * stride);

    // Calculate DFT
    for (int k = 0; k < m; k++)
    {
        ll curr_g = reduce(g[k * (n / curr_n)] * r2); // curr_n root of unity
        // ll r = (((curr_g * curr_y[k + m] * mu) >> word_size + 1) * q) >> word_size;
        ll t = curr_y[k];
        ll u = reduce(curr_y[k + m] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + m] = t + 2*q - u;
    }
}


void ScottNTT_TP_stride_el::fft_rec_buf(int curr_n, ll* curr_x, ll* curr_y, int stride, int th)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    int radix = 2;
    int m = curr_n / radix;
    
    if(curr_n > th)
    {
        fft_rec_buf(m, curr_x, curr_y, radix * stride, th);
        fft_rec_buf(m, curr_x + stride, curr_y + m, radix * stride,  th);
    }
    else
    {
        fft_rec(m, curr_x, curr_y, radix * stride);
        fft_rec(m, curr_x + stride, curr_y + m, radix * stride);
    }

    ll buf[BS+BS]; // buffer

    // Calculate
    for (int j1 = 0; j1 < m; j1+=BS)
    {
        for (int k = 0; k < BS && k < m - j1; k++)
        {
            buf[k] = curr_y[j1 + k];
            buf[BS+k] = curr_y[j1 + m + k];
        }
        
        for (int j2 = 0; j2 < BS && j2 < m - j1; j2++)
        {      
            int j = j1 + j2;
            ll curr_g = reduce(g[j * (n / curr_n)] * r2); // curr_n root of unity
            ll t = buf[j2];
            ll u = reduce(buf[j2 + BS] * curr_g);
            buf[j2] = t + u;
            buf[j2 + BS] = t + 2*q - u;
        }

        for (int k = 0; k < BS && k < m - j1; k++)
        {
            curr_y[j1 + k] = buf[k];
            curr_y[j1 + m + k] = buf[BS+k];
        }
    }
}
