#include "scott_tp_stride_el_ntt.h"
#include <cmath>
#include <iostream>
#include <cassert>
#include<array> 

using namespace std;

ScottNTT_TP_stride_el::ScottNTT_TP_stride_el(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{}

std::string ScottNTT_TP_stride_el::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_TP_stride_el::get_static_name()
{
    return "scott-ntt-buffered";
}

ULL ScottNTT_TP_stride_el::get_ops()
{
    return 16*n + get_ops_buf(n,2);
}

void ScottNTT_TP_stride_el::print_status(){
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

ULL ScottNTT_TP_stride_el::get_ops_rec(SIZ curr_n){
    ULL ops = 4;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (SIZ k = 0; k < curr_n / 2; k++)
    {
        ops += 16;
    }
    return ops;
}

ULL ScottNTT_TP_stride_el::get_ops_buf(SIZ curr_n, SIZ th){
    ULL ops = 5;
    if (curr_n <= 1)
    {
        return 0;
    }

    SIZ radix = 2;
    SIZ m = curr_n / radix;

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

    for (SIZ j1 = 0; j1 < m; j1+=BS)
    {
        ops += 1;
        for (SIZ k = 0; k < BS && k < m - j1; k++)
        {
            ops+=6;
        }
        
        for (SIZ j2 = 0; j2 < BS && j2 < m - j1; j2++)
        {      
            ops += 23;
        }

        for (SIZ k = 0; k < BS && k < m - j1; k++)
        {
            ops += 6;
        }
    }
    return ops;
}

void ScottNTT_TP_stride_el::run()
{
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec_buf(n, x_in, y, 1, 2);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

DAT ScottNTT_TP_stride_el::reduce(DAT x){
    ULL m = (mu * x) & (R-1);
    DAT res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT_TP_stride_el::fft_rec(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    SIZ radix = 2;
    SIZ m = curr_n / radix;

    // Split on tasks
    fft_rec(m, curr_x, curr_y, radix * stride);
    fft_rec(m, curr_x + stride, curr_y + m, radix * stride);

    // Calculate DFT
    for (SIZ k = 0; k < m; k++)
    {
        DAT curr_g = reduce(g[k * (n / curr_n)] * r2); // curr_n root of unity
        // ll r = (((curr_g * curr_y[k + m] * mu) >> word_size + 1) * q) >> word_size;
        DAT t = curr_y[k];
        DAT u = reduce(curr_y[k + m] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + m] = t + 2*q - u;
    }
}


void ScottNTT_TP_stride_el::fft_rec_buf(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride, SIZ th)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    SIZ radix = 2;
    SIZ m = curr_n / radix;
    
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

    DAT buf[BS+BS]; // buffer

    // Calculate
    for (SIZ j1 = 0; j1 < m; j1+=BS)
    {
        for (SIZ k = 0; k < BS && k < m - j1; k++)
        {
            buf[k] = curr_y[j1 + k];
            buf[BS+k] = curr_y[j1 + m + k];
        }
        
        for (SIZ j2 = 0; j2 < BS && j2 < m - j1; j2++)
        {      
            SIZ j = j1 + j2;
            DAT curr_g = reduce(g[j * (n / curr_n)] * r2); // curr_n root of unity
            DAT t = buf[j2];
            DAT u = reduce(buf[j2 + BS] * curr_g);
            buf[j2] = t + u;
            buf[j2 + BS] = t + 2*q - u;
        }

        for (SIZ k = 0; k < BS && k < m - j1; k++)
        {
            curr_y[j1 + k] = buf[k];
            curr_y[j1 + m + k] = buf[BS+k];
        }
    }
}
