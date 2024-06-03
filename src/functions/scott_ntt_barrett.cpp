#include "scott_ntt_barrett.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTT_Barrett::ScottNTT_Barrett(SIZ log2n, DAT q_p, DAT w_p): 
    BaseNTT(log2n, q_p, w_p)
{
    word_mask = word_size - 1;
    q2 = 2 * q_p;

    g_div = new (std::align_val_t(ALIGNMENT)) DAT[n];
    for(SIZ i = 0; i < n; i++){
        g_div[i] = (g[i] << word_size) / q_p;
    }
}

ScottNTT_Barrett::~ScottNTT_Barrett()
{
    operator delete[] (g_div, std::align_val_t(ALIGNMENT));
}

std::string ScottNTT_Barrett::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_Barrett::get_static_name()
{
    return "scott-ntt-barrett";
}

ULL ScottNTT_Barrett::get_ops()
{
    return 18*n + get_ops_rec(n);
}

void ScottNTT_Barrett::print_status(){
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

ULL ScottNTT_Barrett::get_ops_rec(DAT curr_n){
    ULL ops = 9;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (SIZ k = 0; k < curr_n / 2; k++)
    {
        ops += 11;
    }
    return ops;
}

void ScottNTT_Barrett::run()
{
    // Start recursion
    // for(SIZ i = 0; i < n; i++){
    //     x_in[i] = reduce(x_in[i] * r2);
    // }

    fft_rec2(n, log2n, x_in, y, 1);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(reduce(y[i], 2), 1);  
	// 	y[i]-=q;
	// 	y[i]+=(y[i]>>word_mask)&q;
    }
}

DAT ScottNTT_Barrett::reduce(DAT x, SIZ n){
    return (x < n * q) ? x : x - n * q;
}

DAT ScottNTT_Barrett::multiply(DAT w_d, DAT w, DAT x){
    const DAT Q = (w_d * x) >> word_size;
    return w * x - Q * q;
}

void ScottNTT_Barrett::fft_rec2(SIZ curr_n, SIZ curr_log2n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // print_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    // SIZ radix = 2;
    SIZ m = curr_n >> 1;

    // Split on tasks
    fft_rec2(m, curr_log2n - 1, curr_x, curr_y, stride << 1);
    fft_rec2(m, curr_log2n - 1, curr_x + stride, curr_y + m, stride << 1);

    SIZ g_stride = 1 << (log2n - curr_log2n);

    // Calculate DFT
    for (SIZ k = 0, g_idx = 0; k < m; k++, g_idx += g_stride)
    {
        DAT curr_g, curr_g_div, t, v;
        DAT x, u, t1, t2;

        curr_g = g[g_idx]; // curr_n root of unity
        curr_g_div = g_div[g_idx];
        t = curr_y[k];
        v = curr_y[k + m];

        u = reduce(t, 2);
        x = multiply(curr_g_div, curr_g, v);
        
        t1 = u + x;
        t2 = u + q2 - x;

        curr_y[k] = t1;
        curr_y[k + m] = t2;
    }
}


