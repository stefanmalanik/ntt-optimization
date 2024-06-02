#include "scott_ntt_plus.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTTPlus::ScottNTTPlus(SIZ log2n, DAT q_p, DAT w_p):
    BaseNTT(log2n, q_p, w_p)
{
    for(SIZ i = 0; i < 2 * n; i++){
        g_enhanced[i] = reduce(g_enhanced[i] * r2);
    }
}

std::string ScottNTTPlus::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTTPlus::get_static_name()
{
    return "scott-ntt-plus";
}

ULL ScottNTTPlus::get_ops()
{
    return 18*n + get_ops_rec(n);
}

void ScottNTTPlus::print_status(){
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

ULL ScottNTTPlus::get_ops_rec(SIZ curr_n){
    ULL ops = 5;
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

void ScottNTTPlus::run()
{
    // Start recursion
    for(SIZ i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(n, x_in, y, 1);

    for(SIZ i = 0; i < n; i++){
        y[i]=reduce(y[i]);
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

DAT ScottNTTPlus::reduce(DAT x){
    ULL m = (mu * x) & (R-1);
    DAT res = (m * q + x) >> word_size;
    return res;
}

void ScottNTTPlus::fft_rec2(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride)
{
    // prSIZ_status();
    if (curr_n <= 1)
    {
        curr_y[0] = curr_x[0];
        return;
    }
    SIZ radix = 2;
    SIZ m = curr_n / radix;

    // Split on tasks
    fft_rec2(m, curr_x, curr_y, radix * stride);
    fft_rec2(m, curr_x + stride, curr_y + m, radix * stride);

    SIZ log_stride = 0, temp = n / curr_n;
    while(temp != 1){
        temp /= 2;
        log_stride += 1;
    }
    DAT* strided_g = getStridePointer(log_stride);

    // Calculate DFT
    for (SIZ k = 0; k < m; k++)
    {
        // ll curr_g = g_enhanced[k * (n / curr_n)]; // curr_n root of unity
        DAT curr_g = strided_g[k];
        // std::cout << curr_g << " vs " << strided_g[k] << std::endl;
        // assert(curr_g == strided_g[k]);

        DAT t = curr_y[k];
        DAT u = reduce(curr_y[k + m] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + m] = t + 2*q - u;
    }
}
