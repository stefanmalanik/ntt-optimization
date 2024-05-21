#include "scott_ntt.h"
#include "fft_helper/helper.h"

#include <cmath>
#include <iostream>
#include <cassert>

using namespace std;

ScottNTT::ScottNTT(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
}

std::string ScottNTT::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT::get_static_name()
{
    return "scott-ntt";
}

ull ScottNTT::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void ScottNTT::print_status(){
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

ull ScottNTT::get_ops_rec(ll curr_n){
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

vector<ll> ScottNTT::get_output()
{
    return y;
}

void ScottNTT::run()
{
    // Start recursion
    for(int i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(n, x_in.data(), y.data(), 1);

    for(int i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

ll ScottNTT::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT::fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride)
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
    fft_rec2(m, curr_x, curr_y, radix * stride);
    fft_rec2(m, curr_x + stride, curr_y + m, radix * stride);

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



ScottNTT_Prec::ScottNTT_Prec(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{
    word_size = 32UL;
    R = (1UL << word_size);
    mu = inverse((1UL << word_size) - q_p, 1UL << word_size);
    r2 = (1UL << word_size) % q_p;
    r2 = (r2 * r2) % q_p;
    for(int i = 0; i < n; i++){
        g[i] = reduce(g[i] * r2);
    }
}

std::string ScottNTT_Prec::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string ScottNTT_Prec::get_static_name()
{
    return "scott-ntt-prec";
}

ull ScottNTT_Prec::get_ops()
{
    return 16*n + get_ops_rec(n);
}

void ScottNTT_Prec::print_status(){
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

ull ScottNTT_Prec::get_ops_rec(ll curr_n){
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

vector<ll> ScottNTT_Prec::get_output()
{
    return y;
}

void ScottNTT_Prec::run()
{
    // Start recursion
    for(int i = 0; i < n; i++){
        x_in[i] = reduce(x_in[i] * r2);
    }

    fft_rec2(n, x_in.data(), y.data(), 1);

    for(int i = 0; i < n; i++){
        y[i]=reduce(y[i]);  
		y[i]-=q;
		y[i]+=(y[i]>>(word_size-1))&q;
    }
}

ll ScottNTT_Prec::reduce(ll x){
    ull m = (mu * x) & (R-1);
    ll res = (m * q + x) >> word_size;
    return res;
}

void ScottNTT_Prec::fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride)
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
    fft_rec2(m, curr_x, curr_y, radix * stride);
    fft_rec2(m, curr_x + stride, curr_y + m, radix * stride);

    // Calculate DFT
    for (int k = 0; k < m; k++)
    {
        ll curr_g = g[k * (n / curr_n)]; // curr_n root of unity

        ll t = curr_y[k];
        ll u = reduce(curr_y[k + m] * curr_g);

        curr_y[k] = t + u;
        curr_y[k + m] = t + 2*q - u;
    }
}
