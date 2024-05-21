#include "recursive_ntt.h"
#include <cmath>
#include <iostream>

using namespace std;

RecursiveNTT::RecursiveNTT(int log2n, ll q_p, ll w_p) : BaseNTT(log2n, q_p, w_p)
{
    // bit_reverse_permute(g, log2n);
}

std::string RecursiveNTT::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string RecursiveNTT::get_static_name()
{
    return "recursive-ntt";
}

ull RecursiveNTT::get_ops()
{
    return get_ops_rec(n);
}

ull RecursiveNTT::get_ops_rec(ll curr_n){
    ull ops = 0;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (int k = 0; k < curr_n / 2; k++)
    {
        ops += 9;
    }
    return ops;
}

void RecursiveNTT::print_status()
{
    cout << "x:";
    for (int i = 0; i < n; i++)
    {
        cout << x_in[i] << " ";
    }
    cout << endl;
}

void RecursiveNTT::run()
{
    // Start recursion
    fft_rec(x_in, n);
}

void RecursiveNTT::fft_rec(vector<ll>& curr_x, ll curr_n)
{
    if (curr_n <= 1)
    {
        return;
    }

    // Split even and odd
    vector<ll> odd(curr_n / 2, 0);
    vector<ll> even(curr_n / 2, 0);
    for (int i = 0; i < curr_n / 2; i++)
    {
        even[i] = curr_x[i * 2];
        odd[i] = curr_x[i * 2 + 1];
    }

    // Split on tasks
    fft_rec(even, curr_n / 2);
    fft_rec(odd, curr_n / 2);

    // Calculate DFT
    for (int k = 0; k < curr_n / 2; k++)
    {
        ull t = g[k * (n / curr_n)] * odd[k] % q;
        curr_x[k] = (even[k] + t) % q;
        curr_x[curr_n / 2 + k] = (even[k] - t + q) % q;
    }
}

RecursiveNTT2::RecursiveNTT2(int log2n, ll q_p, ll w_p): 
    BaseNTT(log2n, q_p, w_p),
    y(n, 0)
{}

std::string RecursiveNTT2::get_name(){
    return get_static_name() + "_" + to_string(n);
}


std::string RecursiveNTT2::get_static_name()
{
    return "recursive-ntt-2";
}

ull RecursiveNTT2::get_ops()
{
    return get_ops_rec(n);
}

void RecursiveNTT2::print_status(){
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

ull RecursiveNTT2::get_ops_rec(ll curr_n){
    ull ops = 0;
    if (curr_n <= 1)
    {
        return 0;
    }
    ops += get_ops_rec(curr_n / 2);
    ops += get_ops_rec(curr_n / 2);

    for (int k = 0; k < curr_n / 2; k++)
    {
        ops += 9;
    }
    return ops;
}

vector<ll> RecursiveNTT2::get_output()
{
    return y;
}

void RecursiveNTT2::run()
{
    // Start recursion

    fft_rec2(n, x_in.data(), y.data(), 1);
}


void RecursiveNTT2::fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride)
{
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
        ll u = curr_y[k + m] * curr_g % q;

        curr_y[k] = (t + u) % q;
        curr_y[k + m] = (t - u + q) % q;
    }
}
