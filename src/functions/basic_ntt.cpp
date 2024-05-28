#include "basic_ntt.h"
#include <cmath>
#include <iostream>

using namespace std;


BasicNTT::BasicNTT(int log2n, ll q_p, ll w_p):
    BaseWithSimpleG(log2n, q_p, w_p)
{
    bit_reverse_permute(g, n, log2n);
}

std::string BasicNTT::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string BasicNTT::get_static_name()
{
    return "basic-ntt";
}

ull BasicNTT::get_ops(){
    ull ops = 1;

    int t = n / 2, m = 1;
    while (m < n)
    {
        int k = 0;
        for (int i = 0; i < m; i++)
        {
            for (int j = k; j < k + t; j++)
            {
                ops += 2;
                ops += 2;
                ops += 5;
            }
            k = k + 2 * t;
            ops += 2;
        }
        t = t / 2;
        m = 2 * m;
        ops += 2;
    }
    return ops;
}

void BasicNTT::run(){
    int t = n / 2, m = 1;
    while (m < n)
    {
        int k = 0;
        for (int i = 0; i < m; i++)
        {
            int S = g[m + i];
            for (int j = k; j < k + t; j++)
            {
                ll U = x_in[j], V = (x_in[j + t] * S) % q;
                x_in[j] = (U + V) % q;
                x_in[j + t] = ((U - V + q) % q + q) % q; // + q for negative values
            }
            k = k + 2 * t;
        }
        t = t / 2;
        m = 2 * m;
    }
}


BasicNTT_Modif::BasicNTT_Modif(int log2n, ll q_p, ll w_p):
    BaseWithSimpleG(log2n, q_p, w_p)
{}

std::string BasicNTT_Modif::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string BasicNTT_Modif::get_static_name()
{
    return "basic-ntt-modif";
}

ull BasicNTT_Modif::get_ops(){
    ull ops = 0;

    int t = 2;
    for (int it = 1; it < n; it*=2)
    {
        for (int i = 0; i < n; i+=t)
        {
            int S = 0;
            for (int j = 0; j < t/2; j++)
            {
                ops += 3;
                ops += 1;
                ops += 2;
                ops += 4;
                ops += 2;
                S = S + n / t;
            }
        }
        ops += 1;
        t = t * 2;
    }
    return ops;
}

void BasicNTT_Modif::run(){
    // Permute input at the beginning
    bit_reverse_permute(x_in, n, log2n);
    int t = 2;
    for (int it = 1; it < n; it*=2)
    {
        for (int i = 0; i < n; i+=t)
        {
            int S = 0;
            for (int j = 0; j < t/2; j++)
            {
                int k = i + j + (t / 2);
                ll U = x_in[i + j];
                ll V = (x_in[k] * g[S]) % q;
                x_in[i + j] = (U + V) % q;
                x_in[k] = (U - V + q)%q;
                S = S + n / t;
            }
        }
        t = t * 2;
    }
}
