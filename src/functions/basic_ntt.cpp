#include "basic_ntt.h"
#include <cmath>
#include <iostream>

using namespace std;


BasicNTT::BasicNTT(SIZ log2n, DAT q_p, DAT w_p):
    BaseNTT(log2n, q_p, w_p)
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

ULL BasicNTT::get_ops(){
    ULL ops = 1;

    SIZ t = n / 2, m = 1;
    while (m < n)
    {
        SIZ k = 0;
        for (SIZ i = 0; i < m; i++)
        {
            for (SIZ j = k; j < k + t; j++)
            {
                ops += 3;
                ops += 2;
                ops += 5;
            }
            k = k + 2 * t;
            ops += 4;
        }
        t = t / 2;
        m = 2 * m;
        ops += 2;
    }
    return ops;
}

void BasicNTT::run(){
    SIZ t = n / 2, m = 1;
    while (m < n)
    {
        SIZ k = 0;
        for (SIZ i = 0; i < m; i++)
        {
            SIZ S = g[m + i];
            for (SIZ j = k; j < k + t; j++)
            {
                DAT U = x_in[j], V = (x_in[j + t] * S) % q;
                x_in[j] = (U + V) % q;
                x_in[j + t] = ((U - V + q) % q + q) % q; // + q for negative values
            }
            k = k + 2 * t;
        }
        t = t / 2;
        m = 2 * m;
    }
}


BasicNTT_Modif::BasicNTT_Modif(SIZ log2n, DAT q_p, DAT w_p):
    BaseNTT(log2n, q_p, w_p)
{}

std::string BasicNTT_Modif::get_name(){
    return get_static_name() + "_" + to_string(n);
}

std::string BasicNTT_Modif::get_static_name()
{
    return "basic-ntt-modif";
}

ULL BasicNTT_Modif::get_ops(){
    ULL ops = 0;

    SIZ t = 2;
    for (SIZ it = 1; it < n; it*=2)
    {
        for (SIZ i = 0; i < n; i+=t)
        {
            SIZ S = 0;
            for (SIZ j = 0; j < t/2; j++)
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
    SIZ t = 2;
    for (SIZ it = 1; it < n; it*=2)
    {
        for (SIZ i = 0; i < n; i+=t)
        {
            SIZ S = 0;
            for (SIZ j = 0; j < t/2; j++)
            {
                SIZ k = i + j + (t / 2);
                DAT U = x_in[i + j];
                DAT V = (x_in[k] * g[S]) % q;
                x_in[i + j] = (U + V) % q;
                x_in[k] = (U - V + q)%q;
                S = S + n / t;
            }
        }
        t = t * 2;
    }
}
