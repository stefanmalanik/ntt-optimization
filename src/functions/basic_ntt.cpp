#include "basic_ntt.h"
#include <cmath>

using namespace std;


BasicNTT::BasicNTT(int log2n, ll q_p, ll w_p):
    BaseNTT(log2n, q_p, w_p)
{
    bit_reverse_permute(g, log2n);
}

std::string BasicNTT::get_name(){
    return "basic-ntt_" + to_string(n);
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
                ll U = x[j], V = (x[j + t] * S) % q;
                x[j] = (U + V) % q;
                x[j + t] = ((U - V + q) % q + q) % q; // + q for negative values
            }
            k = k + 2 * t;
        }
        t = t / 2;
        m = 2 * m;
    }
}


BasicNTT_Modif::BasicNTT_Modif(int log2n, ll q_p, ll w_p):
    BaseNTT(log2n, q_p, w_p)
{}

std::string BasicNTT_Modif::get_name(){
    return "basic-ntt-modif_" + to_string(n);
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
    bit_reverse_permute(x, log2n);
    int t = 2;
    for (int it = 1; it < n; it*=2)
    {
        for (int i = 0; i < n; i+=t)
        {
            int S = 0;
            for (int j = 0; j < t/2; j++)
            {
                int k = i + j + (t / 2);
                ll U = x[i + j];
                ll V = (x[k] * g[S]) % q;
                x[i + j] = (U + V) % q;
                x[k] = (U - V + q)%q;
                S = S + n / t;
            }
        }
        t = t * 2;
    }
}

RecursiveNTT::RecursiveNTT(int log2n, ll q_p, ll w_p) : BaseNTT(log2n, q_p, w_p)
{
    // bit_reverse_permute(g, log2n);
}

std::string RecursiveNTT::get_name()
{
    return "recursive-ntt_" + to_string(n);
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

void RecursiveNTT::run()
{
    // Start recursion
    fft_rec(x, n);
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
