#include "benchmarking/benchmark.h"
#include "fft_helper/helper.h"

#include <vector>
#include <cmath>

using namespace std;

class BasicNTT : public EvaluableFunction
{
public:
    ll q;
    int n;
    int logn;
    vector<ll> g;
    vector<ll> x;
    BasicNTT(int n, ll q, ll w):
        q(q),
        n(n),
        logn(ceil(log2(n))),
        g(get_roots_of_unity(logn, q, w)),
        x(n)
    {
        reinitialize();
    }

    std::string get_name(){
        return "basic-ntt_" + to_string(n);
    }

    ull get_ops(){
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

    void reinitialize(){
        for(int i = 0; i < n; i++){
            x[i] = rand() % q;
        }
    }
    
    void set_params(vector<ll> x_p, int log2n_p, ll q_p, ll w_p) 
    {
        x = x_p;
        n = 1 << log2n_p;
        logn = log2n_p;
        q = q_p;
        g = get_roots_of_unity(logn, q, w_p);
    }

    vector<ll> output()
    {
        return x;
    }

    void run(){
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
};



class BasicNTT_Modif : public EvaluableFunction
{
public:
    ll q;
    int n;
    vector<ll> g;
    vector<ll> x;

    BasicNTT_Modif():
        q(0),
        n(0),
        g({}),
        x({})
    {
    }
    BasicNTT_Modif(int log2n, ll q_p, ll w_p)
    {
        n = 1 << log2n;
        q = q_p;
        g = roots_array(w_p, q_p, log2n);
        bit_reverse_permute(x, log2n);
        x.reserve(n);

        reinitialize();
    }

    std::string get_name(){
        return "basic-ntt_" + to_string(n);
    }

    ull get_ops(){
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

    void reinitialize(){
        for(int i = 0; i < n; i++){
            x[i] = rand() % q;
        }
    }


    void set_params(vector<ll> x_p, int log2n_p, ll q_p, ll w_p) 
    {
        x = x_p;
        n = 1 << log2n_p;
        q = q_p;
        g = roots_array(w_p,q_p, log2n_p);
        bit_reverse_permute(x, log2n_p);
    }

    vector<ll> output()
    {
        return x;
    }

    void run(){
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
                    ll V = x[k] * g[S];
                    x[i + j] = (U + V) % q;
                    x[k] = ((U - V) % q + q)%q;
                    S = S + n / t;
                }
            }            
            t = t * 2;
        }
    }
};