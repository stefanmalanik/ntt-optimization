#include "benchmarking/benchmark.h"
#include "fft_helper/helper.h"

#include <vector>
#include <cmath>

using namespace std;

class BasicNTT : public EvaluableFunction
{
public:
    const ll q;
    const int n;
    const int logn;
    const vector<ll> g;
    vector<ll> x;
    BasicNTT(int n, ll q, ll g_2n):
        q(q),
        n(n),
        logn(ceil(log2(n))),
        g(get_roots_of_unity(logn, q, g_2n)),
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