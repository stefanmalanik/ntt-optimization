// Online C++ compiler to run C++ program online
#include <bits/stdc++.h>
using namespace std;

void NTT(vector<int> &x, int q, vector<int> &g)
{
    int n = x.size(), t = n / 2, m = 1;
    while (m < n)
    {
        int k = 0;
        for (int i = 0; i < m; i++)
        {
            int S = g[m + i];
            for (int j = k; j < k + t; j++)
            {
                int U = x[j], V = (x[j + t] * S) % q;
                x[j] = (U + V) % q;
                x[j + t] = ((U - V + q) % q + q) % q; // + q for negative values
            }
            k = k + 2 * t;
        }
        t = t / 2;
        m = 2 * m;
    }
}

void INTT(vector<int> &x, int q, vector<int> &inv_g, int inv_n = -1)
{
    int n = x.size();
    if(inv_n == -1){
        // SHOULD ACTUALLY BE IMPLEMENTED USING o(log) exponentiation (n ^ (q - 2)) % q
        inv_n = 1;
        for(int i = 0; i < q - 2; i++){
            inv_n *= n;
            inv_n %= q;
        }
    }
    int t = 1, m = n / 2;
    while(m > 0){
        int k = 0;
        for(int i = 0; i < m; i++){
            int S = inv_g[m + i];
            for(int j = k; j < k + t; j++){
                int U = x[j], V = x[j + t];
                x[j] = (U + V) % q;
                int W = (U - V + q) % q; // + q for negative values
                x[j + t] = (W * S) % q;
            }
            k += 2 * t;
        }
        t *= 2;
        m = m / 2;
    }
    for(int i = 0; i < n; i++){
        x[i] *= inv_n;
        x[i] %= q;
    }
}

int main1()
{
    // Write C++ code here
    vector<int> x{6, 0, 9, 7, 2, 3, 1, 3};
    int n = x.size();
    int p = 17, g_2n = 3; // gg = g generator
    vector<int> g{1};
    for(int i = 1; i < n * 2; i++){
        g.push_back((g[i - 1] * g_2n) % p);
    }

    cout << "g: ";
    for (int i : g)
    {
        cout << i << " ";
    }
    cout << endl;

    int nforward, nreversed, count, temp, bits = 4;
    // ref: https://www.katjaas.nl/bitreversal/bitreversal.html
    for (int i = 1; i < g.size() - 1; i++) // reorganise array x[n] in bit-reversed order
    {
        nreversed = i;
        count = bits - 1;

        for (nforward = i >> 1; nforward; nforward >>= 1)
        {
            nreversed <<= 1;
            nreversed |= nforward & 1; // give LSB of nforward to nreversed
            count--;
        }
        nreversed <<= count;       // compensation for missed iterations
        nreversed &= g.size() - 1; // clear all bits more significant than N-1

        if (i < nreversed) // swap condition
        {
            temp = g[i];
            g[i] = g[nreversed];
            g[nreversed] = temp;
        }
    }

    cout << "grev: ";
    for (int i : g)
    {
        cout << i << " ";
    }
    cout << endl;

    cout << "x: ";
    for(int i : x){
        cout << i << " ";
    }
    cout << endl;

    NTT(x, p, g);
    cout << "NEW x: ";
    for (int i : x)
    {
        cout << i << " ";
    }
    cout << endl;

    for(int i = 0; i < g.size(); i++){
        int curr_g = g[i];
        for(int j = 1; j < p - 2; j++){
            g[i] = (g[i] * curr_g) % p;
        }
    }

    cout << "ginv: ";
    for (int i : g)
    {
        cout << i << " ";
    }
    cout << endl;

    INTT(x, p, g);

    cout << "x after INTT: ";
    for (int i : x)
    {
        cout << i << " ";
    }
    cout << endl;

    return 0;
}