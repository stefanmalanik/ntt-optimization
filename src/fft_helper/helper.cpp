#include "helper.h"

using namespace std;

ull modpow(ull base, ull exp, ull modulus) {
  base %= modulus;
  ull result = 1;
  while (exp > 0) {
    if (exp & 1) result = (result * base) % modulus;
    base = (base * base) % modulus;
    exp >>= 1;
  }
  return result;
}

void bit_reverse_permute(vector<ll> &a, int bits) {
    int nforward, nreversed, count, temp;
    for (int i = 1; i < (int)a.size() - 1; i++) // reorganise array x[n] in bit-reversed order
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
        nreversed &= a.size() - 1; // clear all bits more significant than N-1

        if (i < nreversed) // swap condition
        {
            temp = a[i];
            a[i] = a[nreversed];
            a[nreversed] = temp;
        }
    }
}

vector<ll> get_roots_of_unity(int n_exp, ll q, ll gg){
    vector<ll> g;
    int n = 0x1 << n_exp;
    g.reserve(n);
    g.push_back(1);
    for(int i = 1; i < n; i++){
        g.push_back((g[i - 1] * gg) % q);
    }
    
    bit_reverse_permute(g, n_exp);
    return g;
}


vector<ll> roots_array(ll w, ll q, int log2n){
    int n = 1 << log2n;

    vector<ll> g;
    g.push_back(1);
    for(int i = 1; i < n; i++){
        g.push_back((g[i - 1] * w) % q);
    }
    
    return g;
}

ull inverse(ull x, ull y)
{ /* returns inverse of x mod y */
    ll r,s,q,t,p,pos;
    if (y!=0) x%=y;
    r=1;
    s=0;
    p=y;
    pos=1;

    while (p!=0)
    { /* main euclidean loop */
        q=x/p;
        t=r+s*q; r=s; s=t;
        t=x-p*q; x=p; p=t;
        pos=!pos;
    }
    if (!pos) r=y-r;
    return r;
}