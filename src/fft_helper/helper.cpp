#include "helper.h"

using namespace std;

ULL modpow(ULL base, ULL exp, ULL modulus) {
  base %= modulus;
  ULL result = 1;
  while (exp > 0) {
    if (exp & 1) result = (result * base) % modulus;
    base = (base * base) % modulus;
    exp >>= 1;
  }
  return result;
}

void bit_reverse_permute(DAT *a, SIZ n, SIZ bits) {
    SIZ nforward, nreversed, count, temp;
    for (SIZ i = 1; i < n - 1; i++) // reorganise array x[n] in bit-reversed order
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
        nreversed &= n - 1; // clear all bits more significant than N-1

        if (i < nreversed) // swap condition
        {
            temp = a[i];
            a[i] = a[nreversed];
            a[nreversed] = temp;
        }
    }
}

vector<DAT> get_roots_of_unity(SIZ n_exp, DAT q, DAT gg){
    vector<DAT> g;
    SIZ n = 0x1 << n_exp;
    g.reserve(n);
    g.push_back(1);
    for(SIZ i = 1; i < n; i++){
        g.push_back((g[i - 1] * gg) % q);
    }
    
    bit_reverse_permute(g.data(), g.size(), n_exp);
    return g;
}


void roots_array(DAT w, DAT q, DAT* g, SIZ n){

    g[0] = 1;
    for(SIZ i = 1; i < n; i++){
        g[i] = (g[i - 1] * w) % q;
    }
}

ULL inverse(ULL x, ULL y)
{ /* returns inverse of x mod y */
    DAT r,s,q,t,p,pos;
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