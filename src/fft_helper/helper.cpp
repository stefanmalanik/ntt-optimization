#include "helper.h"

#include <iostream>

#include "bit-reversal-methods/src_and_bin/src/algorithms/LocalPairwiseShuffle.hpp"

#define MIN(a, b) (a < b ? a : b)

#define PAIRWISE_SHF(LOG_N, BLK_SIZ, V) \
    LocalPairwiseShuffle<unsigned long long, LOG_N>::apply(V);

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

void efficient_bit_reverse_permute(DAT *a, SIZ bits){
    constexpr SIZ BLK_SIZ = 12;
    
    switch(bits){
    case 1:
        PAIRWISE_SHF(1, BLK_SIZ, a);
        break;
    case 2:
        PAIRWISE_SHF(2, BLK_SIZ, a);
        break;
    case 3:
        PAIRWISE_SHF(3, BLK_SIZ, a);
        break;
    case 4:
        PAIRWISE_SHF(4, BLK_SIZ, a);
        break;
    case 5:
        PAIRWISE_SHF(5, BLK_SIZ, a);
        break;
    case 6:
        PAIRWISE_SHF(6, BLK_SIZ, a);
        break;
    case 7:
        PAIRWISE_SHF(7, BLK_SIZ, a);
        break;
    case 8:
        PAIRWISE_SHF(8, BLK_SIZ, a);
        break;
    case 9:
        PAIRWISE_SHF(9, BLK_SIZ, a);
        break;
    case 10:
        PAIRWISE_SHF(10, BLK_SIZ, a);
        break;
    case 11:
        PAIRWISE_SHF(11, BLK_SIZ, a);
        break;
    case 12:
        PAIRWISE_SHF(12, BLK_SIZ, a);
        break;
    case 13:
        PAIRWISE_SHF(13, BLK_SIZ, a);
        break;
    case 14:
        PAIRWISE_SHF(14, BLK_SIZ, a);
        break;
    case 15:
        PAIRWISE_SHF(15, BLK_SIZ, a);
        break;
    case 16:
        PAIRWISE_SHF(16, BLK_SIZ, a);
        break;
    case 17:
        PAIRWISE_SHF(17, BLK_SIZ, a);
        break;
    case 18:
        PAIRWISE_SHF(18, BLK_SIZ, a);
        break;
    case 19:
        PAIRWISE_SHF(19, BLK_SIZ, a);
        break;
    case 20:
        PAIRWISE_SHF(20, BLK_SIZ, a);
        break;
    case 21:
        PAIRWISE_SHF(21, BLK_SIZ, a);
        break;
    case 22:
        PAIRWISE_SHF(22, BLK_SIZ, a);
        break;
    case 23:
        PAIRWISE_SHF(23, BLK_SIZ, a);
        break;
    case 24:
        PAIRWISE_SHF(24, BLK_SIZ, a);
        break;
    case 25:
        PAIRWISE_SHF(25, BLK_SIZ, a);
        break;
    default:
        cout << "Error: efficient bit reverse permutation not implemented for " << bits << " bits" << endl;
        exit(1);
    }
}