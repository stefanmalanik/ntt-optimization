#pragma once

#include "evaluable_function/bases.h"

#include <vector>
#include <immintrin.h>

typedef __m256i ireg;
typedef unsigned __int128 __uint128_t;


class ScottNTT_SIMD : public BaseSimpleY, public BaseSimpleG
{
public:
    static constexpr int word_size = 32;
    ll mu, r2, q2;
    ull R;

    ScottNTT_SIMD(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    void run() override;

private:

    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    static ireg reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg);
    void fft_rec2(int curr_log2n, ll* curr_x, ll* curr_y, int stride);
};