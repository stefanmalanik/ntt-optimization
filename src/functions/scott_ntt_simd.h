#pragma once

#include "evaluable_function/evaluable_function.h"

#include <vector>
#include <immintrin.h>


typedef unsigned __int128 __uint128_t;


class ScottNTT_SIMD : public BaseNTT
{
public:
    const int word_size = 32;
    std::vector<ll> y;
    ll mu, r2, q2;
    ull R;

    ScottNTT_SIMD(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;

private:
    __m256i q_reg;
    __m256i q2_reg;
    __m256i mu_reg;
    __m256i r2_reg;
    __m256i ones_reg;

    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    __m256i reduce_simd(__m256i x_reg);
    void fft_rec2(int curr_log2n, ll* curr_x, ll* curr_y, int stride);
};