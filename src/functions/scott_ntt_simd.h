#pragma once

#include "evaluable_function/bases.h"

#include <vector>
#include <immintrin.h>

typedef __m256i ireg;

class ScottNTT_SIMD : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    ScottNTT_SIMD(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    void run() override;

private:
    static inline ireg q_reg;
    static inline ireg q2_reg;
    static inline ireg mu_reg;
    static inline ireg r2_reg;

    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    static ireg reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg);
    void fft_rec2(int curr_log2n, ll*__restrict__ curr_x, ll *__restrict__ curr_y, int stride);
};