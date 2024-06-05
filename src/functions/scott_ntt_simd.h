#pragma once

#include "evaluable_function/bases.h"

#include <vector>
#include <immintrin.h>

typedef __m256i ireg;

class ScottNTT_SIMD : public BaseSimpleY, public BaseEnhancedG, public BaseStatics
{
public:
    ScottNTT_SIMD(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

private:
    static inline ireg q_reg;
    static inline ireg q2_reg;
    static inline ireg mu_reg;
    static inline ireg r2_reg;

    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    DAT reduce(DAT x);
    static ireg reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg);
    void fft_rec2(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y);

    void fft_scaled2_unrolled(DAT* curr_y, SIZ m, DAT* strided_g, SIZ k);
    void fft_scaled2_no_simd(DAT* curr_y, SIZ m, DAT* strided_g, SIZ k);
};