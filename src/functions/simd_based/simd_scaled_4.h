#pragma once

#include "evaluable_function/bases.h"

#include <vector>
#include <immintrin.h>

typedef __m256i ireg;

class SIMD_Scaled_4 : public BaseSimpleY, public BaseEnhancedG, public BaseStatics
{
public:
    SIMD_Scaled_4(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

private:
    static inline ireg q_reg;
    static inline ireg q2_reg;
    static inline ireg mu_reg;
    static inline ireg r2_reg;
    static inline ireg static_g1_reg;

    static inline DAT* base_4_strided_g;
    static inline DAT* base_8_strided_g;

    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    DAT reduce(DAT x);
    static ireg reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg);
    void fft_rec(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y);
    void fft_scaled4(DAT* curr_y, SIZ stride, DAT* strided_g, SIZ g_offset);
    void fft_scaled4_non_simd(DAT* curr_y, SIZ stride, DAT* g_strided, SIZ g_stride2);
};