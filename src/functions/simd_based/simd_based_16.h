#pragma once

#include "evaluable_function/bases.h"

#include <vector>
#include <immintrin.h>

typedef __m256i ireg;

class SIMD_Based_16A : public BaseSimpleY, public BaseEnhancedG, public BaseStatics
{
public:
    SIMD_Based_16A(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

protected:
    static inline ireg q_reg;
    static inline ireg q2_reg;
    static inline ireg mu_reg;
    static inline ireg r2_reg;

    static inline DAT* base_8_strided_g;
    static inline DAT* base_16_strided_g;

    ULL get_ops_rec(SIZ curr_log2n);
    void print_status();
    DAT reduce(DAT x);
    static ireg reduce_simd(ireg x_reg, ireg mu_reg, ireg q_reg);
    void fft_rec2(SIZ curr_log2n, DAT*__restrict__ curr_x, DAT *__restrict__ curr_y);
    virtual void fft_base_case16(DAT *curr_x, DAT *curr_y);
};

class SIMD_Based_16B: public SIMD_Based_16A
{
public:
    SIMD_Based_16B(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;

    void fft_base_case16(DAT *curr_x, DAT *curr_y) override;
};