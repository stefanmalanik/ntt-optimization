#pragma once

#include "evaluable_function/bases.h"

#include <vector>

typedef unsigned __int128 __uint128_t;

class ScottNTT_Barrett : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    DAT word_mask, q2;
    DAT* g_div;

    ScottNTT_Barrett(SIZ log2n, DAT q_p, DAT w_p);
    virtual ~ScottNTT_Barrett();
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

private:
    ULL get_ops_rec(DAT curr_n);
    void print_status();
    DAT reduce(DAT x, SIZ n);
    DAT multiply(DAT w_d, DAT w, DAT x);
    void fft_rec2(SIZ curr_n, SIZ curr_log2n, DAT* curr_x, DAT* curr_y, SIZ stride);
};