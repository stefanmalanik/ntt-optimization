#pragma once

#include "evaluable_function/bases.h"
#include "fft_helper/helper.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


class ScottNTT_TP_stride_el : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    static constexpr SIZ BS = 8; // cache block size in #long longs 

    ScottNTT_TP_stride_el(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;
private:
    ULL get_ops_rec(SIZ curr_n);
    ULL get_ops_buf(SIZ curr_n, SIZ th);
    void print_status();
    DAT reduce(DAT x);
    void fft_rec(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride);
    void fft_rec_buf(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride, SIZ th);
};