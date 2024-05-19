
#pragma once

#include "evaluable_function/evaluable_function.h"
#include "fft_helper/helper.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


class ScottNTT_TP_stride_el : public BaseNTT
{
public:
    std::vector<ll> y;
    ll mu, r2, word_size;
    ull R;
    int BS;                                                         // cache block size in #long longs 

    ScottNTT_TP_stride_el(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    ull get_ops_buf(ll curr_n, int th);
    void print_status();
    ll reduce(ll x);
    void fft_rec(int curr_n, ll* curr_x, ll* curr_y, int stride);
    void fft_rec_buf(int curr_n, ll* curr_x, ll* curr_y, int stride, int th);
};