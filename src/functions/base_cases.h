
#pragma once

#include "evaluable_function/evaluable_function.h"
#include "fft_helper/helper.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


class Base_cases : public BaseNTT
{
public:
    std::vector<ll> y;
    ll mu, r2, word_size;
    ull R;

    Base_cases(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    std::string get_base_cases();
    std::string get_radix();
    int choose_radix();
    bool use_base_case2();
    bool use_base_case4();
    bool use_base_case8();
    bool use_base_case16();
    bool use_base_case32();
    bool use_base_case64();
    void fft_rec(int curr_n, ll* curr_x, ll* curr_y, int stride);
    void fft_base_case2(ll* curr_x, ll* curr_y, int stride);
    void fft_base_case4(ll* curr_x, ll* curr_y, int stride);
    void fft_base_case8(ll* curr_x, ll* curr_y, int stride);
    void fft_base_case16(ll* curr_x, ll* curr_y, int stride);
    void fft_base_case32(ll* curr_x, ll* curr_y, int stride);
    void fft_base_case64(ll* curr_x, ll* curr_y, int stride);
    void fft_scaled2(ll* curr_y, int stride, int k, int curr_n);
    void fft_scaled4(ll* curr_y, int stride, int k, int curr_n);
    void fft_scaled8(ll* curr_y, int stride, int k, int curr_n);
    void fft_scaled16(ll* curr_y, int stride, int k, int curr_n);
    void fft_scaled32(ll* curr_y, int stride, int k, int curr_n);
    void fft_scaled64(ll* curr_y, int stride, int k, int curr_n);
    void fft_scaled(int radix, ll* curr_y, int stride, int k, int curr_n);
};