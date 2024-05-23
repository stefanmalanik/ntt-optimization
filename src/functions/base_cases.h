
#pragma once

#include "evaluable_function/evaluable_function.h"
#include "fft_helper/helper.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


#define use_base_case(num) \
    bool use_base_case##num();

#define fft_base_case(num) \
    void fft_base_case##num(ll* curr_x, ll* curr_y, int q2, int stride);

#define fft_scaled(num) \
    void fft_scaled##num(ll* curr_y, int q2, int stride, int idx);


// Version optimized with strength reduction, common subexpression elimination
class Base_cases : public BaseNTT
{
public:
    std::vector<ll> y;
    ll mu, r2, word_size;
    ull R_m;

    Base_cases(int log2n, ll q_p, ll w_p);
    ~Base_cases();
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
    ull get_ops_rec(ll curr_n);
    void print_status();
protected:
    ll reduce(ll x);
    std::string get_name_base_cases();
    std::string get_name_radix();
    int get_log_radix();
    use_base_case(2);
    use_base_case(4);
    use_base_case(8);
    use_base_case(16);
    use_base_case(32);
    use_base_case(64);
    void fft_rec(int curr_n, int log2_curr_n, int q2, ll* curr_x, ll* curr_y, int stride);
    fft_base_case(2);
    fft_base_case(4);
    fft_base_case(8);
    fft_base_case(16);
    fft_base_case(32);
    fft_base_case(64);
    fft_scaled(2);
    fft_scaled(4);
    fft_scaled(8);
    fft_scaled(16);
    fft_scaled(32);
    fft_scaled(64);
};