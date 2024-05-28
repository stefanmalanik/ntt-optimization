#pragma once

#include "evaluable_function/bases.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


class ScottNTT : public BaseSimpleY, public BaseSimpleG
{
public:
    ll mu, r2, word_size;
    ull R;

    ScottNTT(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    void fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride);
};

class ScottNTT_Prec : public BaseSimpleY, public BaseSimpleG
{
public:
    ll mu, r2, word_size;
    ull R;

    ScottNTT_Prec(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    void fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride);
};