#pragma once

#include "evaluable_function/evaluable_function.h"

#include <vector>

typedef unsigned __int128 __uint128_t;


class ScottNTT : public BaseNTT
{
public:
    std::vector<ll> y;
    ll mu, r2, word_size;
    ull R;

    ScottNTT(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    void fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride);
};

class ScottNTT_Prec : public BaseNTT
{
public:
    std::vector<ll> y;
    ll mu, r2, word_size;
    ull R;

    ScottNTT_Prec(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    void fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride);
};

class ScottNTT_Prec_SR : public BaseNTT
{
public:
    std::vector<ll> y;
    ll mu, r2, word_size, q2, word_mask;
    ull R, R_mask;

    ScottNTT_Prec_SR(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    ll reduce(ll x);
    void fft_rec2(int curr_n, int curr_log2n, ll* curr_x, ll* curr_y, int stride);
};