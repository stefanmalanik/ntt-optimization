
#pragma once

#include "evaluable_function/bases.h"
#include "fft_helper/helper.h"

#include <vector>

class RecursiveNTT : public BaseSimpleG
{
public:
    RecursiveNTT(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();

    std::string get_name() override;
    ull get_ops() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    void fft_rec(ll* x, ll curr_n);
};

class RecursiveNTT2 : public BaseSimpleY, public BaseSimpleG
{
public:

    RecursiveNTT2(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    void fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride);
};
