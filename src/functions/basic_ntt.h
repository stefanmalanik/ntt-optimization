#pragma once

#include "evaluable_function/evaluable_function.h"
#include "fft_helper/helper.h"

#include <vector>

class BasicNTT : public BaseNTT
{
public:
    BasicNTT(int log2n, ll q_p, ll w_p);
    std::string get_name();
    ull get_ops();
    void run();
};

class BasicNTT_Modif : public BaseNTT
{
public:
    BasicNTT_Modif(int log2n, ll q_p, ll w_p);
    std::string get_name();
    ull get_ops();
    void run();
};

class RecursiveNTT : public BaseNTT
{
public:
    RecursiveNTT(int log2n, ll q_p, ll w_p);
    std::string get_name();
    ull get_ops();
    ull get_ops_rec(ll curr_n);
    void run();
    void fft_rec(std::vector<ll>& x, ll curr_n);
};
