#pragma once

#include "evaluable_function/evaluable_function.h"
#include "fft_helper/helper.h"

#include <vector>

class BasicNTT : public BaseNTT
{
public:
    BasicNTT(int log2n, ll q_p, ll w_p);
    std::string get_name();
    static std::string get_static_name();
    ull get_ops();
    void run();
};

class BasicNTT_Modif : public BaseNTT
{
public:
    BasicNTT_Modif(int log2n, ll q_p, ll w_p);
    std::string get_name();
    static std::string get_static_name();
    ull get_ops();
    void run();
};

class RecursiveNTT : public BaseNTT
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
    void fft_rec(std::vector<ll>& x, ll curr_n);
};

class RecursiveNTT2 : public BaseNTT
{
public:
    std::vector<ll> y;

    RecursiveNTT2(int log2n, ll q_p, ll w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ull get_ops() override;
    std::vector<ll> get_output() override;
    void run() override;
private:
    ull get_ops_rec(ll curr_n);
    void print_status();
    void fft_rec2(int curr_n, ll* curr_x, ll* curr_y, int stride);
};
