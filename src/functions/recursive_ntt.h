
#pragma once

#include "evaluable_function/bases.h"
#include "fft_helper/helper.h"

#include <vector>

class RecursiveNTT : public BaseSimpleG
{
public:
    RecursiveNTT(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();

    std::string get_name() override;
    ULL get_ops() override;
    void run() override;
private:
    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    void fft_rec(DAT* x, SIZ curr_n);
};

typedef long long DAT2;


class RecursiveNTT2 : public BaseSimpleY, public BaseSimpleG
{
public:

    RecursiveNTT2(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;
private:
    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    void fft_rec2(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride);
    void fft_rec3(SIZ curr_n, DAT2* curr_x, DAT2* curr_y, SIZ stride, DAT2* g_curr);
};
