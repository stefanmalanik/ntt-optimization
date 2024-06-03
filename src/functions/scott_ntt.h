#pragma once

#include "evaluable_function/bases.h"

#include <vector>


class ScottNTT : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    ScottNTT(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;
private:
    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    DAT reduce(DAT x);
    void fft_rec2(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride);
};

class ScottNTT_Prec : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    ScottNTT_Prec(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;
private:
    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    DAT reduce(DAT x);
    void fft_rec2(SIZ curr_n, DAT* curr_x, DAT* curr_y, SIZ stride);
};

class ScottNTT_Prec_SR : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    DAT word_mask, q2;
    ULL R_mask;

    ScottNTT_Prec_SR(SIZ log2n, DAT q_p, DAT w_p);
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

private:
    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    DAT reduce(DAT x);
    void fft_rec2(SIZ curr_n, SIZ curr_log2n, DAT* curr_x, DAT* curr_y, SIZ stride);
};

class ScottNTT_RedOpt : public BaseSimpleY, public BaseSimpleG, public BaseStatics
{
public:
    DAT word_mask, q2;
    ULL R_mask;
    DAT* mu_g;

    ScottNTT_RedOpt(SIZ log2n, DAT q_p, DAT w_p);
    virtual ~ScottNTT_RedOpt();
    static std::string get_static_name();
    
    std::string get_name() override;
    ULL get_ops() override;
    void run() override;

private:
    ULL get_ops_rec(SIZ curr_n);
    void print_status();
    DAT reduce(DAT x, DAT y);
    DAT mu_reduce(DAT x);
    void fft_rec2(SIZ curr_n, SIZ curr_log2n, DAT* curr_x, DAT* curr_y, SIZ stride);
};
