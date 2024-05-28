#pragma once

#include "evaluable_function/bases.h"
#include "fft_helper/helper.h"

#include <vector>

class BasicNTT : public BaseWithSimpleG
{
public:
    BasicNTT(int log2n, ll q_p, ll w_p);
    std::string get_name();
    static std::string get_static_name();
    ull get_ops();
    void run();
};

class BasicNTT_Modif : public BaseWithSimpleG
{
public:
    BasicNTT_Modif(int log2n, ll q_p, ll w_p);
    std::string get_name();
    static std::string get_static_name();
    ull get_ops();
    void run();
};
