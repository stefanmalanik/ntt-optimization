#pragma once

#include "evaluable_function/bases.h"
#include "fft_helper/helper.h"

#include <vector>

class BasicNTT : public BaseSimpleG
{
public:
    BasicNTT(SIZ log2n, DAT q_p, DAT w_p);
    std::string get_name();
    static std::string get_static_name();
    ULL get_ops();
    void run();
};

class BasicNTT_Modif : public BaseSimpleG
{
public:
    BasicNTT_Modif(SIZ log2n, DAT q_p, DAT w_p);
    std::string get_name();
    static std::string get_static_name();
    ULL get_ops();
    void run();
};
