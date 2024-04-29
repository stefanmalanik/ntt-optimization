#pragma once
#include <string>
#include "globals.h"
#include <vector>

class EvaluableFunction
{
public:
    virtual std::string get_name() = 0;
    virtual void reinitialize();
    virtual ull get_ops();
    virtual void run() = 0;
    virtual void set_params(std::vector<ll> x_p, int log2n_p, ll q_p, ll w_p);
    virtual std::vector<ll> output();
};