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
};

class BaseNTT : public EvaluableFunction
{
public:
    const int n;
    const int log2n;
    const ll q;
    const ll w;
    std::vector<ll> g;
    std::vector<ll> x;

    BaseNTT(int log2n, ll q, ll w);

    void set_input(std::vector<ll> x_p);
    std::vector<ll> get_output();
    void reinitialize();
};