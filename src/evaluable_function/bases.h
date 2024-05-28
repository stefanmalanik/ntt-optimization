#pragma once 
#include "evaluable_function.h"


class BaseWithSimpleG : public BaseNTT
{
public:
    ll* g;

    BaseWithSimpleG(int log2n, ll q, ll w);
    virtual ~BaseWithSimpleG();
    
};

class BaseWithSimpleGY : public BaseWithSimpleG
{
public:
    ll* y;

    BaseWithSimpleGY(int log2n, ll q, ll w);
    virtual ~BaseWithSimpleGY();

    std::vector<ll> get_output() override;
};