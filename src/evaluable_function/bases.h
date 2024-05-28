#pragma once 
#include "evaluable_function.h"


class BaseSimpleG : virtual public BaseNTT
{
public:
    ll* g;

    BaseSimpleG();
    virtual ~BaseSimpleG();
    
};

class BaseSimpleY : virtual public BaseNTT
{
public:
    ll* y;

    BaseSimpleY();
    virtual ~BaseSimpleY();

    std::vector<ll> get_output() override;
};