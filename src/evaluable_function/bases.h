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

class BaseStatics: virtual public BaseNTT
{
public:
    static constexpr int word_size = 32;

    ll mu = 0;
    ll r2 = 0; 
    ll R = 0;

    BaseStatics();
    virtual ~BaseStatics() = default;
};