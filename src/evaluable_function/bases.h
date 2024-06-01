#pragma once
#include "evaluable_function.h"

class BaseSimpleG : virtual public BaseNTT
{
public:
    ll* g;

    BaseSimpleG();
    virtual ~BaseSimpleG();

};

class BaseEnhancedG : virtual public BaseNTT
{
public:
    ll* g_enhanced;

    BaseEnhancedG();
    virtual ~BaseEnhancedG();

    FORCE_INLINE
    ll* getStridePointer(ll log_stride){
        // 2 -> n
        // 4 -> n + n / 2 = 3 / 2 * n
        // 8 -> n + n / 2 + n / 4 = 7 / 4 * n

        // k -> 2 * (k - 1) / (k) * n
        // logk -> (1 << logk - 1) >> (logk - 1) * n
        int offset = n * ((1 << log_stride) - 1) >> (log_stride - 1);
        // std::cout << log_stride << " " << offset << std::endl;
        return g_enhanced + offset;
    }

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

    ll mu;
    ll r2;
    ll R;

    BaseStatics();
    virtual ~BaseStatics() = default;
};
