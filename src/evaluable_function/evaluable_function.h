#pragma once
#include <string>
#include "globals.h"
#include <vector>
#include <memory>

class EvaluableFunction
{
public:
    virtual ~EvaluableFunction() = default;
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
    std::vector<ll> x_in;

    BaseNTT(int log2n, ll q, ll w);
    virtual ~BaseNTT() = default;
    static std::string get_static_name();

    virtual std::string get_name() = 0;
    
    virtual void set_input(std::vector<ll> x_p);
    virtual std::vector<ll> get_output();
    virtual void reinitialize();
};

class NTTFactoryBase
{
public: 
    virtual ~NTTFactoryBase() = default;
    virtual std::unique_ptr<BaseNTT> create(int log2n, ll q, ll w) = 0;
    virtual std::string get_name() = 0;
};

template <class T>
class NTTFactory: public NTTFactoryBase
{
public: 
    std::unique_ptr<BaseNTT> create(int log2n, ll q, ll w) override
    {
        return std::make_unique<T>(log2n, q, w);
    }
    std::string get_name() override
    {
        return T::get_static_name();
    }
};