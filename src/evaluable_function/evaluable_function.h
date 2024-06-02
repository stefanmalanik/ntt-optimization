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
    // virtual void reinitialize();
    virtual ULL get_ops();
    virtual void run() = 0;
};

class BaseNTT : public EvaluableFunction
{
public:
    const SIZ n;
    const SIZ log2n;
    const DAT q;
    const DAT q2;
    const DAT w;
    DAT* x_in;

    BaseNTT(SIZ log2n, DAT q, DAT w);
    virtual ~BaseNTT() = default;
    static std::string get_static_name();

    virtual std::string get_name() = 0;
    
    virtual void set_input(std::vector<DAT> x_p);
    virtual std::vector<DAT> get_output();
};

class NTTFactoryBase
{
public: 
    virtual ~NTTFactoryBase() = default;
    virtual std::unique_ptr<BaseNTT> create(SIZ log2n, DAT q, DAT w) = 0;
    virtual std::string get_name() = 0;
};

template <class T>
class NTTFactory: public NTTFactoryBase
{
public: 
    std::unique_ptr<BaseNTT> create(SIZ log2n, DAT q, DAT w) override
    {
        return std::make_unique<T>(log2n, q, w);
    }
    std::string get_name() override
    {
        return T::get_static_name();
    }
};