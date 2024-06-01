#pragma once

#include "evaluable_function/bases.h"

class Injector
{
public:
    Injector(int data_size);
    virtual ~Injector();

    Injector(const Injector&) = delete;
    Injector& operator=(const Injector&) = delete;

    void inject(EvaluableFunction& ef);


protected:
    const int data_size;

    int curr_idx;

    ll* const x;
    ll* const y;

    inline virtual void regenerate(){};
};

class DatagenInjector : public Injector
{
public:
    DatagenInjector(int q, int cache_size, int max_n);
    ~DatagenInjector() = default;

    DatagenInjector(const DatagenInjector&) = delete;
    DatagenInjector& operator=(const DatagenInjector&) = delete;


private:
    const int q;
    void regenerate() override;
};