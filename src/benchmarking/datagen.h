#pragma once

#include "evaluable_function/bases.h"

class Injector
{
public:
    Injector(SIZ data_size);
    virtual ~Injector();

    Injector(const Injector&) = delete;
    Injector& operator=(const Injector&) = delete;

    void inject(EvaluableFunction& ef);


protected:
    const SIZ data_size;

    SIZ curr_idx;

    DAT* const x;
    DAT* const y;

    inline virtual void regenerate(){};
};

class DatagenInjector : public Injector
{
public:
    DatagenInjector(SIZ q, SIZ cache_size, SIZ max_n);
    ~DatagenInjector() = default;

    DatagenInjector(const DatagenInjector&) = delete;
    DatagenInjector& operator=(const DatagenInjector&) = delete;


private:
    const SIZ q;
    void regenerate() override;
};