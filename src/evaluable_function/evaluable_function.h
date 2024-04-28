#pragma once
#include <string>
#include "globals.h"

class EvaluableFunction
{
public:
    virtual std::string get_name() = 0;
    virtual void reinitialize();
    virtual ull get_ops();
    virtual void run() = 0;
};