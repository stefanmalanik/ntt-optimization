#pragma once

#include "evaluable_function/evaluable_function.h"

class Benchmark
{
private:
    int target_num_runs;
    ull cycles_required;
public:
    Benchmark();
    Benchmark(int target_num_runs, ull cycles_required);

    ull evaluate(EvaluableFunction& ef, int& num_runs);

    double get_perf(EvaluableFunction& ef, int num_runs);
};