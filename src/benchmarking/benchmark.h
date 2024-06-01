#pragma once

#include <utility>

#include "evaluable_function/evaluable_function.h"
#include "datagen.h"

class Benchmark
{
private:
    int target_num_runs;
    ull cycles_required;
    DatagenInjector& inj;
    int repetitions;
public:
    Benchmark(DatagenInjector& inj, int target_num_runs = 1 << 14, ull cycles_required = 1e8);

    ull evaluate(EvaluableFunction& ef, int& num_runs);
    std::pair<double, double> get_perf(EvaluableFunction& ef, int& num_runs);

    void perform_test_and_write(std::string folder_to_write, EvaluableFunction& ef, int repetitions);

};