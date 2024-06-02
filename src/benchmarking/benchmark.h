#pragma once

#include <utility>

#include "evaluable_function/evaluable_function.h"
#include "datagen.h"

class Benchmark
{
private:
    SIZ target_num_runs;
    ULL cycles_required;
    DatagenInjector& inj;
    SIZ repetitions;
public:
    Benchmark(DatagenInjector& inj, SIZ target_num_runs = 1 << 14, ULL cycles_required = 1e8);

    ULL evaluate(EvaluableFunction& ef, SIZ& num_runs);
    std::pair<double, double> get_perf(EvaluableFunction& ef, SIZ& num_runs);

    void perform_test_and_write(std::string folder_to_write, EvaluableFunction& ef, SIZ repetitions);

};