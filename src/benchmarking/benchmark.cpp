#include "benchmark.h"
#include "tsc_x86.h"

#define CALIBRATE

Benchmark::Benchmark():
    target_num_runs(1 << 14),
    cycles_required(1e8)    
{}
Benchmark::Benchmark(int target_num_runs, ull cycles_required):
    target_num_runs(target_num_runs),
    cycles_required(cycles_required)    
{}

ull Benchmark::evaluate(EvaluableFunction& ef, int& num_runs){
    ull cycles = 0;
    ull start;
    
    // Warmup
    volatile double temp = 1;
    for(int i = 0; i < 1000; i++){
        temp += temp;
    }

#ifdef CALIBRATE
    while(num_runs < target_num_runs) {
        for (int i = 0; i < num_runs; ++i) {
            ef.reinitialize();
            start = start_tsc();
            ef.run();
            cycles += stop_tsc(start);
        }

        if(cycles >= cycles_required) break;

        num_runs *= 2;
    }
#endif

    cycles = 0;
    for (int i = 0; i < num_runs; ++i) {
        ef.reinitialize();
        start = start_tsc();
        ef.run();
        cycles += stop_tsc(start);
    }
    return cycles;
}

double Benchmark::get_perf(EvaluableFunction& ef, int num_runs){
    ull num_ops = ef.get_ops();

    ull cycles = evaluate(ef, num_runs);
    num_ops *= num_runs;

    if(cycles == 0){
        return -1;
    } 
    return (double) num_ops / cycles;
}
