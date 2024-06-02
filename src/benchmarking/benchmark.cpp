#include "benchmark.h"
#include "tsc_x86.h"

#include <iomanip>
#include <filesystem>
#include <fstream> 

#define CALIBRATE

Benchmark::Benchmark(DatagenInjector& inj, SIZ target_num_runs, ULL cycles_required):
    target_num_runs(target_num_runs),
    cycles_required(cycles_required),
    inj(inj)
{}

ULL Benchmark::evaluate(EvaluableFunction& ef, SIZ& num_runs){
    ULL cycles = 0;
    ULL start;
    
    // Warmup
    volatile double temp = 1;
    for(SIZ i = 0; i < 1000; i++){
        temp += temp;
    }

    #ifdef CALIBRATE
        while(num_runs < target_num_runs) {
            for (SIZ i = 0; i < num_runs; ++i) {
                inj.inject(ef);
                // ef.reinitialize();
                start = start_tsc();
                ef.run();
                cycles += stop_tsc(start);
            }

            if(cycles >= cycles_required) break;

            num_runs *= 2;
        }
    #endif

    cycles = 0;
    for (SIZ i = 0; i < num_runs; ++i) {
        inj.inject(ef);
        // ef.reinitialize();        
        start = start_tsc();
        ef.run();
        cycles += stop_tsc(start);
    }
    return cycles;
}

std::pair<double, double> Benchmark::get_perf(EvaluableFunction& ef, SIZ& num_runs){
    ULL num_ops = ef.get_ops();

    ULL cycles = evaluate(ef, num_runs);
    num_ops *= num_runs;

    if(cycles == 0){
        return std::make_pair(0, 0);
    } 
    return std::make_pair((double) cycles / num_runs, (double) num_ops / cycles);
}

void Benchmark::perform_test_and_write(std::string folder_to_write, EvaluableFunction& ef, SIZ repetitions){
    if(!std::filesystem::exists(folder_to_write)){
            std::filesystem::create_directories(folder_to_write);
        }
        std::ofstream out_file(folder_to_write + "/" + ef.get_name() + ".csv");
        out_file << "cycles,perf\n";
        out_file << std::fixed << std::setprecision(5);
        for(SIZ i = 0; i < repetitions; i++){
            SIZ num_runs = 1;
            std::pair<ULL, double> result = get_perf(ef, num_runs);
            out_file << result.first << "," << result.second << "\n";
        }
}