#include "benchmark.h"
#include "tsc_x86.h"

#include <iomanip>
#include <filesystem>
#include <fstream> 

#define CALIBRATE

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

void Benchmark::measure(EvaluableFunction& ef, int num_runs){
    ull cycles = 0;
    ull start;
    
    // Warmup
    volatile double temp = 1;
    for(int i = 0; i < 1000; i++){
        temp += temp;
    }

    #ifdef CALIBRATE
        int calib_num_runs = 1;
        while(calib_num_runs < target_num_runs) {
            for (int i = 0; i < calib_num_runs; ++i) {
                ef.reinitialize();
                start = start_tsc();
                ef.run();
                cycles += stop_tsc(start);
            }

            if(cycles >= cycles_required) break;

            calib_num_runs *= 2;
        }
    #endif

    for (int i = 0; i < num_runs; ++i) {
        ef.reinitialize();

        int retval;
        retval = PAPI_hl_region_begin(ef.get_name().c_str());

        if(retval != PAPI_OK){
            printf("PAPI error %d: %s\n", retval, PAPI_strerror(retval));
            exit(1);    
        }

        ef.run();
        
        retval = PAPI_hl_region_end(ef.get_name().c_str());

        if(retval != PAPI_OK){
            printf("PAPI error %d: %s\n", retval, PAPI_strerror(retval));
            exit(1);    
        }
    }
}

std::pair<double, double> Benchmark::get_perf(EvaluableFunction& ef, int& num_runs){
    ull num_ops = ef.get_ops();

    ull cycles = evaluate(ef, num_runs);
    num_ops *= num_runs;

    if(cycles == 0){
        return std::make_pair(0, 0);
    } 
    return std::make_pair((double) cycles / num_runs, (double) num_ops / cycles);
}

void Benchmark::perform_test_and_write(std::string folder_to_write, EvaluableFunction& ef, int repetitions){
    if(!std::filesystem::exists(folder_to_write)){
            std::filesystem::create_directories(folder_to_write);
        }
        std::ofstream out_file(folder_to_write + "/" + ef.get_name() + ".csv");
        out_file << "cycles,perf\n";
        out_file << std::fixed << std::setprecision(5);
        for(int i = 0; i < repetitions; i++){
            int num_runs = 1;
            std::pair<ull, double> result = get_perf(ef, num_runs);
            out_file << result.first << "," << result.second << "\n";
        }
}