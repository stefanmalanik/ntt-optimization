#include "datagen.h"

#include <algorithm>
#include <iostream>

Injector::Injector(int data_size):
    data_size(data_size),
    curr_idx(0),
    x(new (std::align_val_t(ALIGNMENT)) ll[data_size]),
    y(new (std::align_val_t(ALIGNMENT)) ll[data_size])
{
    regenerate();
}

Injector::~Injector()
{
    operator delete[] (x, std::align_val_t(ALIGNMENT));
    operator delete[] (y, std::align_val_t(ALIGNMENT));
}

void Injector::inject(EvaluableFunction &ef)
{
    BaseNTT* b_ntt = dynamic_cast<BaseNTT*>(&ef);
    if(!b_ntt){
        std::cerr << "Injection failed, not a BaseNTT" << std::endl;
        exit(1);
    }
    int n = b_ntt->n;

    if(n > data_size){
        std::cerr << "Data size too small" << std::endl;
        exit(1);
    }

    if(curr_idx + n > data_size){
        // Data is exhausted, regenerate
        regenerate();
        curr_idx = 0;
    }
    
    b_ntt->x_in = x + curr_idx;

    // Dynamically interpret type and inject y based on that
    BaseSimpleY* bsy = dynamic_cast<BaseSimpleY*>(&ef);
    if(bsy){
        bsy->y = y + curr_idx;
    }

    // Move pointer with at least n while keeping alignment
    n = std::max(n, int(ALIGNMENT / sizeof(ll)));
    curr_idx += n;
}

DatagenInjector::DatagenInjector(int q, int cache_size, int max_n):
    Injector(std::max(int(cache_size / sizeof(ll)), max_n)),
    q(q)
{}

void DatagenInjector::regenerate()
{
    // Refresh the data
    for(int i = 0; i < data_size; i++){
        x[i] = rand() % q;
    }
}
