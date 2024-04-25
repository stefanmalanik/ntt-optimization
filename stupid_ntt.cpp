
#include <stdlib.h>
#include <filesystem>
#include <vector>
#include <iostream>
#include <fstream>
#include <cassert>

typedef unsigned long long ull;

ull modpow(ull w, ull k, ull N){
    ull res = 1;
    for(int i = 0; i < k; i++) res = (res * w) % N;
    return res;
}

void NTT(ull* input, ull* output, ull n, ull w, ull N){
    for(ull i = 0; i < n; i++){
        ull temp = 0;
        for(ull j = 0; j < n; j++){
            temp = (temp + input[j] * modpow(w, i*j, N)) % N;
        }
        output[i] = temp;
    }
}

void INTT(ull* input, ull* output, ull n, ull w_inv, ull N){
    for(ull i = 0; i < n; i++){
        ull temp = 0;
        for(ull j = 0; j < n; j++){
            temp = (temp + input[j] * modpow(w_inv, i*j, N)) % N;
        }
        output[i] = temp;
    }
}

int main(int argc, char** argv){
    if(argc != 2){
        std::cerr << "expects one argument: log2(input length)\n";
    }

    ull log2n = atoi(argv[1]); ull n = 1 << log2n;

    ull* input = (ull*) malloc(n * sizeof(ull));
    ull* ntt_output = (ull*) malloc(n * sizeof(ull));
    ull* intt_output = (ull*) malloc(n * sizeof(ull));
    ull* test_output = (ull*) malloc(n * sizeof(ull));
    ull N, w, w_inv, n_inv;

    std::string folder;
    if(log2n <=6) folder = "tiny";
    else if(log2n <= 12) folder = "small";
    else if(log2n <= 14) folder = "medium";
    else if(log2n <= 17) folder = "large";
    else folder = "huge"; 
    std::filesystem::path dir = "testcases/" + folder + "/" + std::to_string(log2n);

    for(auto entry: std::filesystem::directory_iterator(dir)){
        if(entry.is_regular_file()){
            std::ifstream file(entry.path());
            std::stringstream ss; ss << file.rdbuf();
            std::istringstream iss(entry.path().filename());
            std::vector<ull> nums; ull number;
            std::string filetype;

            while(iss >> number){
                nums.push_back(number);
                if(iss.peek() == '_') iss.ignore();
                if(iss.peek() == '.') {iss.ignore(); iss >> filetype;}
            }
            if(filetype == "in"){
                N = nums[0]; w = nums[1]; w_inv = nums[2]; n_inv = nums[3];
                for(int i = 0; i < n; i++){
                    ss >> input[i];
                    ss.ignore();
                }
            } else if (filetype == "out"){
                for(int i = 0; i < n; i++){
                    ss >> test_output[i];
                    ss.ignore();
                }
            }
        }
    }

    NTT(input, ntt_output, n, w, N);
    INTT(test_output, intt_output, n, w_inv, N);

    for(int i = 0; i < n; i++){
        assert(test_output[i] == ntt_output[i]);
        assert(input[i] == (intt_output[i] * n_inv) % N);
    }
}