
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

std::string get_tc_folder(ull log2n){
    std::string folder;
    if(log2n <=6) folder = "tiny";
    else if(log2n <= 12) folder = "small";
    else if(log2n <= 14) folder = "medium";
    else if(log2n <= 17) folder = "large";
    else folder = "huge"; 
    return "testcases/" + folder + "/" + std::to_string(log2n);
}

std::vector<ull> read_params(std::ifstream& file){
    std::string params; getline(file, params);
    std::stringstream pss(params);
    std::vector<ull> nums; ull number;
    while(pss >> number){
        nums.push_back(number);
        if(pss.peek() == ',') pss.ignore();
    }
    return nums;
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

int main2(int argc, char** argv){
    if(argc != 3){
        std::cerr << "expects two arguments: log2(input length), no. of testcases to run\n";
    }

    ull log2n = atoi(argv[1]); ull n = 1 << log2n;
    ull t = atoi(argv[2]);

    std::string tc_dir_name = get_tc_folder(log2n);
    std::filesystem::path dir = tc_dir_name;
    std::ifstream param_file(tc_dir_name + "/params.txt");

    for(ull tc = 0; tc < t; tc++){
        ull* input = (ull*) malloc(n * sizeof(ull));
        ull* ntt_output = (ull*) malloc(n * sizeof(ull));
        ull* intt_output = (ull*) malloc(n * sizeof(ull));
        ull* test_output = (ull*) malloc(n * sizeof(ull));

        std::vector<ull> nums = read_params(param_file);
        ull N, w, w_inv, n_inv;
        N = nums[0]; w = nums[1]; w_inv = nums[2]; n_inv = nums[3];

        std::string tc_name;
        for(auto num: nums) {
            if(!tc_name.empty()) tc_name += "_";
            tc_name = tc_name + std::to_string(num);
        }

        std::string tc_file_name = tc_dir_name + "/" + tc_name;
        std::ifstream input_file(tc_file_name + ".in"), output_file(tc_file_name + ".out");
        std::stringstream iss, oss; iss << input_file.rdbuf(); oss << output_file.rdbuf();
        for(int i = 0; i < n; i++){
            iss >> input[i]; iss.ignore();
            oss >> test_output[i]; oss.ignore();
        }

        NTT(input, ntt_output, n, w, N);
        NTT(test_output, intt_output, n, w_inv, N);

        for(int i = 0; i < n; i++){
            assert(test_output[i] == ntt_output[i]);
            assert(input[i] == (intt_output[i] * n_inv) % N);
        }
    }
}