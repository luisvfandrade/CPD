#pragma once
#include <stdio.h>
#include <tuple>

int init_r4uni(const int &input_seed){
    int seed = input_seed + 987654321;
    return seed;
}

float r4_uni(unsigned &input_seed){
    int seed_in = input_seed;
    input_seed ^= (input_seed << 13);
    input_seed ^= (input_seed >> 17);
    input_seed ^= (input_seed << 5);
    return 0.5 + 0.2328306e-09 * (seed_in + (int) input_seed);
}