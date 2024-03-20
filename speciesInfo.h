#pragma once

#include <cstdint>

using namespace std;

// Structure that holds the maximum number of a species over all generations, and the generation where this maximum was achieved.
struct speciesInfo {
    uint64_t maxNumber;
    uint64_t generation;
};
