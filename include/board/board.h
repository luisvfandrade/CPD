#pragma once
#include <vector>
#include <unordered_map>
#include "speciesInfo.h"

#define SPECIES 9





class Board
{
private:  
    char ***grid;
    char ***prev_grid;
    std::uint32_t _cells_per_side;
    float _density_pop;

    speciesInfo records[9];
    std::vector<int> offsets;

public:
    
    Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed);
    void simulate(size_t &generation);
    std::pair<int,int> count_neighbors(int x, int y, int z);
    void print_records();
    ~Board();
};
