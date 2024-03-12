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
    int _cells_per_side;
    float _density_pop;

    speciesInfo records[9];

    void do_live_cell_logic(int x, int y, int z, std::uint64_t& sum, int& cell);
    void do_dead_cell_logic(int x, int y, int z, int& cell);
public:
    Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed);
    void simulate(std::uint64_t generation);
    void print_records();
    ~Board();
};
