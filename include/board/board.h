#pragma once
#include <vector>
#include <unordered_map>
#include <mpi.h>
#include "speciesInfo.h"

#define SPECIES 9





class Board
{
private:  
    char ***grid;
    char ***prev_grid;
    std::uint32_t* _cells_per_side;
    float _density_pop;
    int _mpi_worker_id;
    int _mpi_num_workers;

    MPI_Comm grid_comm;

    speciesInfo records[9];
    std::vector<int> offsets;

public:
    
    Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed, int &mpi_worker_id, int &mpi_num_workers);
    void simulate(std::uint64_t generation);
    std::pair<int,int> count_neighbors(int x, int y, int z);
    void print_records();
    ~Board();
};
