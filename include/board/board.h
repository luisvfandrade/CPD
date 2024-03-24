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
    char **neighbors;
    char **edge_buffers;
    std::uint32_t* _cells_per_side;
    float _density_pop;
    int _mpi_worker_rank;
    int* _mpi_worker_coords;
    int* _mpi_worker_grid_dims;
    int _mpi_num_workers;

    MPI_Comm grid_comm;
    MPI_Request* send_requests;
    MPI_Request* recv_requests;

    speciesInfo records[9];

    void init_initial_grid_main_worker(std::uint32_t &cells_per_side, std::int32_t &seed, bool send_grid_chunk = true);
    void receive_initial_grid(std::uint32_t &cells_per_side);
    void send_edges();
    void recv_edges();
    void compute_edge_neighbors_0(std::uint64_t* generation_live_cells_counter);
    void compute_edge_neighbors_1(std::uint64_t* generation_live_cells_counter);
    void compute_edge_neighbors_2(std::uint64_t* generation_live_cells_counter);
    void compute_edge_neighbors_3(std::uint64_t* generation_live_cells_counter);
    void compute_edge_neighbors_4(std::uint64_t* generation_live_cells_counter);
    void compute_edge_neighbors_5(std::uint64_t* generation_live_cells_counter);

public:
    
    Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed, int &mpi_worker_rank, int &mpi_num_workers);
    void simulate(std::uint64_t generation);
    std::pair<int,int> count_neighbors(int x, int y, int z);
    void print_records();
    void get_mpi_worker_info(int &mpi_worker_rank, std::uint32_t &cells_per_side, int* out_worker_coords, std::uint32_t* out_chunk_size, std::uint32_t* out_chunk_size_without_remainder = nullptr);
    ~Board();
};
