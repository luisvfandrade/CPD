#include "board/board.h"
#include "board/world_gen.h"
#include <iostream>
#include <string>
#include <cstring>
#include <array>
#include <omp.h>
#include <iomanip>
#include <unordered_map>
#include <mpi.h>

Board::Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed, int &mpi_worker_rank, int &mpi_num_workers) : _density_pop(density_pop),
                                                                                                                                  _mpi_worker_rank(mpi_worker_rank),
                                                                                                                                  _mpi_num_workers(mpi_num_workers),
                                                                                                                                  records{{0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}}
{
    // init mpi grid communicator
    _mpi_worker_grid_dims = (int *)calloc(3, sizeof(int));
    MPI_Dims_create(mpi_num_workers, 3, _mpi_worker_grid_dims);

    int periodic[3] = {1, 1, 1};
    MPI_Cart_create(MPI_COMM_WORLD, 3, _mpi_worker_grid_dims, periodic, 0, &grid_comm);

    _mpi_worker_coords = (int *)calloc(3, sizeof(int));
    _cells_per_side = (std::uint32_t *)malloc(3 * sizeof(std::uint32_t));
    get_mpi_worker_info(mpi_worker_rank, cells_per_side, _mpi_worker_coords, _cells_per_side);

    if (!mpi_worker_rank)
    {
        init_initial_grid_main_worker(cells_per_side, seed);
        //init_initial_grid_main_worker(cells_per_side, seed, false);
    }
    else
    {
        receive_initial_grid(cells_per_side);
        //init_initial_grid_main_worker(cells_per_side, seed, false);

    }
    grid = gen_initial_grid(_cells_per_side, _density_pop, seed, false);

    // tests to see if non cubic matrix allocation was working correctly
    // std::cout << "worker " << _mpi_worker_rank << " grid dims: (" << worker_grid_dims[0] << ", " << worker_grid_dims[1] << ", " << worker_grid_dims[2] << ")" << endl;
    // std::cout << "worker " << _mpi_worker_rank << " _cells_per_side: (" << _cells_per_side[0] << ", " << _cells_per_side[1] << ", " << _cells_per_side[2] << ")" << endl;

    std::uint32_t *worker_cells_per_side_without_remainder = (std::uint32_t *)malloc(3 * sizeof(std::uint32_t));
    get_mpi_worker_info(_mpi_worker_rank, cells_per_side, _mpi_worker_coords, _cells_per_side, worker_cells_per_side_without_remainder);
    std::uint32_t start_x = _mpi_worker_coords[0] * worker_cells_per_side_without_remainder[0];
    std::uint32_t start_y = _mpi_worker_coords[1] * worker_cells_per_side_without_remainder[1];
    std::uint32_t start_z = _mpi_worker_coords[2] * worker_cells_per_side_without_remainder[2];
    char ***initial_grid = gen_initial_grid(cells_per_side, _density_pop, seed); // generates the board
    for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
        for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
            for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
                if (prev_grid[x][y][z] != initial_grid[x + start_x][y + start_y][z + start_z])
                    std::cout << "worker " << _mpi_worker_rank << " is stinky on (" << x + start_x << ", " << y + start_y << ", " << z + start_z << ")" << endl;
    free(worker_cells_per_side_without_remainder);

    // if (_mpi_worker_rank == 0) {
    //     int count = 0;
    //     for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
    //         for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
    //             for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
    //                 grid[x][y][z] = count++;
    //     count = 0;
    //     for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
    //         for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
    //             for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
    //                 if ((int) grid[x][y][z] != count++)
    //                     std::cout << "!!!!=====grid(" << x << ", " << y << ", " << z << "): " << (int) grid[x][y][z] << endl;
    //     for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
    //         for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
    //             for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
    //                 std::cout << "grid(" << x << ", " << y << ", " << z << "): " << (int) prev_grid[x][y][z] << endl;
    // }
};

Board::~Board()
{
    free_initial_grid(_cells_per_side, grid);
    free_initial_grid(_cells_per_side, prev_grid);
    free(_cells_per_side);
    free(_mpi_worker_grid_dims);
    free(_mpi_worker_coords);
};

void Board::simulate(std::uint64_t generation)
{
    // Counts the number of each species in the current generation.
    speciesInfo generation_records[9] = {{0, generation}, {0, generation}, {0, generation}, {0, generation}, {0, generation}, {0, generation}, {0, generation}, {0, generation}, {0, generation}};

    // For each generation, iterate through every position of the cube.
    for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
    {
        for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
        {
            for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
            {
                int neighbor_counter = 0; // Counts the number of live neighboring cells.
                bool break_flag = false;  // Serves as a break for the nested loops, while iterating through the neighbors.
                int cell = prev_grid[x][y][z];

                // Case where the cell is alive.
                if (cell != 0)
                {
                    generation_records[cell - 1].maxNumber++;

                    // For each position of the cube, iterate through its neighbors.
                    for (int dy = -1; dy <= 1 && !break_flag; dy++)
                    {
                        for (int dz = -1; dz <= 1 && !break_flag; dz++)
                        {
                            int nx1 = (x + 1 + _cells_per_side[0]) % _cells_per_side[0];
                            int nx2 = (x - 1 + _cells_per_side[0]) % _cells_per_side[0];
                            int ny = (y + dy + _cells_per_side[1]) % _cells_per_side[1];
                            int nz = (z + dz + _cells_per_side[2]) % _cells_per_side[2];

                            // Only count if each neighbor is alive.
                            neighbor_counter = (int)prev_grid[nx1][ny][nz] != 0 ? neighbor_counter + 1 : neighbor_counter; // Above layer.
                            neighbor_counter = (int)prev_grid[nx2][ny][nz] != 0 ? neighbor_counter + 1 : neighbor_counter; // Below Layer.
                            if (!(dy == 0 && dz == 0))
                                neighbor_counter = (int)prev_grid[x][ny][nz] != 0 ? neighbor_counter + 1 : neighbor_counter; // Current layer.

                            // Live cell dies.
                            if (neighbor_counter > 13)
                            {
                                cell = 0;
                                break_flag = true;
                                break;
                            }
                        }
                    }
                    // Live cell dies.
                    if (neighbor_counter <= 4)
                        cell = 0;
                }
                // Case where the cell is dead.
                else
                {
                    int species_dominance[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}; // Counts the number of each neighboring species, to determine the dominant.

                    // For each position of the cube, iterate through its neighbors.
                    for (int dy = -1; dy <= 1 && !break_flag; dy++)
                    {
                        for (int dz = -1; dz <= 1 && !break_flag; dz++)
                        {
                            int nx1 = (x + 1 + _cells_per_side[0]) % _cells_per_side[0];
                            int nx2 = (x - 1 + _cells_per_side[0]) % _cells_per_side[0];
                            int ny = (y + dy + _cells_per_side[1]) % _cells_per_side[1];
                            int nz = (z + dz + _cells_per_side[2]) % _cells_per_side[2];

                            int neighbor_above = (int)prev_grid[nx1][ny][nz];
                            // Only count if the neighbor is alive.
                            if (neighbor_above != 0)
                            {
                                neighbor_counter++;
                                species_dominance[neighbor_above - 1]++;
                            }

                            int neighbor_bellow = (int)prev_grid[nx2][ny][nz];
                            // Only count if the neighbor is alive.
                            if (neighbor_bellow != 0)
                            {
                                neighbor_counter++;
                                species_dominance[neighbor_bellow - 1]++;
                            }

                            if (!(dy == 0 && dz == 0))
                            {
                                int current_layer = (int)prev_grid[x][ny][nz];
                                // Only count if the neighbor is alive.
                                if (current_layer != 0)
                                {
                                    neighbor_counter++;
                                    species_dominance[current_layer - 1]++;
                                }
                            }

                            // Dead cell remains dead.
                            if (neighbor_counter > 10)
                            {
                                break_flag = true;
                                break;
                            }
                        }
                    }

                    // Dead cell becomes alive.
                    if (neighbor_counter >= 7 && neighbor_counter <= 10)
                    {
                        int max_value = species_dominance[0];
                        int maxIndex = 1;
                        for (int i = 1; i < 9; i++)
                        {
                            if (species_dominance[i] > max_value || (species_dominance[i] == max_value && i < maxIndex))
                            {
                                max_value = species_dominance[i];
                                maxIndex = i + 1;
                            }
                        }
                        cell = maxIndex;
                    }
                }

                // Update the value of the cell, according to the rules.
                grid[x][y][z] = cell;
            }
        }
    }

    // Update records.
    for (size_t i = 0; i < 9; i++)
    {
        if (generation_records[i].maxNumber > records[i].maxNumber)
        {
            records[i] = {generation_records[i].maxNumber, generation_records[i].generation};
        }
    }

    char ***aux_grid;
    aux_grid = grid;
    grid = prev_grid;
    prev_grid = aux_grid;
}

void Board::get_mpi_worker_info(int &mpi_worker_rank, std::uint32_t &cells_per_side, int *out_worker_coords, std::uint32_t *out_chunk_size, std::uint32_t *out_chunk_size_without_remainder)
{
    int *worker_grid_dims = (int *)calloc(3, sizeof(int));
    MPI_Dims_create(_mpi_num_workers, 3, worker_grid_dims);

    MPI_Cart_coords(grid_comm, mpi_worker_rank, 3, out_worker_coords);
    for (int i = 0; i < 3; i++)
    {
        out_chunk_size[i] = cells_per_side / worker_grid_dims[i] + (out_worker_coords[i] + 1 == worker_grid_dims[i]) * (cells_per_side % worker_grid_dims[i]);
        if (out_chunk_size_without_remainder)
            out_chunk_size_without_remainder[i] = cells_per_side / worker_grid_dims[i];
    }
    free(worker_grid_dims);
}

void Board::print_records()
{
    for (size_t i = 0; i < 9; i++)
    {
        std::cout << std::to_string(i + 1) << " " << std::to_string(records[i].maxNumber) << " " << std::to_string(records[i].generation) << std::endl;
    }
}

void Board::init_initial_grid_main_worker(std::uint32_t &cells_per_side, std::int32_t &seed, bool send_grid_chunk)
{
    std::vector<MPI_Request *> requests;
    char ***initial_grid = gen_initial_grid(cells_per_side, _density_pop, seed); // generates the board

    // here it should send the respective data to each worker
    std::uint32_t *worker_cells_per_side_without_remainder = (std::uint32_t *)malloc(3 * sizeof(std::uint32_t));
    if (send_grid_chunk)
    {
        int *worker_coords = (int *)calloc(3, sizeof(int));
        std::uint32_t *worker_cells_per_side = (std::uint32_t *)malloc(3 * sizeof(std::uint32_t));
        for (int i = 1; i < _mpi_num_workers; i++)
        {
            get_mpi_worker_info(i, cells_per_side, worker_coords, worker_cells_per_side, worker_cells_per_side_without_remainder);
            std::uint32_t start_x = worker_coords[0] * worker_cells_per_side_without_remainder[0];
            std::uint32_t start_y = worker_coords[1] * worker_cells_per_side_without_remainder[1];
            std::uint32_t start_z = worker_coords[2] * worker_cells_per_side_without_remainder[2];
            int count = 0;
            for (std::uint32_t x = start_x; x < start_x + worker_cells_per_side[0]; x++)
                for (std::uint32_t y = start_y; y < start_y + worker_cells_per_side[1]; y++)
                {
                    MPI_Request *request = new MPI_Request();
                    requests.push_back(request);
                    MPI_Isend(initial_grid[x][y] + start_z, worker_cells_per_side[1], MPI_CHAR, i, i * cells_per_side * cells_per_side + count, MPI_COMM_WORLD, request);
                    // MPI_Send(initial_grid[x][y]+start_z, worker_cells_per_side[1], MPI_CHAR, i, 0, MPI_COMM_WORLD);
                    count++;
                }
        }
        free(worker_cells_per_side);
        free(worker_coords);
    }

    // update the prev grid to the correct size
    prev_grid = gen_initial_grid(_cells_per_side, _density_pop, seed, false);
    get_mpi_worker_info(_mpi_worker_rank, cells_per_side, _mpi_worker_coords, _cells_per_side, worker_cells_per_side_without_remainder);
    std::uint32_t start_x = _mpi_worker_coords[0] * worker_cells_per_side_without_remainder[0];
    std::uint32_t start_y = _mpi_worker_coords[1] * worker_cells_per_side_without_remainder[1];
    std::uint32_t start_z = _mpi_worker_coords[2] * worker_cells_per_side_without_remainder[2];
    free(worker_cells_per_side_without_remainder);
    for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
        for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
            for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
                prev_grid[x][y][z] = initial_grid[x + start_x][y + start_y][z + start_z];
    for (size_t i = 0; i < requests.size(); i++)
        MPI_Wait(requests[i], MPI_STATUS_IGNORE);
    free_initial_grid(cells_per_side, initial_grid);
}

void Board::receive_initial_grid(std::uint32_t &cells_per_side)
{
    std::vector<MPI_Request *> requests;

    // here the workers should wait to receive its cube
    prev_grid = gen_initial_grid(_cells_per_side, _density_pop, 0, false);
    int count = 0;
    for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
        for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
        {
            MPI_Request *request = new MPI_Request();
            requests.push_back(request);
            MPI_Irecv(prev_grid[x][y], _cells_per_side[2], MPI_CHAR, 0, _mpi_worker_rank * cells_per_side * cells_per_side + count, MPI_COMM_WORLD, request);
            // MPI_Recv(prev_grid[x][y], _cells_per_side[2], MPI_CHAR, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            count++;
        }
    for (size_t i = 0; i < requests.size(); i++)
        MPI_Wait(requests[i], MPI_STATUS_IGNORE);
}
