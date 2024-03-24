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
        // init_initial_grid_main_worker(cells_per_side, seed);
        init_initial_grid_main_worker(cells_per_side, seed, false);
    }
    else
    {
        // receive_initial_grid(cells_per_side);
        init_initial_grid_main_worker(cells_per_side, seed, false);
    }
    grid = gen_initial_grid(_cells_per_side, _density_pop, seed, false);

    // init neighbors array
    neighbors = (char **)malloc(26 * sizeof(char *));
    edge_buffers = (char **)malloc(18 * sizeof(char *));
    if (neighbors == NULL || edge_buffers == NULL)
    {
        cerr << "Failed to allocate grid" << endl;
        exit(1);
    }

    // plane edge_buffers
    for (size_t i = 0; i < 6; i++)
    {
        std::uint32_t d1 = (i == 0 || i == 1) * _cells_per_side[1] + !(i == 0 || i == 1) * _cells_per_side[0];
        std::uint32_t d2 = (i == 4 || i == 5) * _cells_per_side[1] + !(i == 4 || i == 5) * _cells_per_side[2];
        neighbors[i] = (char *)malloc(d1 * d2 * sizeof(char));
        edge_buffers[i] = (char *)malloc(d1 * d2 * sizeof(char));
        for (std::uint32_t x = 0; x < d1; x++)
            for (std::uint32_t y = 0; y < d2; y++)
            {
                std::uint32_t d1_b = (i == 0) * (_cells_per_side[0] - 1) + !(i == 0 || i == 1) * x;
                std::uint32_t d2_b = (i == 3) * (_cells_per_side[1] - 1) + (i == 0 || i == 1) * x + (i == 4 || i == 5) * y;
                std::uint32_t d3_b = (i == 5) * (_cells_per_side[2] - 1) + !(i == 4 || i == 5) * y;
                edge_buffers[i][x * d2 + y] = prev_grid[d1_b][d2_b][d3_b];
            }
    }
    // edge edge_buffers
    for (int i = 0; i < 4; i++)
    {
        neighbors[i + 6] = (char *)malloc(_cells_per_side[0] * sizeof(char));
        edge_buffers[i + 6] = (char *)malloc(_cells_per_side[0] * sizeof(char));
        std::uint32_t y = (i == 1 || i == 2) * (_cells_per_side[1] - 1);
        std::uint32_t z = (i == 2 || i == 3) * (_cells_per_side[2] - 1);
        for (std::uint32_t x = 0; x < _cells_per_side[0]; x++)
        {
            edge_buffers[i + 6][x] = prev_grid[x][y][z];
        }
    }
    for (int i = 0; i <= 2; i += 2)
    {
        neighbors[i + 10] = (char *)malloc(_cells_per_side[1] * sizeof(char));
        neighbors[i + 14] = (char *)malloc(_cells_per_side[1] * sizeof(char));
        edge_buffers[i + 10] = (char *)malloc(_cells_per_side[1] * sizeof(char));
        edge_buffers[i + 14] = (char *)malloc(_cells_per_side[1] * sizeof(char));

        std::uint32_t z = (i == 2) * (_cells_per_side[2] - 1);
        for (std::uint32_t y = 0; y < _cells_per_side[1]; y++)
        {
            edge_buffers[i + 10][y] = prev_grid[_cells_per_side[0] - 1][y][z];
            edge_buffers[i + 14][y] = prev_grid[0][y][z];
        }
    }
    for (int i = 0; i <= 2; i += 2)
    {
        neighbors[i + 11] = (char *)malloc(_cells_per_side[2] * sizeof(char));
        neighbors[i + 15] = (char *)malloc(_cells_per_side[2] * sizeof(char));
        edge_buffers[i + 11] = (char *)malloc(_cells_per_side[2] * sizeof(char));
        edge_buffers[i + 15] = (char *)malloc(_cells_per_side[2] * sizeof(char));

        std::uint32_t x = (i == 0) * (_cells_per_side[0] - 1);
        for (std::uint32_t z = 0; z < _cells_per_side[2]; z++)
        {
            edge_buffers[i + 11][z] = prev_grid[x][0][z];
            edge_buffers[i + 15][z] = prev_grid[x][_cells_per_side[1] - 1][z];
        }
    }
    // corner
    for (int i = 0; i < 8; i++)
    {
        neighbors[i + 18] = (char *)malloc(1 * sizeof(char));
    }

    send_requests = (MPI_Request *)calloc(26, sizeof(MPI_Request));
    recv_requests = (MPI_Request *)calloc(26, sizeof(MPI_Request));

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
}

Board::~Board()
{
    free_initial_grid(_cells_per_side, grid);
    free_initial_grid(_cells_per_side, prev_grid);
    free(_cells_per_side);
    free(_mpi_worker_grid_dims);
    free(_mpi_worker_coords);
    free(send_requests);
    free(recv_requests);
    for (int i = 0; i < 26; i++)
    {
        free(neighbors[i]);
    }
    for (int i = 0; i < 18; i++)
    {
        free(edge_buffers[i]);
    }
    free(neighbors);
    free(edge_buffers);
}

void Board::simulate(std::uint64_t generation)
{
    send_edges();
    recv_edges();

    // Counts the number of each species in the current generation.
    std::uint64_t *generation_live_cells_counter = (std::uint64_t *)calloc(9, sizeof(std::uint64_t));
    std::uint64_t *reduced_generation_live_cells_counter = (std::uint64_t *)malloc(9 * sizeof(std::uint64_t));

    // For each generation, iterate through every position of the cube, except the edges.
    for (std::uint32_t x = 1; x < _cells_per_side[0] - 1; x++)
    {
        for (std::uint32_t y = 1; y < _cells_per_side[1] - 1; y++)
        {
            for (std::uint32_t z = 1; z < _cells_per_side[2] - 1; z++)
            {
                int neighbor_counter = 0; // Counts the number of live neighboring cells.
                bool break_flag = false;  // Serves as a break for the nested loops, while iterating through the neighbors.
                int cell = prev_grid[x][y][z];

                // Case where the cell is alive.
                if (cell != 0)
                {
                    generation_live_cells_counter[cell - 1]++;

                    // For each position of the cube, iterate through its neighbors.
                    for (int dy = -1; dy <= 1 && !break_flag; dy++)
                    {
                        for (int dz = -1; dz <= 1; dz++)
                        {
                            int nx1 = x + 1;
                            int nx2 = x - 1;
                            int ny = y + dy;
                            int nz = z + dz;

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
                        for (int dz = -1; dz <= 1; dz++)
                        {
                            int nx1 = x + 1;
                            int nx2 = x - 1;
                            int ny = y + dy;
                            int nz = z + dz;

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

    for (size_t i = 0; i < 26; i++)
        MPI_Wait(&send_requests[i], MPI_STATUS_IGNORE);
    for (size_t i = 0; i < 26; i++)
        MPI_Wait(&recv_requests[i], MPI_STATUS_IGNORE);

    // compute edges
    compute_edge_neighbors_0(generation_live_cells_counter);
    compute_edge_neighbors_1(generation_live_cells_counter);
    compute_edge_neighbors_2(generation_live_cells_counter);
    compute_edge_neighbors_3(generation_live_cells_counter);
    compute_edge_neighbors_4(generation_live_cells_counter);
    compute_edge_neighbors_5(generation_live_cells_counter);

    char ***aux_grid;
    aux_grid = grid;
    grid = prev_grid;
    prev_grid = aux_grid;

    // reduce
    MPI_Reduce(generation_live_cells_counter, reduced_generation_live_cells_counter, 9, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, grid_comm);
    if (_mpi_worker_rank != 0)
        return;
    // Update records. only master
    for (size_t i = 0; i < 9; i++)
    {
        if (reduced_generation_live_cells_counter[i] > records[i].maxNumber)
        {
            records[i] = {reduced_generation_live_cells_counter[i], generation};
        }
    }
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

void Board::send_edges()
{
    int *worker_coords = (int *)malloc(3 * sizeof(int));
    // do plane pass
    for (int i = 0; i < 6; i++)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += (i == 0) - (i == 1);
        worker_coords[1] += (i == 3) - (i == 2);
        worker_coords[2] += (i == 5) - (i == 4);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);

        int d1 = (i == 0 || i == 1) * _cells_per_side[1] + !(i == 0 || i == 1) * _cells_per_side[0];
        int d2 = (i == 4 || i == 5) * _cells_per_side[1] + !(i == 4 || i == 5) * _cells_per_side[2];
        MPI_Isend(edge_buffers[i], d1 * d2, MPI_CHAR, rank, i, grid_comm, &send_requests[i]);
        // MPI_Isend(edge_buffers[i], d1 * d2, MPI_CHAR, rank, 0, grid_comm, &send_requests[i]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;
    }

    // do edge pass
    for (int i = 0; i < 4; i++)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[1] += (i == 1 || i == 2) - (i == 0 || i == 3);
        worker_coords[2] += (i == 2 || i == 3) - (i == 0 || i == 1);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(edge_buffers[i + 6], _cells_per_side[0], MPI_CHAR, rank, i + 6, grid_comm, &send_requests[i + 6]);
        // MPI_Isend(edge_buffers[i + 6], _cells_per_side[0], MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 6]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 6 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;
    }
    for (int i = 0; i <= 2; i += 2)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += 1;
        worker_coords[2] += (i == 2) - (i == 0);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(edge_buffers[i + 10], _cells_per_side[1], MPI_CHAR, rank, i + 10, grid_comm, &send_requests[i + 10]);
        // MPI_Isend(edge_buffers[i + 10], _cells_per_side[1], MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 10]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 10 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;

        worker_coords[0] -= 2;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(edge_buffers[i + 14], _cells_per_side[1], MPI_CHAR, rank, i + 14, grid_comm, &send_requests[i + 14]);
        // MPI_Isend(edge_buffers[i + 14], _cells_per_side[1], MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 14]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 14 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;
    }
    for (int i = 0; i <= 2; i += 2)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += 1;
        worker_coords[1] += (i == 0) - (i == 2);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(edge_buffers[i + 11], _cells_per_side[2], MPI_CHAR, rank, i + 11, grid_comm, &send_requests[i + 11]);
        // MPI_Isend(edge_buffers[i + 11], _cells_per_side[2], MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 11]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 11 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;

        worker_coords[0] -= 2;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(edge_buffers[i + 15], _cells_per_side[2], MPI_CHAR, rank, i + 15, grid_comm, &send_requests[i + 15]);
        // MPI_Isend(edge_buffers[i + 15], _cells_per_side[2], MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 15]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 15 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;
    }

    // do corner pass
    for (int i = 0; i < 4; i++)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += 1;
        worker_coords[1] += (i == 1 || i == 2) - (i == 0 || i == 3);
        worker_coords[2] += (i == 2 || i == 3) - (i == 0 || i == 1);

        std::uint32_t y = (i == 1 || i == 2) * (_cells_per_side[1] - 1);
        std::uint32_t z = (i == 2 || i == 3) * (_cells_per_side[2] - 1);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(&prev_grid[_cells_per_side[0] - 1][y][z], 1, MPI_CHAR, rank, i + 18, grid_comm, &send_requests[i + 18]);
        // MPI_Isend(&prev_grid[_cells_per_side[0] - 1][y][z], 1, MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 18]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 18 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;

        worker_coords[0] -= 2;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Isend(&prev_grid[0][y][z], 1, MPI_CHAR, rank, i + 22, grid_comm, &send_requests[i + 22]);
        // MPI_Isend(&prev_grid[0][y][z], 1, MPI_CHAR, rank, 0, grid_comm, &send_requests[i + 22]);
        //cout << "worker (" << _mpi_worker_coords[0] << ", " << _mpi_worker_coords[1] << ", " << _mpi_worker_coords[2] << ") sending buffer " << i + 22 << " to worker (" << worker_coords[0] << ", " << worker_coords[1] << ", " << worker_coords[2] << ")" << endl;
    }
    free(worker_coords);
}

void Board::recv_edges()
{
    int *worker_coords = (int *)malloc(3 * sizeof(int));
    // do plane pass
    for (int i = 0; i < 6; i++)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += (i == 0) - (i == 1);
        worker_coords[1] += (i == 3) - (i == 2);
        worker_coords[2] += (i == 5) - (i == 4);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);

        int d1 = (i == 0 || i == 1) * _cells_per_side[1] + !(i == 0 || i == 1) * _cells_per_side[0];
        int d2 = (i == 4 || i == 5) * _cells_per_side[1] + !(i == 4 || i == 5) * _cells_per_side[2];
        MPI_Irecv(neighbors[i], d1 * d2, MPI_CHAR, rank, !(i % 2) * (i + 1) + (i % 2) * (i - 1), grid_comm, &recv_requests[i]);
        // MPI_Irecv(neighbors[i], d1 * d2, MPI_CHAR, rank, 0, grid_comm, &recv_requests[i]);
    }

    // do edge pass
    for (int i = 0; i < 4; i++)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[1] += (i == 1 || i == 2) - (i == 0 || i == 3);
        worker_coords[2] += (i == 2 || i == 3) - (i == 0 || i == 1);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 6], _cells_per_side[0], MPI_CHAR, rank, (i <= 1) * (i + 2) + (i > 1) * (i - 2) + 6, grid_comm, &recv_requests[i + 6]);
        // MPI_Irecv(neighbors[i + 6], _cells_per_side[0], MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 6]);
    }
    for (int i = 0; i <= 2; i += 2)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += 1;
        worker_coords[2] += (i == 2) - (i == 0);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 10], _cells_per_side[1], MPI_CHAR, rank, (i == 0) * (i + 6) + (i != 0) * (i + 2) + 10, grid_comm, &recv_requests[i + 10]);
        // MPI_Irecv(neighbors[i + 10], _cells_per_side[1], MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 10]);

        worker_coords[0] -= 2;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 14], _cells_per_side[1], MPI_CHAR, rank, (i == 0) * (i - 2) + (i != 0) * (i - 6) + 14, grid_comm, &recv_requests[i + 14]);
        // MPI_Irecv(neighbors[i + 14], _cells_per_side[1], MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 14]);
    }
    for (int i = 0; i <= 2; i += 2)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += 1;
        worker_coords[1] += (i == 0) - (i == 2);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 11], _cells_per_side[2], MPI_CHAR, rank, (i == 0) * (i + 6) + (i != 0) * (i + 2) + 11, grid_comm, &recv_requests[i + 11]);
        // MPI_Irecv(neighbors[i + 11], _cells_per_side[2], MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 11]);

        worker_coords[0] -= 2;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 15], _cells_per_side[2], MPI_CHAR, rank, (i == 0) * (i - 2) + (i != 0) * (i - 6) + 15, grid_comm, &recv_requests[i + 15]);
        // MPI_Irecv(neighbors[i + 15], _cells_per_side[2], MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 15]);
    }

    // do corner pass
    for (int i = 0; i < 4; i++)
    {
        std::memcpy(worker_coords, _mpi_worker_coords, 3 * sizeof(int));
        worker_coords[0] += 1;
        worker_coords[1] += (i == 1 || i == 2) - (i == 0 || i == 3);
        worker_coords[2] += (i == 2 || i == 3) - (i == 0 || i == 1);

        int rank;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 18], 1, MPI_CHAR, rank, (i <= 1) * (i + 6) + (i > 1) * (i + 2) + 18, grid_comm, &recv_requests[i + 18]);
        // MPI_Irecv(neighbors[i + 18], 1, MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 18]);

        worker_coords[0] -= 2;
        MPI_Cart_rank(grid_comm, worker_coords, &rank);
        MPI_Irecv(neighbors[i + 22], 1, MPI_CHAR, rank, (i <= 1) * (i - 2) + (i > 1) * (i - 6) + 22, grid_comm, &recv_requests[i + 22]);
        // MPI_Irecv(neighbors[i + 22], 1, MPI_CHAR, rank, 0, grid_comm, &recv_requests[i + 22]);
    }
    free(worker_coords);
}

void Board::compute_edge_neighbors_0(std::uint64_t *generation_live_cells_counter)
{
    // edge 0
    /*     for (std::uint32_t a = 0; a < _cells_per_side[1]; a++)
            for (std::uint32_t b = 0; b < _cells_per_side[2]; b++)
            {
                int neighbor_counter = 0; // Counts the number of live neighboring cells.
                bool break_flag = false;  // Serves as a break for the nested loops, while iterating through the neighbors.
                int cell = prev_grid[_cells_per_side[0] - 1][a][b];

                if (cell != 0)
                {
                    generation_live_cells_counter[cell - 1]++;

                    // For each position of the cube, iterate through its neighbors.
                    for (int dy = -1; dy <= 1 && !break_flag; dy++)
                    {
                        for (int dz = -1; dz <= 1; dz++)
                        {
                            int nx1 = x + 1;
                            int nx2 = x - 1;
                            int ny = y + dy;
                            int nz = z + dz;

                            // Only count if each neighbor is alive.
                            neighbor_counter += (ny != -1 && ny != _cells_per_side[1] && nz != -1 && nz != _cells_per_side[2]) * (neighbors[0][ny * _cells_per_side[2] + nz] != 0); // Above layer. normal case
                            neighbor_counter += (nz != -1 && nz != _cells_per_side[2]) * ((ny == -1) * (neighbors[13][nz] != 0) + (ny == _cells_per_side[1]) * (neighbors[11][nz] != 0)); // Above layer. y edges
                            neighbor_counter += (ny != -1 && ny != _cells_per_side[1]) * ((nz == -1) * (neighbors[10][ny] != 0) + (nz == _cells_per_side[2]) * (neighbors[12][ny] != 0)); // Above layer. z edges
                            neighbor_counter += (ny == -1 && nz == -1) * (neighbors[18][1] != 0) + (ny == -1 && nz == _cells_per_side[2]) * (neighbors[21][1] != 0) + (ny == _cells_per_side[1] && nz == -1) * (neighbors[19][1] != 0) + (ny == _cells_per_side[1] && nz == _cells_per_side[2]) * (neighbors[20][1] != 0); // Above layer. y&z edges

                            neighbor_counter += prev_grid[nx2][ny][nz] != 0;                                                                                                      // Below Layer.
                            neighbor_counter += !(dy == 0 && dz == 0) && prev_grid[nx2][ny][nz] != 0;                                                                             // Current layer.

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
            }
    */
    std::uint32_t x = _cells_per_side[0] - 1;
    std::uint32_t y;
    std::uint32_t z;

    // process edge 0
    for (y = 1; y < _cells_per_side[1] - 1; y++)
    {
        for (z = 1; z < _cells_per_side[2] - 1; z++)
        {
            int neighbor_counter = 0; // Counts the number of live neighboring cells.
            bool break_flag = false;  // Serves as a break for the nested loops, while iterating through the neighbors.
            int cell = prev_grid[x][y][z];

            // Case where the cell is alive.
            if (cell != 0)
            {
                generation_live_cells_counter[cell - 1]++;

                // For each position of the cube, iterate through its neighbors.
                for (int dy = -1; dy <= 1 && !break_flag; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        int nx2 = x - 1;
                        int ny = y + dy;
                        int nz = z + dz;

                        // Only count if each neighbor is alive.
                        neighbor_counter += (neighbors[0][ny * _cells_per_side[2] + nz] != 0);      // Above layer.
                        neighbor_counter += (prev_grid[nx2][ny][nz] != 0);                          // Below Layer.
                        neighbor_counter += (!(dy == 0 && dz == 0) && prev_grid[nx2][ny][nz] != 0); // Current layer.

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
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        int nx2 = x - 1;
                        int ny = y + dy;
                        int nz = z + dz;

                        int neighbor_above = neighbors[0][ny * _cells_per_side[2] + nz];
                        // Only count if the neighbor is alive.
                        neighbor_counter += neighbor_above != 0;
                        species_dominance[neighbor_above - 1] += neighbor_above != 0;

                        int neighbor_bellow = prev_grid[nx2][ny][nz];
                        // Only count if the neighbor is alive.
                        neighbor_counter += neighbor_bellow != 0;
                        species_dominance[neighbor_bellow - 1] += neighbor_bellow != 0;

                        int current_layer = (int)prev_grid[x][ny][nz];
                        neighbor_counter += !(dy == 0 && dz == 0) && current_layer != 0;
                        species_dominance[current_layer - 1] += !(dy == 0 && dz == 0) && current_layer != 0;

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
            edge_buffers[0][y * _cells_per_side[2] + z] = cell;
        }
    }

    // process edge 10 & 12
    for (int i = 0; i < 2; i++)
    {
        z = (i == 1) * (_cells_per_side[2] - 1);
        for (y = 1; y < _cells_per_side[1] - 1; y++)
        {

            int neighbor_counter = 0; // Counts the number of live neighboring cells.
            bool break_flag = false;  // Serves as a break for the nested loops, while iterating through the neighbors.
            int cell = prev_grid[x][y][z];

            // Case where the cell is alive.
            if (cell != 0)
            {
                generation_live_cells_counter[cell - 1]++;

                // For each position of the cube, iterate through its neighbors.
                for (int dy = -1; dy <= 1 && !break_flag; dy++)
                {
                    for (int dz = -(i == 1); dz <= (i == 0); dz++)
                    {
                        int nx2 = x - 1;
                        int ny = y + dy;
                        int nz = z + dz;

                        // Only count if each neighbor is alive.
                        neighbor_counter += (neighbors[0][ny * _cells_per_side[2] + nz] != 0);      // Above layer.
                        neighbor_counter += (prev_grid[nx2][ny][nz] != 0);                          // Below Layer.
                        neighbor_counter += (!(dy == 0 && dz == 0) && prev_grid[nx2][ny][nz] != 0); // Current layer.

                        // Live cell dies.
                        if (neighbor_counter > 13)
                        {
                            cell = 0;
                            break_flag = true;
                            break;
                        }
                    }
                }

                for (int dy = -1; dy <= 1; dy++)
                {
                    int nx2 = x - 1;
                    int ny = y + dy;
                    neighbor_counter += (neighbors[10 + (i == 1) * 2][ny] != 0);                       // Above layer.
                    neighbor_counter += (neighbors[4 + (i == 1)][nx2 * _cells_per_side[1] + ny] != 0); // Below Layer.
                    neighbor_counter += (neighbors[4 + (i == 1)][x * _cells_per_side[1] + ny] != 0);   // Current layer.

                    // Live cell dies.
                    if (neighbor_counter > 13)
                    {
                        cell = 0;
                        break;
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
                    for (int dz = -(i == 1); dz <= (i == 0); dz++)
                    {
                        int nx2 = x - 1;
                        int ny = y + dy;
                        int nz = z + dz;

                        int neighbor_above = neighbors[0][ny * _cells_per_side[2] + nz];
                        // Only count if the neighbor is alive.
                        neighbor_counter += neighbor_above != 0;
                        species_dominance[neighbor_above - 1] += neighbor_above != 0;

                        int neighbor_bellow = prev_grid[nx2][ny][nz];
                        // Only count if the neighbor is alive.
                        neighbor_counter += neighbor_bellow != 0;
                        species_dominance[neighbor_bellow - 1] += neighbor_bellow != 0;

                        int current_layer = (int)prev_grid[x][ny][nz];
                        neighbor_counter += !(dy == 0 && dz == 0) && current_layer != 0;
                        species_dominance[current_layer - 1] += !(dy == 0 && dz == 0) && current_layer != 0;

                        // Dead cell remains dead.
                        if (neighbor_counter > 10)
                        {
                            break_flag = true;
                            break;
                        }
                    }
                }

                for (int dy = -1; dy <= 1; dy++)
                {
                    int nx2 = x - 1;
                    int ny = y + dy;

                    int neighbor_above = neighbors[10 + (i == 1) * 2][ny];
                    // Only count if the neighbor is alive.
                    neighbor_counter += neighbor_above != 0;
                    species_dominance[neighbor_above - 1] += neighbor_above != 0;

                    int neighbor_bellow = neighbors[4 + (i == 1)][nx2 * _cells_per_side[1] + ny];
                    // Only count if the neighbor is alive.
                    neighbor_counter += neighbor_bellow != 0;
                    species_dominance[neighbor_bellow - 1] += neighbor_bellow != 0;

                    int current_layer = neighbors[4 + (i == 1)][x * _cells_per_side[1] + ny];
                    neighbor_counter += current_layer != 0;
                    species_dominance[current_layer - 1] += current_layer != 0;
                    // Dead cell remains dead.
                    if (neighbor_counter > 10)
                    {
                        break;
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
            edge_buffers[0][y * _cells_per_side[2] + z] = cell;
            edge_buffers[10 + (i == 1) * 2][y] = cell;
        }
    }

    // process edge 11 & 13
    for (int i = 0; i < 2; i++)
    {
        y = (i == 1) * (_cells_per_side[1] - 1);
        for (z = 1; z < _cells_per_side[2] - 1; z++)
        {

            int neighbor_counter = 0; // Counts the number of live neighboring cells.
            bool break_flag = false;  // Serves as a break for the nested loops, while iterating through the neighbors.
            int cell = prev_grid[x][y][z];

            // Case where the cell is alive.
            if (cell != 0)
            {
                generation_live_cells_counter[cell - 1]++;

                // For each position of the cube, iterate through its neighbors.
                for (int dy = -(i == 1); dy <= (i == 0) && !break_flag; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        int nx2 = x - 1;
                        int ny = y + dy;
                        int nz = z + dz;

                        // Only count if each neighbor is alive.
                        neighbor_counter += (neighbors[0][ny * _cells_per_side[2] + nz] != 0);      // Above layer.
                        neighbor_counter += (prev_grid[nx2][ny][nz] != 0);                          // Below Layer.
                        neighbor_counter += (!(dy == 0 && dz == 0) && prev_grid[nx2][ny][nz] != 0); // Current layer.

                        // Live cell dies.
                        if (neighbor_counter > 13)
                        {
                            cell = 0;
                            break_flag = true;
                            break;
                        }
                    }
                }

                for (int dz = -1; dz <= 1; dz++)
                {
                    int nx2 = x - 1;
                    int nz = z + dz;

                    neighbor_counter += (neighbors[11 + (i == 0) * 2][nz] != 0);                       // Above layer.
                    neighbor_counter += (neighbors[2 + (i == 1)][nx2 * _cells_per_side[2] + nz] != 0); // Below Layer.
                    neighbor_counter += (neighbors[2 + (i == 1)][x * _cells_per_side[2] + nz] != 0);   // Current layer.

                    // Live cell dies.
                    if (neighbor_counter > 13)
                    {
                        cell = 0;
                        break;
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
                for (int dy = -(i == 1); dy <= (i == 0) && !break_flag; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        int nx2 = x - 1;
                        int ny = y + dy;
                        int nz = z + dz;

                        int neighbor_above = neighbors[0][ny * _cells_per_side[2] + nz];
                        // Only count if the neighbor is alive.
                        neighbor_counter += neighbor_above != 0;
                        species_dominance[neighbor_above - 1] += neighbor_above != 0;

                        int neighbor_bellow = prev_grid[nx2][ny][nz];
                        // Only count if the neighbor is alive.
                        neighbor_counter += neighbor_bellow != 0;
                        species_dominance[neighbor_bellow - 1] += neighbor_bellow != 0;

                        int current_layer = (int)prev_grid[x][ny][nz];
                        neighbor_counter += !(dy == 0 && dz == 0) && current_layer != 0;
                        species_dominance[current_layer - 1] += !(dy == 0 && dz == 0) && current_layer != 0;

                        // Dead cell remains dead.
                        if (neighbor_counter > 10)
                        {
                            break_flag = true;
                            break;
                        }
                    }
                }

                for (int dz = -1; dz <= 1; dz++)
                {
                    int nx2 = x - 1;
                    int nz = z + dz;

                    int neighbor_above = neighbors[11 + (i == 0) * 2][nz];
                    // Only count if the neighbor is alive.
                    neighbor_counter += neighbor_above != 0;
                    species_dominance[neighbor_above - 1] += neighbor_above != 0;

                    int neighbor_bellow = neighbors[2 + (i == 1)][nx2 * _cells_per_side[2] + nz];
                    // Only count if the neighbor is alive.
                    neighbor_counter += neighbor_bellow != 0;
                    species_dominance[neighbor_bellow - 1] += neighbor_bellow != 0;

                    int current_layer = neighbors[2 + (i == 1)][x * _cells_per_side[2] + nz];
                    neighbor_counter += current_layer != 0;
                    species_dominance[current_layer - 1] += current_layer != 0;
                    // Dead cell remains dead.
                    if (neighbor_counter > 10)
                    {
                        break;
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
            edge_buffers[0][y * _cells_per_side[2] + z] = cell;
            edge_buffers[11 + (i == 0) * 2][z] = cell;
        }
    }
}

void Board::compute_edge_neighbors_1(std::uint64_t *generation_live_cells_counter)
{
}

void Board::compute_edge_neighbors_2(std::uint64_t *generation_live_cells_counter)
{
}

void Board::compute_edge_neighbors_3(std::uint64_t *generation_live_cells_counter)
{
}

void Board::compute_edge_neighbors_4(std::uint64_t *generation_live_cells_counter)
{
}

void Board::compute_edge_neighbors_5(std::uint64_t *generation_live_cells_counter)
{
}