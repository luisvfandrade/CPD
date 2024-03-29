#include "board.h"

Board::Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed, int &p, int &id): 
_cells_per_side(cells_per_side), 
_density_pop(density_pop),
_p(p),
_id(id), 
records {{0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}} {
    grid = gen_initial_grid(_cells_per_side, _density_pop, seed, p, id);
    prev_grid = gen_initial_grid(_cells_per_side, _density_pop, seed, p, id);
    // Division of the x-coordinate among the group of processes.
    num_layers = cells_per_side / p;
    if ((cells_per_side % p) > id) num_layers++;
};

Board::~Board() {
    free_initial_grid(_cells_per_side, grid, _p, _id);
    free_initial_grid(_cells_per_side, prev_grid, _p, _id);
};

void Board::simulate(std::uint64_t generation) {
    // Counts the number of each species in the current generation.
    std::uint64_t local_generation_records[SPECIES] = {0};
    std::uint64_t generation_records[SPECIES];

    MPI_Isend(&(prev_grid[num_layers][0][0]), _cells_per_side * _cells_per_side, MPI_CHAR, (_id + 1) % _p, generation + 'L', MPI_COMM_WORLD, &req[0]); // Send last assigned x layer to the next adjacent process.
    MPI_Isend(&(prev_grid[1][0][0]), _cells_per_side * _cells_per_side, MPI_CHAR, (_id - 1 + _p) % _p, generation + 'F', MPI_COMM_WORLD, &req[1]); // Send first assigned x layer to the previous adjacent process.
    MPI_Irecv(&(prev_grid[0][0][0]), _cells_per_side * _cells_per_side, MPI_CHAR, (_id - 1 + _p) % _p, generation + 'L', MPI_COMM_WORLD, &req[2]); // Receive last assigned x layer from the previous adjacent process.
    MPI_Irecv(&(prev_grid[num_layers + 1][0][0]), _cells_per_side * _cells_per_side, MPI_CHAR, (_id + 1) % _p, generation +'F', MPI_COMM_WORLD, &req[3]); // Receive first assigned x layer from the next adjacent process.

    // For each generation, iterate through every position of the cube (excluding edges).
    #pragma omp parallel
    {
        #pragma omp for reduction(+:local_generation_records[:9]) collapse(2)
        for (int x = 2; x < num_layers; x++) {
            for (int y = 0; y < _cells_per_side; y++) {
                for (int z = 0; z < _cells_per_side; z++) {
                    int neighbor_counter = 0; // Counts the number of live neighboring cells.
                    bool break_flag = false; // Serves as a break for the nested loops, while iterating through the neighbors.
                    int cell = prev_grid[x][y][z];

                    // Case where the cell is alive.
                    if (cell != 0) {
                        local_generation_records[cell - 1]++;

                        // For each position of the cube, iterate through its neighbors.
                        for (int dy = -1; dy <= 1 && !break_flag; dy++) {
                            for (int dz = -1; dz <= 1 && !break_flag; dz++) {
                                int nx1 = x + 1;
                                int nx2 = x - 1;
                                int ny = (y + dy + _cells_per_side) % _cells_per_side;
                                int nz = (z + dz + _cells_per_side) % _cells_per_side;

                                // Only count if each neighbor is alive.
                                neighbor_counter = (int) prev_grid[nx1][ny][nz] != 0 ? neighbor_counter + 1 : neighbor_counter; // Above layer.
                                neighbor_counter = (int) prev_grid[nx2][ny][nz] != 0 ? neighbor_counter + 1 : neighbor_counter; // Below Layer.
                                if (!(dy == 0 && dz == 0)) neighbor_counter = (int) prev_grid[x][ny][nz] != 0 ? neighbor_counter + 1 : neighbor_counter; // Current layer.
                                
                                // Live cell dies.
                                if (neighbor_counter > 13) {
                                    cell = 0;
                                    break_flag = true;
                                    break;
                                }
                            }
                        }
                        // Live cell dies.
                        if (neighbor_counter <= 4) cell = 0;
                    }
                    // Case where the cell is dead.
                    else {
                        int species_dominance[SPECIES] = {0}; // Counts the number of each neighboring species, to determine the dominant.

                        // For each position of the cube, iterate through its neighbors.
                        for (int dy = -1; dy <= 1 && !break_flag; dy++) {
                            for (int dz = -1; dz <= 1 && !break_flag; dz++) {
                                int nx1 = x + 1;
                                int nx2 = x - 1;
                                int ny = (y + dy + _cells_per_side) % _cells_per_side;
                                int nz = (z + dz + _cells_per_side) % _cells_per_side;

                                int neighbor_above = (int) prev_grid[nx1][ny][nz];
                                // Only count if the neighbor is alive.
                                if (neighbor_above != 0) {
                                    neighbor_counter++;
                                    species_dominance[neighbor_above-1]++;
                                }

                                int neighbor_bellow = (int) prev_grid[nx2][ny][nz];
                                // Only count if the neighbor is alive.
                                if (neighbor_bellow != 0) {
                                    neighbor_counter++;
                                    species_dominance[neighbor_bellow-1]++;
                                }
                            
                                if (!(dy == 0 && dz == 0)) {
                                    int current_layer = (int) prev_grid[x][ny][nz];
                                    // Only count if the neighbor is alive.
                                    if (current_layer != 0) {
                                        neighbor_counter++;
                                        species_dominance[current_layer-1]++;
                                    }
                                }
                                
                                // Dead cell remains dead.
                                if (neighbor_counter > 10) {
                                    break_flag = true;
                                    break;
                                }
                            }
                        }

                        // Dead cell becomes alive.
                        if (neighbor_counter >= 7 && neighbor_counter <= 10) {
                            int max_value = species_dominance[0];
                            int maxIndex = 1;
                            for (int i = 1; i < SPECIES; i++) {
                                if (species_dominance[i] > max_value || (species_dominance[i] == max_value && i < maxIndex)) {
                                    max_value = species_dominance[i];
                                    maxIndex = i+1;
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

        // To ensure that MPI calls are properly synchronized and not being called concurrently from multiple threads.
        #pragma omp single
        {
            // Processing of the positions on each edge layer was separated, to avoid idle time.
            for (int i = 0; i < 2; i++) {
                MPI_Wait(&req[2 + i], MPI_STATUS_IGNORE);
                int x = (i == 1) * num_layers + (i == 0) * 1;
                for (int y = 0; y < _cells_per_side; y++) {
                    for (int z = 0; z < _cells_per_side; z++) {
                        int neighbor_counter = 0; // Counts the number of live neighboring cells.
                        bool break_flag = false; // Serves as a break for the nested loops, while iterating through the neighbors.
                        int cell = prev_grid[x][y][z];

                        // Case where the cell is alive.
                        if (cell != 0) {
                            local_generation_records[cell - 1]++;

                            // For each position of the cube, iterate through its neighbors.
                            for (int dy = -1; dy <= 1 && !break_flag; dy++) {
                                for (int dz = -1; dz <= 1; dz++) {
                                    int nx1 = x + 1;
                                    int nx2 = x - 1;
                                    int ny = (y + dy + _cells_per_side) % _cells_per_side;
                                    int nz = (z + dz + _cells_per_side) % _cells_per_side;

                                    // Only count if each neighbor is alive.
                                    neighbor_counter += prev_grid[nx1][ny][nz] != 0; // Above layer.
                                    neighbor_counter += prev_grid[nx2][ny][nz] != 0; // Below Layer.
                                    neighbor_counter += !(dy == 0 && dz == 0) && prev_grid[x][ny][nz] != 0; // Current Layer.
                                    
                                    // Live cell dies.
                                    if (neighbor_counter > 13) {
                                        cell = 0;
                                        break_flag = true;
                                        break;
                                    }
                                }
                            }
                            // Live cell dies.
                            if (neighbor_counter <= 4) cell = 0;
                        }
                        // Case where the cell is dead.
                        else {
                            int species_dominance[SPECIES] = {0}; // Counts the number of each neighboring species, to determine the dominant.

                            // For each position of the cube, iterate through its neighbors.
                            for (int dy = -1; dy <= 1 && !break_flag; dy++) {
                                for (int dz = -1; dz <= 1; dz++) {
                                    int nx1 = x + 1;
                                    int nx2 = x - 1;
                                    int ny = (y + dy + _cells_per_side) % _cells_per_side;
                                    int nz = (z + dz + _cells_per_side) % _cells_per_side;

                                    // Only count if the neighbor is alive.
                                    int neighbor_above = prev_grid[nx1][ny][nz];
                                    neighbor_counter+=neighbor_above != 0;
                                    species_dominance[neighbor_above-1]+=neighbor_above != 0;

                                    // Only count if the neighbor is alive.
                                    int neighbor_bellow = prev_grid[nx2][ny][nz];
                                    neighbor_counter+=neighbor_bellow != 0;
                                    species_dominance[neighbor_bellow-1]+=neighbor_bellow != 0;

                                    // Only count if the neighbor is alive.
                                    int current_layer = prev_grid[x][ny][nz];
                                    neighbor_counter+=!(dy == 0 && dz == 0) && current_layer != 0;
                                    species_dominance[current_layer-1]+=!(dy == 0 && dz == 0) && current_layer != 0;
                                    
                                    // Dead cell remains dead.
                                    if (neighbor_counter > 10) {
                                        break_flag = true;
                                        break;
                                    }
                                }
                            }

                            // Dead cell becomes alive.
                            if (neighbor_counter >= 7 && neighbor_counter <= 10) {
                                int max_value = species_dominance[0];
                                int maxIndex = 1;
                                for (int i = 1; i < SPECIES; i++) {
                                    if (species_dominance[i] > max_value || (species_dominance[i] == max_value && i < maxIndex)) {
                                        max_value = species_dominance[i];
                                        maxIndex = i+1;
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

            MPI_Reduce(local_generation_records, generation_records, SPECIES, MPI_UINT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
            MPI_Waitall(2, req, MPI_STATUS_IGNORE); // Wait for the process to be done sending its initial edge layers.
        }

        #pragma omp single nowait
        {
            char *** aux_grid;
            aux_grid = grid;
            grid = prev_grid;
            prev_grid = aux_grid;
        }

        if (_id == 0) {
            // Update records.
            #pragma omp for nowait
            for (size_t i = 0; i < SPECIES; i++) {
                if (generation_records[i] > records[i].maxNumber) {
                    records[i] = {generation_records[i], generation};
                }
            }
        }
    }
}

void Board::print_records() {
    for (size_t i = 0; i < 9; i++) {
        std::cout << std::to_string(i+1) << " " << std::to_string(records[i].maxNumber) << " " << std::to_string(records[i].generation) << std::endl;
    }
}

