#include "board/board.h"
#include "board/world_gen.h"
#include <iostream>
#include <string>
#include <cstring>
#include <array>
#include <omp.h>
#include <iomanip>
#include <unordered_map>

Board::Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed): 
_cells_per_side(cells_per_side), 
_density_pop(density_pop), 
records {{0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}} {
    grid = gen_initial_grid(_cells_per_side, _density_pop, seed);
    prev_grid = gen_initial_grid(_cells_per_side, _density_pop, seed);
};

Board::~Board() {
    free_initial_grid(_cells_per_side, grid);
    free_initial_grid(_cells_per_side, prev_grid);
};

void Board::simulate(std::uint64_t generation) {
    // Counts the number of each species in the current generation.
	std::uint64_t sums[9] = {0,0,0,0,0,0,0,0,0};

    // For each generation, iterate through every position of the cube.
    #pragma omp parallel
    {
        #pragma omp for reduction(+:sums[:9]) collapse(2)
        for (int x = 0; x < _cells_per_side; x++) {
            for (int y = (_cells_per_side - 1); y >= 0; y--) {
                for (int z = 0; z < _cells_per_side; z++) {
                    int neighbor_counter = 0; // Counts the number of live neighboring cells.
                    bool break_flag = false; // Serves as a break for the nested loops, while iterating through the neighbors.
                    int cell = prev_grid[x][y][z];

                    // Case where the cell is alive.
                    if (cell != 0) {
                        sums[cell - 1]++;

                        // For each position of the cube, iterate through its neighbors.
                        for (int dy = -1; dy <= 1 && !break_flag; dy++) {
                            for (int dz = -1; dz <= 1 && !break_flag; dz++) {
                                int nx1 = (x + 1 + _cells_per_side) % _cells_per_side;
                                int nx2 = (x - 1 + _cells_per_side) % _cells_per_side;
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
                        int species_dominance[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}; // Counts the number of each neighboring species, to determine the dominant.

                        // For each position of the cube, iterate through its neighbors.
                        for (int dy = -1; dy <= 1 && !break_flag; dy++) {
                            for (int dz = -1; dz <= 1 && !break_flag; dz++) {
                                int nx1 = (x + 1 + _cells_per_side) % _cells_per_side;
                                int nx2 = (x - 1 + _cells_per_side) % _cells_per_side;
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
                            for (int i = 1; i < 9; i++) {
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

        #pragma omp single nowait
        {
            char *** aux_grid;
            aux_grid = grid;
            grid = prev_grid;
            prev_grid = aux_grid;
        }

        #pragma omp for nowait
        for(size_t i = 0; i < 9; i++){
            if (sums[i] > records[i].maxNumber){
                records[i] = {sums[i], generation};
            }
        }  
    }
}

void Board::print_records() {
    for (size_t i = 0; i < 9; i++) {
        std::cout << std::to_string(i+1) << " " << std::to_string(records[i].maxNumber) << " " << std::to_string(records[i].generation) << std::endl;
    }
}

