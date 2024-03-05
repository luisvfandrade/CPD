#include "board/board.h"
#include "board/world_gen.h"
#include <iostream>
#include <string>
#include <cstring>
#include <array>
#include <omp.h>
#include <iomanip>
#include <unordered_map>

typedef std::pair<int, std::size_t> map_entry;

Board::Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed)
    : _cells_per_side(cells_per_side), _density_pop(density_pop), records{
        {0,0},{0,0},{0,0},
        {0,0},{0,0},{0,0},
        {0,0},{0,0},{0,0}
    }, offsets{-1,0,1}{
    grid = gen_initial_grid(_cells_per_side, _density_pop, seed);
    prev_grid = gen_initial_grid(_cells_per_side, _density_pop, seed);
};

Board::~Board(){
    free_initial_grid(_cells_per_side, grid);
    free_initial_grid(_cells_per_side, prev_grid);
};

void Board::simulate(std::uint64_t generation){
    speciesInfo generation_records[9] ={{0,generation},{0,generation},{0,generation},
                                        {0,generation},{0,generation},{0,generation},
                                        {0,generation},{0,generation},{0,generation}};
    std::uint64_t sums[9] = {0,0,0,0,0,0,0,0,0};

    #pragma omp parallel for reduction(+:sums[:9])
    for(int x = 0; x < _cells_per_side; x++)
        for(int y = (_cells_per_side - 1); y >= 0; y--)
            for(int z = 0; z < _cells_per_side; z++){
                int counter = 0;
                int flag = 0;
                int cell = grid[x][y][z];
                if (cell != 0){
                    sums[prev_grid[x][y][z]-1]++;
                    for(int dy = -1; dy <= 1 && flag == 0; dy++)
                        for(int dz = -1; dz <= 1 && flag == 0; dz++){
                            counter = (int) grid[(x+1)%_cells_per_side][(y+dy+_cells_per_side)%_cells_per_side][(z+dz+_cells_per_side)%_cells_per_side] != 0 ? counter + 1 : counter;
                            counter = (int) grid[(x-1+_cells_per_side) % _cells_per_side][(y+dy+_cells_per_side)%_cells_per_side][(z+dz+_cells_per_side)%_cells_per_side] != 0 ? counter + 1 : counter;
                            
                            if(!(dy == 0 && dz == 0))
                                counter = (int) grid[x][(y+dy+_cells_per_side)%_cells_per_side][(z+dz+_cells_per_side)%_cells_per_side] != 0 ? counter + 1 : counter;
                            if(counter > 13){
                                prev_grid[x][y][z] = 0;
                                flag = 1;
                                break;
                            }
                        }
                    if (counter <= 4){
                        prev_grid[x][y][z] = 0;
                    }


                }else{
                    int species_dominance[9] = {0,0,0,0,0,0,0,0,0};
                    for(int dy = -1; dy <= 1 && flag == 0; dy++)
                        for(int dz = -1; dz <= 1 && flag == 0; dz++){
                            int neighbor_above = (int) grid[(x+1)%_cells_per_side][(y+dy+_cells_per_side)%_cells_per_side][(z+dz+_cells_per_side)%_cells_per_side];
                            int neighbor_bellow = (int) grid[(x-1+_cells_per_side) % _cells_per_side][(y+dy+_cells_per_side)%_cells_per_side][(z+dz+_cells_per_side)%_cells_per_side];
                            if(neighbor_above != 0){
                                counter++;
                                species_dominance[neighbor_above-1]++;
                            }
                            if(neighbor_bellow != 0){
                                counter++;
                                species_dominance[neighbor_bellow-1]++;
                            }
                            if(!(dy == 0 && dz == 0)){
                                int current_layer = (int) grid[x][(y+dy+_cells_per_side)%_cells_per_side][(z+dz+_cells_per_side)%_cells_per_side];
                                if(current_layer != 0){
                                    counter++;
                                    species_dominance[current_layer-1]++;
                                }
                            }
                            if(counter > 10){
                                flag = 1;
                                break;
                            }
                    }
                    if(counter >= 7 && flag == 0){
                        int max_value = species_dominance[0];
                        int maxIndex = 1;
                        for(int i = 1; i < 9; i++){
                            if(species_dominance[i] > max_value || (species_dominance[i] == max_value && i < maxIndex)){
                                max_value = species_dominance[i];
                                maxIndex = i+1;
                            }
                        }
                        prev_grid[x][y][z] = maxIndex;
                    }
                }
            }


    /* for(int i = 0; i < _cells_per_side; i++){
        for(int j = 0; j < _cells_per_side; j++){
            std::memcpy(grid[i][j], prev_grid[i][j], _cells_per_side * sizeof(char));
        }
    } */

    for(size_t i = 0; i < 9; i++){
        if (sums[i] > records[i].maxNumber){
            records[i] = {sums[i], generation_records[i].generation};
        }
    }

    char *** aux_grid;
    aux_grid = grid;
    grid = prev_grid;
    prev_grid = aux_grid;
}

void Board::print_records(){
    for(size_t i = 0; i < 9; i++){
        std::cout << std::to_string(i+1) << " " << std::to_string(records[i].maxNumber) << " " << std::to_string(records[i].generation) << std::endl;
    }
}

