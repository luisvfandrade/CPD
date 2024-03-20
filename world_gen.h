#pragma once

#include <iostream>
#include <cstdlib>
#include <cstdint>

using namespace std;

// Constant to express the maximum number of species per grid.
#define N_SPECIES 9

extern unsigned int seed;

/** Function.
 * @param input_seed
**/
void init_r4uni(int input_seed);

/** Function.
 * @return Float.
**/
float r4_uni();

/** Function that generates the initial grid.
 * @param N Number of cells per side of the cube.
 * @param density Density of the initial population.
 * @param input_seed Seed for the random number generator.
 * @param p Size of the group of processors.
 * @param id Rank of the calling process.
 * @return Initial Grid.
**/
char ***gen_initial_grid(std::uint32_t N, float density, std::int32_t input_seed, int p, int id);

/** Function that frees the dynamic memory allocations done while creating the 
 * initial grid.
 * @param N Number of cells per side of the cube.
 * @param grid Current grid.
 * @param p Size of the group of processors.
 * @param id Rank of the calling process.
**/
void free_initial_grid(std::uint32_t N, char ***grid, int p, int id);
