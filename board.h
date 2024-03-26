#pragma once

#include <vector>
#include <string>
#include <cstring>
#include <iostream>
#include <iomanip>
#include <mpi.h>

#include "world_gen.h"
#include "speciesInfo.h"

// Constant to express the maximum number of species per grid.
#define SPECIES 9

class Board {
    private:
        char ***grid; // Field that contains the grid to write to (with the generation's modifications).
        char ***prev_grid; // Field that contains the grid to read from.
        int num_layers; // Field that contains the number of assigned x layers.
        int _cells_per_side; // Field that contains the number of cells per side of the original cube.
        float _density_pop; // Field that contains the density of the initial population.
        int _p; // Field that contains the size of the group of processors.
        int _id; // Field that contains the rank of the calling process.
        speciesInfo records[9]; // Field that contains the output data, after each generation.
        MPI_Request req[4]; // Field that contains the status objects needed for process communication.

    public:
        /** Constructor of a Board object.
         * @param cells_per_side Number of cells per side of the cube.
         * @param density_pop Density of the initial population.
         * @param seed Seed for the random number generator.
         * @param p Size of the group of processors.
         * @param id Rank of the calling process.
        **/
        Board(std::uint32_t &cells_per_side, float &density_pop, std::int32_t &seed, int &p, int &id);

        /** Destructor of a Board object.
        **/
        ~Board();

        /** Function that computes a new generation of individuals based on the provided rules.
         * @param generation Number of the current generation.
        **/
        void simulate(std::uint64_t generation);

        /** Function that computes a new generation of individuals based on the provided rules.
        **/
        void print_records();
};
