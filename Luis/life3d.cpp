#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <omp.h>
#include "world_gen.h"

using namespace std;

struct Result {
  int value;
  int generation;
}; 

void debug(int generation, int cubeSide, char ***grid) {
    cout << "Generation " << generation << " ------------------------------" << endl;
    for (int x = 0; x < cubeSide; x++) {
        cout << "Layer " << x << ":" << endl;
        for (int y = 0; y < cubeSide; y++) {
            for(int z = 0; z < cubeSide; z++) 
                cout << (int) grid[x][y][z] << " ";
            cout << endl;
        }
        cout << endl;
    }
}

void simulation(int numGenerations, int cubeSide, char ***grid1, char ***grid2) {
    Result results[N_SPECIES];

    char ***grid = grid1;
    char ***prevGrid = grid2;
    char ***auxGrid;
    // debug(0, cubeSide, grid);
    for (int generation = 1; generation <= numGenerations; generation++) {
        int prevSpecies[N_SPECIES] = {0}; // Counts the number of each species in the previous generation.
        int species[N_SPECIES] = {0}; // Counts the number of each species per generation.

        // For each generation, iterate through every position of the cube.
        for (int x = 0; x < cubeSide; x++) {
            for (int y = 0; y < cubeSide; y++) {
                for (int z = 0; z < cubeSide; z++) {
                    int cell = prevGrid[x][y][z];
                    if (cell > 0) prevSpecies[cell - 1]++;

                    int neighbors[N_SPECIES] = {0}; // Counts the number of each neighboring species.
                    int totalCount = 0; // Counts the number of live neighbors.

                    int neighbor, neighborCount, max;
                    int maxCount = 0; // Counts the number of the dominant neighboring species.

                    // For each position of the cube, iterate through its 26 neighbors.
                    for (int dx = -1; dx <= 1; dx++) {
                        for (int dy = -1; dy <= 1; dy++) {
                            for (int dz = -1; dz <= 1; dz++) {
                                if (dx == 0 && dy == 0 && dz == 0) continue; // Skip the cell's position.

                                int nx = (x + dx + cubeSide) % cubeSide;
                                int ny = (y + dy + cubeSide) % cubeSide;
                                int nz = (z + dz + cubeSide) % cubeSide;
                                neighbor = prevGrid[nx][ny][nz];

                                // Only count if the neighbor is alive.
                                if (neighbor > 0) {
                                    totalCount++;
                                    if (totalCount > 13 || (cell == 0 && totalCount > 10)) goto neighborsFinish;
                                    
                                    neighborCount = ++neighbors[neighbor - 1];
                                    if (neighborCount > maxCount || (neighborCount == maxCount && neighbor < max)) {
                                        max = neighbor;
                                        maxCount = neighborCount;
                                    }
                                }
                            }
                        }
                    }
                    neighborsFinish:

                    // Live cell dies.
                    if (cell > 0 && (totalCount <= 4 || totalCount > 13))
                        cell = 0;
                    // Dead cell becomes alive.
                    else if (cell == 0 && (totalCount >= 7 && totalCount <= 10))
                        cell = max;
                    grid[x][y][z] = cell;

                    // Count the number of species in the new generation.
                    if (cell > 0) species[cell - 1]++;
                }
            }
        }
        // debug(generation, cubeSide, grid);
        auxGrid = grid;
        grid = prevGrid;
        prevGrid = auxGrid;

        for (int i = 0; i < N_SPECIES; i++) {
            // Update results.
            if ((generation == 1 && species[i] > prevSpecies[i]) || (generation > 1 && species[i] > results[i].value)) {
                results[i].value = species[i];
                results[i].generation = generation;
            }
            else if (generation == 1) {
                results[i].value = prevSpecies[i];
                results[i].generation = generation - 1;
            }

            // Print results.
            if (generation == numGenerations) {
                cout << i + 1 << " " << results[i].value << " " << results[i].generation << endl;
            }
        }
    }
}

int main(int argc, char* argv[]) {
    int numGenerations, cubeSide, inputSeed;
    float initialDensity;
    // Check parameters
    if (argc != 5) {
        cerr << "Usage: " << argv[0] << " numGenerations cubeSide initialDensity seed" << endl;
        return 1;
    }
    else if ((numGenerations = atoi(argv[1])) < 0) {
        cerr << "Usage: numGenerations must be a positive integer."  << endl;
        return 1;
    }
    else if ((cubeSide = atoi(argv[2])) < 3) {
        cerr << "Usage: cubeSide must be an integer greater or equal to 3." << endl;
        return 1;
    }
    else if ((initialDensity = atof(argv[3])) < 0 || initialDensity > 1) {
        cerr << "Usage: initialDensity must be a float between 0 and 1." << endl;
        return 1;
    }
    inputSeed = atoi(argv[4]);

    char ***grid1 = gen_initial_grid(cubeSide, initialDensity, inputSeed);
    char ***grid2 = gen_initial_grid(cubeSide, initialDensity, inputSeed);

    double exec_time;
    exec_time = -omp_get_wtime();
    simulation(numGenerations, cubeSide, grid1, grid2);
    exec_time += omp_get_wtime();

    cerr << fixed << setprecision(1) << exec_time << "s" << endl;

    free_initial_grid(cubeSide, grid1);
    free_initial_grid(cubeSide, grid2);
    // print_results();

    return 0;
}