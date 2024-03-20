#include "world_gen.h"

unsigned int seed;

void init_r4uni(int input_seed) {
    seed = (unsigned int)(input_seed + 987654321);
}

float r4_uni() {
    int seed_in = seed;

    seed ^= (seed << 13);
    seed ^= (seed >> 17);
    seed ^= (seed << 5);

    return 0.5 + 0.2328306e-09 * (seed_in + (int) seed);
}

char ***gen_initial_grid(std::uint32_t N, float density, std::int32_t input_seed, int p, int id) {
    std::uint32_t num_layers, first_x, x, y, z;

    // Division of the x-coordinate among the group of processes.
    num_layers = N / p;
    if ((N % p) > id) num_layers++;

    char ***grid = (char ***) malloc((num_layers + 2) * sizeof(char **)); // Each process will contain and process its assigned x layers, plus the top and bottom adjacent layers for reading purposes only
    if (grid == NULL) {
        cerr << "Failed to allocate grid" << endl;
        exit(1);
    }

    for (x = 0; x < (num_layers + 2); x++) {
        grid[x] = (char **) malloc(N * sizeof(char *));
        if(grid[x] == NULL) {
            cerr << "Failed to allocate grid row" << endl;
            exit(1);
        }
        grid[x][0] = (char *) calloc(N * N, sizeof(char));
        if (grid[x][0] == NULL) {
            cerr << "Failed to allocate grid row content" << endl;
            exit(1);
        }
        for (y = 1; y < N; y++)
            grid[x][y] = grid[x][0] + y * N;
    }

    // Calculates the calling process' index of the first assigned x layer.
    first_x = (N / p) * id;
    first_x += ((N % p) > id) ? id : (N % p);

    init_r4uni(input_seed);
    bool break_flag = false; // Serves as a break for the nested loops, while iterating through the neighbors.
    for (x = 0; x < N && !break_flag; x++)
        for (y = 0; y < N && !break_flag; y++)
            for (z = 0; z < N && !break_flag; z++) {
                if(r4_uni() < density) {
                    if (x < first_x) int ignore = (int)(r4_uni() * N_SPECIES) + 1; // Ignore cell, as it is not part of the calling process' assigned positions.
                    else if (x < first_x + num_layers) grid[x - first_x + 1][y][z] = (int)(r4_uni() * N_SPECIES) + 1;
                    else break_flag = true;
                }
            }
    return grid;
}

void free_initial_grid(std::uint32_t N, char ***grid, int p, int id) {
    std::uint32_t num_layers = N / p;
    if ((N % p) > id) num_layers++;

    for (std::uint32_t i = 0; i < (num_layers + 2); i++) {
        free(grid[i][0]);
        free(grid[i]);
    }
    free(grid);
}
