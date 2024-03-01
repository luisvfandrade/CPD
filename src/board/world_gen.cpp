#include "board/world_gen.h"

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

char ***gen_initial_grid(std::uint32_t N, float density, std::int32_t input_seed) {
    std::uint32_t x, y, z;

    char ***grid = (char ***) malloc(N * sizeof(char **));
    if (grid == NULL) {
        cerr << "Failed to allocate grid" << endl;
        exit(1);
    }
    for (x = 0; x < N; x++) {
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
    init_r4uni(input_seed);
    for (x = 0; x < N; x++)
        for (y = 0; y < N; y++)
            for (z = 0; z < N; z++)
            {
                if(r4_uni() < density){
                     grid[x][y][z] = (int)(r4_uni() * N_SPECIES) + 1;
                }
            }
    return grid;
}

void free_initial_grid(std::uint32_t N, char ***grid) {
    for (std::uint32_t i = 0; i < N; i++) {
        free(grid[i][0]);
        free(grid[i]);
    }
    free(grid);
}
