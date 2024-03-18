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
char ***gen_initial_grid(std::uint32_t N, float density, std::int32_t input_seed, bool init_vals) {
    std::uint32_t N_multi_dim[3] = {N, N, N};
    return gen_initial_grid(N_multi_dim, density, input_seed, init_vals);
}

char ***gen_initial_grid(std::uint32_t* N, float density, std::int32_t input_seed, bool init_vals) {
    std::uint32_t x, y, z;

    char ***grid = (char ***) malloc(N[0] * sizeof(char **));
    if (grid == NULL) {
        cerr << "Failed to allocate grid" << endl;
        exit(1);
    }
    for (x = 0; x < N[0]; x++) {
        grid[x] = (char **) malloc(N[1] * sizeof(char *));
        if(grid[x] == NULL) {
            cerr << "Failed to allocate grid row" << endl;
            exit(1);
        }
        grid[x][0] = (char *) calloc(N[1] * N[2], sizeof(char));
        if (grid[x][0] == NULL) {
            cerr << "Failed to allocate grid row content" << endl;
            exit(1);
        }
        for (y = 1; y < N[1]; y++)
            grid[x][y] = grid[x][0] + y * N[2];
    }
    if (!init_vals)
        return grid;
    init_r4uni(input_seed);
    for (x = 0; x < N[0]; x++)
        for (y = 0; y < N[1]; y++)
            for (z = 0; z < N[2]; z++)
            {
                if(r4_uni() < density){
                     grid[x][y][z] = (int)(r4_uni() * N_SPECIES) + 1;
                }
            }
    return grid;
}

void free_initial_grid(std::uint32_t N, char ***grid) {
    std::uint32_t N_multi_dim[3] = {N, N, N};
    free_initial_grid(N_multi_dim, grid);
}

void free_initial_grid(std::uint32_t* N, char ***grid) {
    for (std::uint32_t i = 0; i < N[0]; i++) {
        free(grid[i][0]);
        free(grid[i]);
    }
    free(grid);
}
