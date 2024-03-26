#include <iostream>
#include <stdlib.h>
#include <string>
#include <cstdint>
#include <iomanip>
#include <mpi.h>

#include "world_gen.h"
#include "board.h"

using namespace std;

void debug(int id, int generation, int numLayers, int cubeSide, char ***grid) {
    cout << id << ": Generation " << generation << " ------------------------------" << endl;
    for (int x = 0; x < numLayers; x++) {
        cout << "Layer " << x << ":" << endl;
        for (int y = 0; y < cubeSide; y++) {
            for(int z = 0; z < cubeSide; z++) 
                cout << (int) grid[x][y][z] << " ";
            cout << endl;
        }
        cout << endl;
    }
}

int main(int argc, char* argv[]) {
    // MPI variables
    int id, p;
    // Parameters
    uint32_t generations, cells_per_side;
    int32_t seed;
    float density_pop;

    MPI_Init (&argc, &argv);

    MPI_Comm_rank (MPI_COMM_WORLD, &id);
    MPI_Comm_size (MPI_COMM_WORLD, &p);
    
    // Check parameters
    if (argc != 5) {
        cerr << "Usage: " << argv[0] << " numGenerations cubeSide initialDensity seed" << endl;
        MPI_Finalize();
        return 1;
    }
    else if ((generations = (uint32_t) atoi(argv[1])) < 0) {
        cerr << "Usage: numGenerations must be a positive integer."  << endl;
        MPI_Finalize();
        return 1;
    }
    else if ((cells_per_side = (uint32_t) atoi(argv[2])) < 3) {
        cerr << "Usage: cubeSide must be an integer greater or equal to 3." << endl;
        MPI_Finalize();
        return 1;
    }
    else if (cells_per_side < p) {
        cerr << "Usage: The number of processes in the group must be equal or lower to cubeSide." << endl;
        MPI_Finalize();
        return 1;
    }
    else if ((density_pop = stof(argv[3])) < 0 || density_pop > 1) {
        cerr << "Usage: initialDensity must be a float between 0 and 1." << endl;
        MPI_Finalize();
        return 1;
    }
    seed = (int32_t) atoi(argv[4]);

    Board b(cells_per_side, density_pop, seed, p, id);

    double exec_time;
    MPI_Barrier (MPI_COMM_WORLD);
    exec_time = - MPI_Wtime();
    for (size_t i = 0; i <= generations; i++) {
        b.simulate(i);
    }
    MPI_Barrier (MPI_COMM_WORLD);
    exec_time += MPI_Wtime();

    if (!id) {
        cerr << fixed << setprecision(1) << exec_time << "s" << endl;
        b.print_records();
    }

    MPI_Finalize();

    return 0;
}