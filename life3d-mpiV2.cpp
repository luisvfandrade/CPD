#include <iostream>
#include <stdlib.h>
#include <string>
#include <cstdint>
#include <iomanip>
#include <mpi.h>

#include "world_gen.h"
#include "board.h"

using namespace std;

int main(int argc, char* argv[]) {
    // MPI variables
    MPI_Status status;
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
    if ((generations = (uint32_t) atoi(argv[1])) < 0) {
        cerr << "Usage: numGenerations must be a positive integer."  << endl;
        MPI_Finalize();
        return 1;
    }
    else if ((cells_per_side = (uint32_t) atoi(argv[2])) < 3) {
        cerr << "Usage: cubeSide must be an integer greater or equal to 3." << endl;
        MPI_Finalize();
        return 1;
    }
    else if ((density_pop = stof(argv[3])) < 0 || density_pop > 1) {
        cerr << "Usage: initialDensity must be a float between 0 and 1." << endl;
        MPI_Finalize();
        return 1;
    }
    seed = (int32_t) atoi(argv[4]);

    int dimensions[3] = {0, 0, 0}; // To store dimensions of the processes' grid
    MPI_Dims_create(p, 3, dimensions);

    int periods[3] = {1, 1, 1}; // To set periodicity in each dimension
    int cart_rank;
    MPI_Comm cart_comm;
    MPI_Cart_create(MPI_COMM_WORLD, 3, dimensions, periods, 0, &cart_comm);
    MPI_Comm_rank(cart_comm, &cart_rank);

    // Calculate the size of each cube
    int cube_x = cells_per_side / dimensions[0];
    int cube_y = cells_per_side / dimensions[1];
    int cube_z = cells_per_side / dimensions[2];

    // Generate the grid on the main process
    if (!id) {
        Board b(cells_per_side, density_pop, seed);

        // Send a portion of the grid to each process
        for (int dest_rank = 0; dest_rank < p; ++dest_rank) {
            int dest_coords[3];
            MPI_Cart_coords(cart_comm, dest_rank, 3, dest_coords);
            int dest_x_start = dest_coords[0] * cube_x;
            int dest_y_start = dest_coords[1] * cube_y;
            int dest_z_start = dest_coords[2] * cube_z;

            int subgrid[cube_x][cube_y][cube_z];
            for (int i = 0; i < cube_x; ++i) {
                for (int j = 0; j < cube_y; ++j) {
                    for (int k = 0; k < cube_z; ++k) {
                        subgrid[i][j][k] = grid[dest_x_start + i][dest_y_start + j][dest_z_start + k];
                    }
                }
            }

            MPI_Send(subgrid, cube_x * cube_y * cube_z, MPI_INT, dest_rank, 0, MPI_COMM_WORLD);
        }
    }
    // Receive the portion of the grid
    int subgrid[cube_x][cube_y][cube_z];
    MPI_Recv(subgrid, cube_x * cube_y * cube_z, MPI_INT, 0, 0, MPI_COMM_WORLD, &status);

    double exec_time;
    exec_time = - MPI_Wtime();
    for (size_t i = 0; i <= generations; i++) {
        b.simulate(i);
    }
    exec_time += MPI_Wtime();

    cerr << fixed << setprecision(1) << exec_time << "s" << endl;

    b.print_records();

    MPI_Finalize();

    return 0;
}