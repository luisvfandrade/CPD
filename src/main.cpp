#include <iostream>
#include <stdlib.h>
#include <string>
#include <cstdint>
//#include <omp.h>
#include "board/world_gen.h"
#include "board/board.h"
#include <iomanip>
#include <unordered_map>
#include <mpi.h>



struct SpecieInfo{
    std::uint64_t maxNumber;
    std::uint64_t generation;
};



int main(int argc, char** argv){
    MPI_Status status;
    int id, p;
    MPI_Init(&argc, &argv);

    MPI_Comm_rank(MPI_COMM_WORLD, &id);
    MPI_Comm_size(MPI_COMM_WORLD, &p);

    if(argc != 5){
        MPI_Finalize();
        exit(1);
    }
    std::uint32_t generations = (std::uint32_t) std::atoi(argv[1]);
    std::uint32_t cells_per_side = (std::uint32_t) std::atoi(argv[2]);
    float density_pop = std::stof(argv[3]);
    std::int32_t seed = (std::int32_t) std::atoi(argv[4]);
    double exec_time;
    Board b(cells_per_side, density_pop, seed, id, p);
    if (!id) {
        //exec_time = -omp_get_wtime();
    }


    // for (size_t i = 0; i <= generations; i++){
    //     b.simulate(i);
    // }
    if (!id) {
        //exec_time += omp_get_wtime();
        std::cerr << std::fixed << std::setprecision(1) << exec_time << "s" << std::endl;

        b.print_records();
    }
    MPI_Finalize();
    return 0;
}