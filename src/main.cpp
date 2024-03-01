#include <iostream>
#include <stdlib.h>
#include <string>
#include <cstdint>
#include <omp.h>
#include "board/world_gen.h"
#include "board/board.h"
#include <iomanip>
#include <unordered_map>



struct SpecieInfo{
    std::uint64_t maxNumber;
    std::uint64_t generation;
};



int main(int argc, char** argv){
    if(argc > 5){
        exit(1);
    }
    std::uint32_t generations = (std::uint32_t) std::atoi(argv[1]);
    std::uint32_t cells_per_side = (std::uint32_t) std::atoi(argv[2]);
    float density_pop = std::stof(argv[3]);
    std::int32_t seed = (std::int32_t) std::atoi(argv[4]);

    Board b(cells_per_side, density_pop, seed);
    double exec_time;
    exec_time = -omp_get_wtime();
    for (size_t i = 0; i <= generations; i++){
        b.simulate(i);
    }
    exec_time += omp_get_wtime();
    std::cerr << std::fixed << std::setprecision(1) << exec_time << "s" << std::endl;
//
    b.print_records();
    return 0;
}