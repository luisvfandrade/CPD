cmake_minimum_required(VERSION 3.24)

find_package(OpenMP REQUIRED)

set(SOURCE_FILES
    board.cpp
    world_gen.cpp
)

add_library(board STATIC ${SOURCE_FILES})
target_link_libraries(board PRIVATE OpenMP::OpenMP_CXX)
