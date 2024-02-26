cmake_minimum_required(VERSION 3.24)
project(Test CXX)

add_subdirectory(board)

find_package(OpenMP REQUIRED)

add_executable(main main.cpp)
target_link_libraries(main PRIVATE board OpenMP::OpenMP_CXX)