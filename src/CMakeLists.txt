cmake_minimum_required(VERSION 3.24)
project(Test CXX)

add_subdirectory(board)

find_package(OpenMP REQUIRED)

add_executable(life3d main.cpp)
target_link_libraries(life3d PRIVATE board OpenMP::OpenMP_CXX)