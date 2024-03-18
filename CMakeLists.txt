cmake_minimum_required(VERSION 3.24)
project(Test CXX)

# Find MPI package
find_package(MPI REQUIRED)

include(CheckCXXCompilerFlag)

check_cxx_compiler_flag(-std=c++17 HAS_CXX17_FLAG)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -pedantic -O2")


if(HAS_CXX17_FLAG)
    set(CMAKE_CXX_STANDARD 17)
else()
    message(FATAL_ERROR "requires at least c++17")
endif()

# Set MPI compile flags
set(CMAKE_CXX_COMPILE_FLAGS "${CMAKE_CXX_COMPILE_FLAGS} ${MPI_COMPILE_FLAGS}")
set(CMAKE_CXX_LINK_FLAGS "${CMAKE_CXX_LINK_FLAGS} ${MPI_LINK_FLAGS}")

#set(CMAKE_INSTALL_PREFIX ${PROJECT_SOURCE_DIR})

set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(LIB_DIR ${PROJECT_SOURCE_DIR}/lib)
set(BIN_DIR ${PROJECT_SOURCE_DIR}/bin)

include_directories(${INCLUDE_DIR})
include_directories(${LIB_DIR})
include_directories(${BIN_DIR})
include_directories(${PROJECT_SOURCE_DIR}/src)


add_subdirectory(src)

