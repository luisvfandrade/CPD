# Compiler
CC := mpic++

# Compiler flags
CXXFLAGS := -O2 -g -fopenmp

# Source files
SRCS := life3d-mpi.cpp board.cpp world_gen.cpp

# Header files
HEADERS := board.h speciesInfo.h world_gen.h

# Object files
OBJS := $(SRCS:.cpp=.o)

# Executable name
EXEC := life3d-mpi

# Command to compile the source files into object files
%.o: %.cpp $(HEADERS)
	$(CC) $(CXXFLAGS) -c $< -o $@

# The main build target
$(EXEC): $(OBJS)
	$(CC) $(CXXFLAGS) $(OBJS) -o $(EXEC)

# Clean target to remove object files and the executable
	rm -f $(OBJS)
clean:
	rm -f $(EXEC)
