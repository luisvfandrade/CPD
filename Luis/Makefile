# Compiler.
CXX := g++

# Compiler flags.
CXXFLAGS := -std=c++11 -Wall -Wextra -fopenmp

# Source files.
SRCS := life3d.cpp world_gen.cpp

# Object files.
OBJS := $(SRCS:.cpp=.o)

# Executable name.
TARGET := life3d

# Default rule.
all: $(TARGET)

# Rule to build the executable.
$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $(OBJS) -o $(TARGET)

# Rule to compile source files.
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Clean rule.
clean:
	rm -f $(OBJS) $(TARGET)
