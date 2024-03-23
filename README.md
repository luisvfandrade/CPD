# CPD

## How to run

1. cd into build
2. run cmake
```
cmake ../CMakeLists.txt -B .
```
3. run make
```
make
```
4. run executable
```
./src/life3d 1000 64 0.4 0
```
```
./src/life3d 3 1024 .4 100
```

seq time: 212.7s
openMP: 13.3s
speedup de 16

## Get avg execution time
1. cd into root
2. run this for the longest test
```
./test_script.sh ./build/src/life3d 3 1024 .4 100 10
```
3. 
```
./test_script.sh ./build/src/life3d 1000 64 0.4 0 10
```

# mpi 
```
mpirun -n 4 --use-hwthread-cpus ./build/src/life3d 1000 64 0.4 0 10
```