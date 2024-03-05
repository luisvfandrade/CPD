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