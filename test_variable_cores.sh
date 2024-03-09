#!/bin/bash

cores_to_test=(2 4 8 12 16 24)
# cores_to_test=(2)

# Iterate through the array
for n_cores in "${cores_to_test[@]}"
do
	export OMP_NUM_THREADS=$n_cores
    echo "Testing OMP with $OMP_NUM_THREADS threads"
	filename="test_omp_${n_cores}_cores.log"
	./test_script.sh ./build/src/life3d 3 1024 .4 100 10 > $filename
done

