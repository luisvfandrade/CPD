#!/bin/bash

if [ "$#" -ne 6 ]; then
    echo "Expected: <exe_name> <a1> <a2> <a3> <a4> <a5> <number_of_runs>"
    exit 1
fi

# Capture CPU information
cpu_info=$(cat /proc/cpuinfo | grep "model name" | uniq | sed 's/model name\s*:\s*//')
cpu_speed=$(cat /proc/cpuinfo | grep "cpu MHz" | uniq | awk '{print $4}')
num_cores=$(cat /proc/cpuinfo | grep "cpu cores" | uniq | awk '{print $4}')
num_threads=$(cat /proc/cpuinfo | grep "processor" | wc -l)

echo "CPU Info:"
echo "Model Name: $cpu_info"
echo "CPU Speed: $cpu_speed MHz"
echo "Number of Cores: $num_cores"
echo "Number of Threads: $num_threads"

executable="$1"
n_runs="$6"

# Define the bash command you want to run
bash_command="$executable $2 $3 $4 $5"

total_time=0
for ((i = 0; i < n_runs; i++)); do
    # Run the bash command and capture output and error
    echo "====================Starting execution===================="
    command_output=$(eval "$bash_command" 2>&1)
    echo "$command_output"
    
    # Extract the error value from the output
    error=$(echo "$command_output" | grep -o '[0-9.]*s$' | sed 's/s$//')
    total_time=$(echo "$total_time + $error" | bc)
done

avg_time=$(echo "scale=4; $total_time / $n_runs" | bc)
echo "Avg time is $avg_time"