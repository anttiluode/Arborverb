#!/usr/bin/env bash
# Build and run the core tests with nothing but a C++17 compiler.
set -e
cd "$(dirname "$0")"
g++ -O2 -std=c++17 -I../Core core_test.cpp ../Core/*.cpp -o core_test
./core_test
echo
echo "--- benchmark (optional, slower) ---"
g++ -O2 -std=c++17 -I../Core benchmark.cpp ../Core/*.cpp -o benchmark
./benchmark
