#!/bin/sh
# Build NucleoPore. Run from the variantcaller directory.
set -e
cd "$(dirname "$0")"
mkdir -p bin
g++ -O2 -std=c++17 -pthread -o bin/nrp src/main.cpp src/load.cpp src/stats.cpp src/caller.cpp
