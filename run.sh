#!/bin/bash
# Shortcut script to build and run TWINFALL

echo "Building and running TWINFALL..."

# Create build directory if it doesn't exist
if [ ! -d "build" ]; then
    echo "Creating build directory..."
    mkdir build
fi

cd build || exit 1

# Configure with CMake (only if needed)
if [ ! -f "CMakeCache.txt" ]; then
    echo "Configuring with CMake..."
    cmake .. -DCMAKE_BUILD_TYPE=Debug
fi

# Incremental build (only compiles changed files)
echo "Building (incremental)..."
cmake --build .

if [ $? -eq 0 ]; then
    echo "Build successful! Running TWINFALL..."
    ./TWINFALL
else
    echo "Build failed!"
    exit 1
fi
