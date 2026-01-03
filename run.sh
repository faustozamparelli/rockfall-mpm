#!/bin/bash
# Shortcut script to build and run TWINFALL

echo "Building and running TWINFALL..."

# Note: Files should auto-save when you switch focus to terminal (if auto-save is enabled)
echo "Starting build process..."

# Clean and build
rm -rf build
mkdir build
cd build || exit 1

echo "Configuring with CMake..."
cmake .. -DCMAKE_BUILD_TYPE=Debug

echo "Building..."
cmake --build .

if [ $? -eq 0 ]; then
    echo "Build successful! Running TWINFALL..."
    ./TWINFALL
else
    echo "Build failed!"
    exit 1
fi
