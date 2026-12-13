# A program that uses the library the way another project would: it adds this directory and
# links the target `lmis`, and sets neither a C++ standard nor warning flags of its own.
cmake_minimum_required(VERSION 3.20)
project(lmis-consumer LANGUAGES CXX)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../.. lmis)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE lmis)
