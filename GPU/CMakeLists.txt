cmake_minimum_required(VERSION 3.20)
project(rambo LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(NOT CMAKE_CUDA_ARCHITECTURES)
  set(CMAKE_CUDA_ARCHITECTURES 70)  # Volta and later
endif()

option(RAMBO_CUDA "Build the CUDA backend if a CUDA compiler is found" ON)
option(RAMBO_NATIVE "Optimize for the processor of this machine" OFF)

find_package(OpenMP REQUIRED COMPONENTS CXX)

add_library(rambo_cpu OBJECT src/cpu_backend.cpp)
target_link_libraries(rambo_cpu PUBLIC OpenMP::OpenMP_CXX)
target_compile_options(rambo_cpu PRIVATE -Wall -Wextra $<$<BOOL:${RAMBO_NATIVE}>:-march=native>)

add_executable(rambo src/main.cpp)
target_link_libraries(rambo PRIVATE rambo_cpu)

if(RAMBO_CUDA)
  include(CheckLanguage)
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    find_package(CUDAToolkit REQUIRED)
    target_sources(rambo PRIVATE src/cuda_backend.cu)
    target_link_libraries(rambo PRIVATE CUDA::curand)
    target_compile_definitions(rambo PRIVATE WITH_CUDA)
    target_compile_options(rambo PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Xptxas=-v>)  # registers of each kernel
  endif()
endif()

# The device code on the CPU, with the OpenMP system of Thrust (header only). It is a separate program because the
# classes of Thrust have the same names in both systems and cannot be linked together.
find_path(THRUST_INCLUDE_DIR thrust/version.h
          HINTS ${CUDAToolkit_INCLUDE_DIRS} ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES})
if(THRUST_INCLUDE_DIR)
  add_executable(rambo_thrust src/main.cpp src/thrust_backend.cpp)
  target_include_directories(rambo_thrust SYSTEM PRIVATE ${THRUST_INCLUDE_DIR})
  target_compile_definitions(rambo_thrust PRIVATE WITH_THRUST THRUST_DEVICE_SYSTEM=THRUST_DEVICE_SYSTEM_OMP)
  target_link_libraries(rambo_thrust PRIVATE rambo_cpu)
endif()

message(STATUS "CUDA compiler: ${CMAKE_CUDA_COMPILER}")
message(STATUS "Thrust headers: ${THRUST_INCLUDE_DIR}")

enable_testing()
add_executable(test_rambo tests/test_rambo.cpp)
target_include_directories(test_rambo PRIVATE src)
target_link_libraries(test_rambo PRIVATE OpenMP::OpenMP_CXX)
add_test(NAME rambo COMMAND test_rambo)
