# Phase-space sampling on CPU and GPU

A RAMBO generator of massless $2\to n$ phase space in C++, with serial, OpenMP, Thrust and CUDA backends that share the code of
each event. The analysis is in [`gpu_phase_space.ipynb`](gpu_phase_space.ipynb): validation against exact results and an
independent numpy generator, unweighting efficiency for gluon scattering, hot spots, batches and memory layouts.

**The CUDA backend was compiled (nvcc 12.6) but never executed, because I had no GPU. There are no GPU timings here.** The device code
was tested on CPU threads with the OpenMP system of Thrust, where it gives the histograms of the serial program.

## Build and run

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build && ctest --test-dir build
    ./build/rambo --backend serial --n 4 --output n4       # n4_y.csv, n4_pt.csv; any wrong option prints the help
    ./build/rambo --backend openmp --threads 2
    ./build/rambo_thrust --backend thrust --threads 2      # built if the Thrust headers are found
    python3 scripts/run_scans.py build                     # tables in data/, except cuda_kernels.csv

It needs CMake 3.20, a C++17 compiler and OpenMP. The CUDA backend is added to `rambo` if a CUDA compiler is found. If the headers of
Thrust are not in a standard place, add `-DTHRUST_INCLUDE_DIR=...`. The registers in `cuda_kernels.csv` are those that nvcc prints during the build.

On a machine with a GPU:

    ./build/rambo --backend cuda                           # everything on the device
    ./build/rambo --backend cuda --offload momenta         # host-device copies, each with its timer
    nsys profile --stats=true ./build/rambo --backend cuda
    ncu --set full ./build/rambo --backend cuda --batches 1 --layout aos

| Folder | Content |
|---|---|
| `src/rambo.h`, `philox.h`, `indexing.h`, `kernels.h` | physics, random numbers, memory layouts and work per event, for host and device |
| `src/device_backend.h` | event loop on a device, with Thrust histograms |
| `src/cpu_backend.cpp`, `thrust_backend.cpp`, `cuda_backend.cu` | backends |
| `tests`, `scripts`, `data` | checks, scans and their output |

The exercises follow *Computing on GPUs* by E. Bothmann (MCnet Summer School 2026). The code is written from scratch.
