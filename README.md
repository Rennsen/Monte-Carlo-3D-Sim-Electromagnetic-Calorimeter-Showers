# MiniCalo — Parallel Monte Carlo Simulation of 3D Electromagnetic Calorimeter Showers

C11 + POSIX Threads implementation of the MiniCalo laboratory project
(ESI, 2CS SID, academic year 2026–2027).

The simulator transports high-energy electrons, positrons, and photons through a
segmented calorimeter, models bremsstrahlung and pair production stochastically,
and scores the deposited energy in a three-dimensional voxel grid. The project
compares three execution strategies:

- **sequential** — reference implementation, one event at a time;
- **static parallel** — primary events partitioned into contiguous blocks, one
  persistent Pthread worker per block, private detector maps;
- **dynamic parallel** — a shared particle-task queue with a mutex, a condition
  variable, and an outstanding-task counter for load balancing.

Energy conservation is checked for every run:
`E_initial = E_deposited + E_escaped + E_rest_mass`.

## Team split

| Half | Owner | Scope |
|------|-------|-------|
| 1 | This branch | RNG, detector, physics, transport kernel, sequential engine, static Pthreads engine, task-queue primitive, tests, documentation, handoff specification |
| 2 | Teammate | Dynamic particle-level Pthreads engine, benchmark harness, performance analysis/plots, 3D shower viewer, performance report |

The exact interface contract and acceptance criteria for half 2 are in
[`docs/HANDOFF.md`](docs/HANDOFF.md) (written at the end of half 1).

## Repository layout

```
include/            public module headers
src/                implementation and execution drivers
tests/              unit, integration, equivalence, and stress tests
benchmark/          benchmark harness, results, analysis scripts
visualization/      3D energy-deposition viewer
docs/               architecture, physics, validation, handoff, report
```

Planned modules:

```
include/{rng,particle,detector,physics,transport,queue,config,sim,io}.h
src/{rng,particle,detector,physics,transport,queue,config,sim,io,
     sequential,static_parallel,dynamic_parallel,main}.c
```

## Build

### CMake (recommended)

```sh
cmake --preset release
cmake --build --preset release
ctest --preset release
```

Other presets: `debug` and `asan` (AddressSanitizer + UndefinedBehaviorSanitizer).
The `asan` preset requires a toolchain that ships the sanitizer runtimes
(Linux/CI); MSYS2 UCRT64 currently does not, so use `debug` locally on Windows.

Without presets:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

### Make (POSIX)

```sh
make            # release build -> ./minicalo
make debug      # ASan/UBSan build
make clean
```

### Direct GCC (matches the lab report)

```sh
gcc -O3 -std=c11 -Wall -Wextra -D_POSIX_C_SOURCE=200809L \
    -pthread src/*.c -lm -o minicalo
```

### Windows

The project is POSIX-first. On Windows, build from an **MSYS2 UCRT64** shell
(GCC + pthreads + `clock_gettime` are provided by the toolchain):

```sh
pacman -S --needed mingw-w64-ucrt-x86_64-gcc cmake ninja
cmake --preset release
cmake --build --preset release
```

## Run

```sh
./build/release/minicalo        # scaffold: prints version
```

The full CLI (`--mode`, `--events`, `--threads`, `--grid`, `--energy`, ...) is
added with the sequential engine.

## Status

- [x] Project scaffold, CMake/CTest, Makefile, presets, `.gitignore`
- [x] Deterministic RNG streams
- [x] Detector grid and boundary navigation
- [x] Physics model (bremsstrahlung, pair production, angular spread)
- [x] Reusable transport kernel and energy accounting
- [x] Sequential engine and simulation context
- [ ] Simulation CLI and output files (summary JSON, voxel CSV/JSON)
- [ ] Static event-level Pthreads engine
- [ ] Task queue (mutex/condition variable/outstanding counter)
- [ ] Validation suite, sanitizers, CI
- [ ] Documentation and half-2 handoff

## License

MIT — see [`LICENSE`](LICENSE).
