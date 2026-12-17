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
  variable, and an outstanding-task counter for load balancing; each worker
  transports one particle segment per task and enqueues its trackable
  children.

Energy conservation is checked for every run:
`E_initial = E_deposited + E_escaped + E_rest_mass`.

## Team split

| Half | Owner | Scope |
|------|-------|-------|
| 1 | This branch | RNG, detector, physics, transport kernel, sequential engine, static Pthreads engine, task-queue primitive, tests, docs, handoff spec |
| 2 | Teammate | Dynamic particle-level Pthreads engine, benchmark harness, performance analysis/plots, 3D shower viewer, performance report |

The exact interface contract, implementation recipe, and acceptance criteria
for half 2 are in [`docs/HANDOFF.md`](docs/HANDOFF.md).

## Repository layout

```
include/            public module headers
src/                implementation and execution drivers
tests/              unit, integration, equivalence, stress, and end-to-end tests
docs/               architecture, physics, parallel design, validation, report, handoff
.github/workflows/  Linux CI (release, debug, asan, tsan)
benchmark/          (half 2) benchmark harness, results, analysis script
visualization/      (half 2) 3D energy-deposition viewer
```

Implemented modules:

```
include/{rng,particle,detector,physics,transport,queue,config,sim,io,cli,timer,version}.h
src/{rng,particle,detector,physics,transport,queue,config,sim,io,cli,timer,
     sequential,static_parallel,dynamic_parallel,main}.c
```

Half 2 additionally adds `benchmark/*` and `visualization/shower_viewer.py`.

## Build

### CMake (recommended)

```sh
cmake --preset release
cmake --build --preset release
ctest --preset release
```

Other presets: `debug`, `asan` (AddressSanitizer + UndefinedBehaviorSanitizer)
and `tsan` (ThreadSanitizer). The sanitizer presets require a toolchain that
ships the sanitizer runtimes (Linux/CI); MSYS2 UCRT64 currently does not, so
use `debug` locally on Windows. See [`docs/validation.md`](docs/validation.md)
for the test inventory, assignment checklist mapping, sanitizer notes, and
CI details.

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
make tsan       # TSan build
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
./build/release/minicalo --events 1000 --energy 10 --out runs/lead_10gev
```

With no arguments the program runs 1000 electrons of 10 GeV into a lead
calorimeter of 32×32×64 voxels of 0.5 cm (seed 12345). The run summary is
printed to stdout; with `--out DIR` the directory is created and two files are
written:

- `summary.json` — configuration, physics parameters, energy budget,
  conservation error, statistics, timing, per-worker metrics, imbalance;
- `voxels.csv` — nonzero voxels as `i,j,k,x_cm,y_cm,z_cm,edep_gev`
  (coordinates are voxel centres; `--no-voxels` skips this file).

Common options (see `--help` for the full list):

| Option | Meaning |
|--------|---------|
| `--mode sequential\|static\|dynamic` | execution engine |
| `--threads P` | workers for parallel modes |
| `--events N`, `--seed S` | number of primaries, global RNG seed |
| `--energy E` | fixed primary energy in GeV |
| `--energy-min E --energy-max E` | log-uniform heterogeneous beam |
| `--grid nx,ny,nz`, `--voxel d` | detector segmentation and voxel size in cm |
| `--pos x,y,z`, `--dir ux,uy,uz` | primary entry point and direction |
| `--primary-type electron\|positron\|photon` | primary species |
| `--x0 cm`, `--density g/cm3`, `--x0-mass g/cm2` | material radiation length |
| `--ecut GeV`, `--photon-threshold GeV` | tracking thresholds |
| `--cb`, `--zmin`, `--zmax`, `--pair-rmin`, `--pair-rmax` | interaction / splitting parameters |
| `--theta0 rad`, `--sigma-max rad`, `--eref GeV` | angular spread parameters |

Examples:

```sh
# smaller lead shower with output files
./build/release/minicalo --events 50 --energy 2 --grid 16,16,32 --voxel 0.5 \
    --ecut 0.005 --photon-threshold 0.01 --seed 2024 --out runs/lead_2gev

# heterogeneous beam between 1 and 50 GeV (log-uniform per event)
./build/release/minicalo --events 100 --energy-min 1 --energy-max 50 --seed 7

# static event-level parallelism: same seed reproduces the sequential events
./build/release/minicalo --mode static --threads 4 --events 100 --energy 5 \
    --seed 12345 --out runs/static_4

# dynamic particle-level parallelism: one shared particle-task queue
./build/release/minicalo --mode dynamic --threads 4 --events 100 --energy 5 \
    --seed 12345 --out runs/dynamic_4
```

With a fixed seed, all three modes produce exactly the same
track and interaction counts; deposited energies agree
up to floating-point summation order. Static and dynamic runs record
per-worker busy times/track counts and the load imbalance
`max_busy / mean_busy`. The dynamic engine uses per-task timing around
`transport_segment`, so its busy time excludes queue waiting and
synchronisation.

## Documentation

- [`docs/architecture.md`](docs/architecture.md) — module boundaries, data
  flow, ownership, CLI/I/O.
- [`docs/physics_model.md`](docs/physics_model.md) — formulas, defaults,
  RNG design, thresholds, energy accounting.
- [`docs/parallel_design.md`](docs/parallel_design.md) — static engine,
  queue protocol, dynamic engine design, timing/metric definitions.
- [`docs/validation.md`](docs/validation.md) — test inventory, assignment
  validation checklist mapping, sanitizer and CI notes.
- [`docs/report.md`](docs/report.md) — report draft: physics, architecture,
  validation results, experimental protocol; performance study to be
  completed by half 2.
- [`docs/HANDOFF.md`](docs/HANDOFF.md) — exact half-2 specification, schemas,
  acceptance checklist, and pitfalls.

## Status

- [x] Project scaffold, CMake/CTest, Makefile, presets, `.gitignore`
- [x] Deterministic RNG streams
- [x] Detector grid and boundary navigation
- [x] Physics model (bremsstrahlung, pair production, angular spread)
- [x] Reusable transport kernel and energy accounting
- [x] Sequential engine and simulation context
- [x] Simulation CLI and output files (summary JSON, voxel CSV)
- [x] Static event-level Pthreads engine
- [x] Task queue (mutex/condition variable/outstanding counter)
- [x] Validation suite (end-to-end CLI tests, ASan/UBSan/TSan presets, GitHub Actions CI)
- [x] Documentation and half-2 handoff
- [x] Dynamic particle-level Pthreads engine (half 2)
- [ ] Benchmark harness, `benchmark/results.csv`, `analyze.py` (half 2)
- [ ] 3D shower viewer (half 2)
- [ ] Performance tables, plots, and final report (half 2)

## License

MIT — see [`LICENSE`](LICENSE).
