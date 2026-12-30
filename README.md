# AutoSPH

An SPH simulator built on top of the [AutoPas](https://github.com/AutoPas/AutoPas) library.

This project was developed for the Master's Thesis in Computational Science and Engineering titled **"Implementation of an Auto-Tuned SPH Simulator with AutoPas"**
by Iñigo Ruiz, advised by Manish Mishra at TUM. The thesis document is available [here](https://mediatum.ub.tum.de/1864913).

It is intended for 3D simulation of incompressible flows.
The `input` folder contains examples of initial configuration files.
Below are shown animations and screenshots of the output visualized with [ParaView](https://www.paraview.org/).

## Getting Started

### Prerequisites

- CMake >= 3.16
- C++17 compatible compiler
- MPI library (`find_package(MPI REQUIRED)`)
- Git (AutoPas and its bundled `yaml-cpp`, `spdlog`, `Eigen3`, and `googletest` dependencies are fetched automatically via `FetchContent`)
- [Doxygen](https://www.doxygen.nl/) (optional, for generating API documentation)
- `clang-format` 14 (optional, for formatting C++ files according to `.clang-format`)

### Building

```bash
mkdir -p build && cd build
cmake ..
cmake --build . -j
```

By default, AutoPas is fetched over HTTPS. To fetch via SSH instead, pass `-DGIT_SUBMODULES_SSH=ON` to CMake.
Unit tests are built by default; pass `-DBUILD_TESTING=OFF` to disable building them.

### Running Tests

After building, run the GoogleTest unit test suite with `ctest`:

```bash
ctest --test-dir build --output-on-failure
```

### Running

Pass the path to a YAML configuration file to the `sph-exec` executable:

```bash
./build/sph-exec input/dam_break.yaml
```

## Configuration Reference

Simulations are configured using YAML files with the following top-level sections (see `input/dam_break.yaml` and `input/sloshing.yaml` for full examples):

| Section | Key | Description |
| --- | --- | --- |
| `output` | `output_folder` | Root directory where session output folders are created. |
| `output` | `session_name` | Name prefix for the output folder and generated files. |
| `output` | `write_files` | Optional boolean (default `true`) controlling file output. |
| `simulation` | `box_min`, `box_max` | 3D `[x, y, z]` bounds of the simulation domain. |
| `simulation` | `time_step` | Integration time step size. |
| `simulation` | `total_time` | Total simulated physical time. |
| `simulation` | `write_frequency` | Physical time interval between output snapshots. |
| `simulation` | `skin_cutoff_ratio` | Ratio used to compute AutoPas Verlet skin thickness from the cutoff distance. |
| `simulation` | `rebuild_frequency` | AutoPas Verlet rebuild frequency (must be a multiple of 2). |
| `simulation` | `num_samples` | AutoPas tuning sample count per configuration (must be a multiple of 2). |
| `forces` | `gravity` | Constant 3D gravitational acceleration vector. |
| `forces` | `time_dependent` | Optional list of `{timestamp, force}` entries added to gravity after `timestamp`. |
| `particles` | `density` | Initial and reference fluid rest density. |
| `particles` | `particle_box_min`, `particle_box_max` | 3D bounds of the initial fluid particle block. |
| `particles` | `particle_num` | Number of particles `[nx, ny, nz]` along each axis. |
| `particles` | `smoothing_length` | Kernel smoothing length `h`. Cutoff is `2.5 * h`. |
| `particles` | `boundary_spacing` | Factor multiplying `smoothing_length` to offset boundary and ghost particles outside the walls. |
| `particles` | `boundary_pressure` | Multiplier applied to mirrored ghost particle pressures. |
| `particles` | `sound_speed` | Speed of sound used in the equation of state and artificial viscosity. |
| `particles` | `alpha`, `beta` | Linear and quadratic artificial viscosity coefficients. |
| `probes` | *(list)* | Optional list of 3D `[x, y, z]` positions for SPH-interpolated probe measurements. |

## Output Format

Each run writes its output into `<output_folder>/<session_name>/`:

- `<sessionName>.yaml`: copy of the input YAML configuration.
- `<sessionName>_Particles_<iter>.pvtu` and `data/<sessionName>_Particles_0_<iter>.vtu`: particle positions, velocities, forces, IDs, density, mass, and pressure for ParaView.
- `<sessionName>_Ranks_<iter>.pvtu` and `data/<sessionName>_Ranks_0_<iter>.vtu`: simulation domain bounding box (single rank-0 cell).
- `<sessionName>_probes.csv`: time series of SPH-interpolated velocity, acceleration (`f_*`), density, and pressure at each configured probe location.

## Input Presets

The `input/` directory contains:

- `dam_break.yaml`, `sloshing.yaml`: main benchmark configurations.
- `algorithm_selection/dam_break/`: resolution and smoothing-length sweep for AutoPas algorithm selection.
- `boundary_test/`: parameter sweep over boundary spacing and pressure multipliers.
- `param_study/h_dims/`: smoothing-length dimension study.
- `stability_analysis/`: stability study configurations.

## Documentation

Code comments follow the [AutoPas documentation style](https://github.com/AutoPas/AutoPas/blob/master/.github/CONTRIBUTING.md) (Javadoc-style Doxygen blocks with full sentences ending in a period and `JAVADOC_AUTOBRIEF` enabled).

To build the HTML and XML API documentation in `build/doc_doxygen/`, run:

```bash
doxygen
```

If Graphviz (`dot`) is installed, you can enable call/collaboration diagrams by setting `HAVE_DOT = YES` in `Doxyfile`.

## Benchmark cases

### Dam Break

![dambreak_benchmark](https://github.com/AutoPas/AutoSPH/blob/main/docs/animations/dam_break.gif?raw=true)

### Sloshing

![sloshing_benchmark](https://github.com/AutoPas/AutoSPH/blob/main/docs/animations/sloshing.gif?raw=true)


## ParaView Analysis

![dambreak_paraview](https://github.com/AutoPas/AutoSPH/blob/main/docs/paraview_screenshots/paraview_dambreak.png?raw=true)

![sloshing_paraview](https://github.com/AutoPas/AutoSPH/blob/main/docs/paraview_screenshots/paraview_sloshing.png?raw=true)


## Variable Number of Particles

### 1728 Particles

![dambreak_1728](https://github.com/AutoPas/AutoSPH/blob/main/docs/animations/db_h12n06.gif?raw=true)

### 32768 Particles

![dambreak_32768](https://github.com/AutoPas/AutoSPH/blob/main/docs/animations/db_h12n16.gif?raw=true)

