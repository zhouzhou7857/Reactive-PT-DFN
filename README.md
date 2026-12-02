# Reactive PT-DFN

Reactive PT-DFN is a particle-tracking framework for simulating water flow, solute transport, and mineral-induced aperture evolution in discrete fracture networks. It accompanies the manuscript *A particle-tracking reactive transport framework for reaction-induced aperture evolution in discrete fracture networks*.

The repository contains the C++ solver, Python run tools, numerical tests, and a single DFN3 baseline example. All simulation outputs are generated locally.

## Install and build

Use Ubuntu Linux or Ubuntu under Windows Subsystem for Linux (WSL). Open a terminal in the downloaded or cloned repository containing `CMakeLists.txt` and `run.py`.

Install the C++17 build tools, scientific development libraries and Python.

```bash
sudo apt update
sudo apt install build-essential cmake libboost-dev libcgal-dev libgmp-dev libmpfr-dev libsuitesparse-dev python3
```

Build the solver and run the numerical tests.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

CMake creates `build/ptdfn`. The Python runner requires Python 3.8 or later and uses the bundled example response coefficients directly. PHREEQC installation is optional for users who want to develop their own chemical response inputs.

The build and example were tested on Ubuntu 26.04 with GCC 15.2, CMake 4.2, CGAL 6.1.1 and Boost 1.90.

## Run the baseline example

First check that the solver and example inputs work together. Then run the first 10,000 seconds of the baseline simulation.

```bash
python3 run.py check --output results/install_check
python3 run.py run --stop 10000 --reaction-only --output results/quickstart
```

The short reaction run should print `PASS: reaction, injection and geometry-update checks`. Its simulated time is 10,000 s. The planned injection duration and particle count are retained, giving an injection interval of 6 s.

View progress in another terminal in the repository directory.

```bash
python3 run.py status --output results/quickstart
```

The short run ends with `State: prefix_complete`. During computation, the solver writes details to `results/quickstart/reaction/run.log`.

To run the full baseline, including passive tracer tests on the initial and final geometries, use the following command. The full reaction uses 1,000,000 particles and 6,000,000 s of simulated time. Allow sufficient runtime and disk space.

```bash
python3 run.py run --output results/baseline
```

Choose a fresh `--output` directory for each run. Add `--reaction-only` to perform the reaction alone. A custom solver path can be supplied with `--binary`.

## Example files and outputs

The [baseline example](examples/baseline/README.md) explains the numerical parameters, geometry and chemistry inputs. Edit a copy of `examples/baseline/parameters.json` and select it with `--config` to explore different numerical settings.

| Output in the selected run directory | Contents |
| --- | --- |
| `metadata.json` | Parameters and effective response used in the simulation |
| `summary.json` | Completion status and reaction summary |
| `reaction/Output/mineral_volume_timeseries.csv` | Mineral volume through time (large CSVs may be compressed as `.gz`) |
| `reaction/Output/screen/t*.csv` | Fracture aperture, flow and mineral changes at recorded times |
| `reaction/validation.json` | Injection, chemical age and volume conservation checks |
| `tracers/t*/` | Arrival-time arrays, CDFs, PDFs and tracer statistics for full runs |

For optional plots of the results, install the packages in `requirements.txt` in a Python virtual environment.

```bash
sudo apt install python3-venv
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py plot --results results/quickstart
```

The plotting command saves `baseline.png` and `baseline.pdf` in the run's `figures/` directory. It can also plot the full baseline and its available tracer curves.

## Repository structure

| Path | Purpose |
| --- | --- |
| `src/` | C++ flow, transport, chemistry and fracture-network solver |
| `scripts/` and `run.py` | Prepare inputs, run the solver, monitor progress and plot results |
| `examples/baseline/` | One runnable DFN3 example with its required input files |
| `tests/` | C++ numerical validation tests |
| `CMakeLists.txt` | Build configuration |
| `requirements.txt` | Optional Python plotting dependencies |
| `LICENSE_STATUS.txt` | Project and third-party licensing information |

If a run fails, inspect its `reaction/run.log` and any generated validation report. For external development libraries installed in a custom location, supply their prefix to CMake using `-DCMAKE_PREFIX_PATH=/path/to/prefix`.
