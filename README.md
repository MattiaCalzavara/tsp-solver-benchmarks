# Travelling Salesman Problem solver and benchmarks

Operations Research 2 project by Filippo Battisti and Mattia Calzavara. The C solver includes nearest neighbor, GRASP, 2-opt, tabu search, variable neighborhood search, a genetic algorithm, and optional exact and hybrid methods. Mattia contributed to the Python benchmarking workflow, parameter tuning and evaluation.

## Build and run

The default build targets macOS and Linux and requires CMake 3.21 or newer, a recent C23 compiler and POSIX threads.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/tsp -s 3 -c 100 -t 1 -l 2 -m kg 3 0.1 100 -o
python3 benchmarks/run.py --nodes 50 --seeds 3 --seconds 1
```

The first run uses a seeded, generated instance and prints the final tour cost. The benchmark runner applies three heuristic configurations to the same seeded instances and emits CSV. Use `./build/tsp -h` for CLI options or `-f` to supply a compatible TSPLIB instance.

### Optional exact and hybrid methods

With a licensed IBM ILOG CPLEX installation and a locally built Concorde library:

```sh
cmake -S . -B build-exact -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_EXACT_SOLVER=ON \
  -DCPLEX_ROOT_DIR=/path/to/cplex-studio \
  -DCONCORDE_INCLUDE_DIR=/path/to/concorde-headers \
  -DCONCORDE_LIBRARY=/path/to/concorde.a
cmake --build build-exact
```

For CPLEX layouts outside the module’s search paths, set `CPLEX_INCLUDE_DIR` and `CPLEX_LIBRARY` explicitly. [Concorde](https://www.math.uwaterloo.ca/tsp/concorde.html) and CPLEX are obtained separately. The included convex-hull header retains the upstream copyright and license notices.

## Archived benchmark

The original comparison ran on 65 TSPLIB instances, using up to 100 seconds per method in the final evaluation. The archive contains [tour costs](benchmarks/tour-cost.csv), [runtimes](benchmarks/runtime.csv) and the [seven timeout cases](benchmarks/timeout-tour-cost.csv). A timed-out exact solver contributes its best observed tour. The [project page](docs/index.html) shows ratios to the best observed cost among the selected methods for each instance.

## GitHub Pages

In **Settings → Pages**, choose **Deploy from a branch**, select `main` and `/docs`, then save.
