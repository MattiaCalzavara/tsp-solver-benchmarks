# Travelling Salesman Problem solver and benchmarks

Operations Research 2 project by Filippo Battisti and Mattia Calzavara. The C solver includes nearest neighbor, GRASP, 2-opt, tabu search, variable neighborhood search, a genetic algorithm, and optional exact and hybrid methods. Mattia contributed to the Python benchmarking workflow, parameter tuning and evaluation.

## Solver and benchmarks

The default CMake build targets macOS and Linux and uses C23 and POSIX threads. The Python benchmark runner compares heuristic configurations on seeded instances. The optional exact and hybrid methods use external IBM ILOG CPLEX and [Concorde](https://www.math.uwaterloo.ca/tsp/concorde.html) libraries. The included convex-hull header retains the upstream copyright and license notices.

## Archived benchmark

The original comparison ran on 65 TSPLIB instances, using up to 100 seconds per method in the final evaluation. The archive contains [tour costs](benchmarks/tour-cost.csv), [runtimes](benchmarks/runtime.csv) and the [seven timeout cases](benchmarks/timeout-tour-cost.csv). A timed-out exact solver contributes its best observed tour. The tour-quality profile shows ratios to the best observed cost among the selected methods for each instance.

## Report and figures

[Full research report (PDF)](docs/assets/tsp-research-report.pdf) · [Project page](https://mattiacalzavara.github.io/tsp-solver-benchmarks/)

The report documents solver design, parameter tuning and the TSPLIB experiments. The chart above is a portfolio summary of archived tour costs. The individual figures below include the original runtime and cost profiles, tuning experiments and a280 tour plots.

<details>
<summary>Original figures (PDF)</summary>

- [a280 VNS tour cost over time](docs/assets/figures/a280-vns-cost.pdf)
- [a280 tour from VNS](docs/assets/figures/a280-vns-tour.pdf)
- [Α-GRASP 2-opt cost profile](docs/assets/figures/alpha_grasp_2opt_cost_profile.pdf)
- [Α-GRASP 2-opt iterations cost profile](docs/assets/figures/alpha_grasp_2opt_iter_cost_profile.pdf)
- [Α-GRASP 2-opt iterations time profile](docs/assets/figures/alpha_grasp_2opt_iter_time_profile.pdf)
- [Α-GRASP 2-opt time profile](docs/assets/figures/alpha_grasp_2opt_time_profile.pdf)
- [Α-GRASP cost profile](docs/assets/figures/alpha_grasp_cost_profile.pdf)
- [Α-GRASP time profile](docs/assets/figures/alpha_grasp_time_profile.pdf)
- [Benders tuning cost profile](docs/assets/figures/benders_tuning_cost_profile.pdf)
- [Extra milage cost profile](docs/assets/figures/extra_milage_cost_profile.pdf)
- [Extra milage time profile](docs/assets/figures/extra_milage_time_profile.pdf)
- [Filtered α 0.1 cost profile](docs/assets/figures/filtered_alpha_0.1_cost_profile.pdf)
- [Filtered α 0.1 time profile](docs/assets/figures/filtered_alpha_0.1_time_profile.pdf)
- [Genetic cost profile](docs/assets/figures/genetic_cost_profile.pdf)
- [Genetic time profile](docs/assets/figures/genetic_time_profile.pdf)
- [Heuristic comparison cost profile](docs/assets/figures/heuristic_comparison_cost_profile.pdf)
- [Heuristic comparison time profile](docs/assets/figures/heuristic_comparison_time_profile.pdf)
- [K-GRASP 2-opt cost profile](docs/assets/figures/k_grasp_2opt_cost_profile.pdf)
- [K-GRASP 2-opt iterations cost profile](docs/assets/figures/k_grasp_2opt_iter_cost_profile.pdf)
- [K-GRASP 2-opt iterations time profile](docs/assets/figures/k_grasp_2opt_iter_time_profile.pdf)
- [K-GRASP 2-opt time profile](docs/assets/figures/k_grasp_2opt_time_profile.pdf)
- [K-GRASP cost profile](docs/assets/figures/k_grasp_cost_profile.pdf)
- [K-GRASP time profile](docs/assets/figures/k_grasp_time_profile.pdf)
- [Matheuristic refinement comparison cost profile](docs/assets/figures/matheuristic_refinement_comparison_cost_profile.pdf)
- [Overall comparison cost profile on solved instances](docs/assets/figures/overall_comparison_cost_optimal_profile.pdf)
- [Overall comparison cost profile on timed-out instances](docs/assets/figures/overall_comparison_cost_timeout_profile.pdf)
- [Overall comparison time profile on solved instances](docs/assets/figures/overall_comparison_time_optimal_profile.pdf)
- [Overall comparison time profile on timed-out instances](docs/assets/figures/overall_comparison_time_timeout_profile.pdf)
- [Refinement tabu search tuning cost profile](docs/assets/figures/refinement_tabu_tuning_cost_profile.pdf)
- [Refinement VNS tuning cost profile](docs/assets/figures/refinement_vns_tuning_cost_profile.pdf)

</details>
