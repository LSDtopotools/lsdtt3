# Benchmarking the LEM algorithms

This page explains how to benchmark the process solvers used by the landscape
evolution model on your own machine. It covers the **hillslope** solvers. A
**fluvial** suite may be added [later](#fluvial-algorithms).

These benchmarks compare lsdtt3's own solvers with each other. To compare flow
routing and surface metrics with RichDEM, TopoToolbox and Whitebox, see
[Running benchmarks on your own system](../what_is_lsdtt3/running_benchmarks.md).
The two suites are independent: this one is C++ only, downloads nothing, and
needs neither pixi nor Python (except for the optional [plots](#6-plot-the-results)). CTest does not run it.

!!! note "Results from builds up to v0.11.1"
    The explicit finite-volume scheme used to be called `cellular`, and reference names and the
    `*_c99_cfl0.9_time_s` column in the CSVs carry the old name. The arm names (`C99`, `C85`) have not
    changed. Keep those results in their own directory: do not continue or add to them with a newer build.

## What is measured

`lsdtt-perron-p7` measures how long each solver of the Roering nonlinear
hillslope law takes to reach a given **timestepping error**. Comparing times at
equal timestep would be meaningless, because the solvers choose steps for
different reasons.

| arm | solver | setting swept |
|---|---|---|
| `N_fixed` | Newton, backward Euler, fixed step | step, 31.25 yr to the whole interval |
| `N_adapt` | Newton, backward Euler, adaptive | `dz_target`, 0.01–1 m |
| `C99` | explicit finite-volume, Roering flux to 0.99 of S_c | CFL factor, 0.1–0.9 |
| `C85` | explicit finite-volume, production flux (soft above 0.85 of S_c) | CFL factor, 0.1–0.9 |
| `I_trbdf2` | Picard, TR-BDF2, error controlled | `error_tol`, 1e-4–1e-2 m (grids up to 100²) |

The **problems** use the analytical solutions in Appendix B of
[Perron (2011)](#references): `P1`, a strip five
rows wide (effectively 1-D), and `P2`, a 2-D disc. The **cases** are:

| case | start | forcing | interval |
|---|---|---|---|
| `T` | flat | uplift U | 250 kyr |
| `E` | steady state at U | uplift U | 250 kyr |
| `S` | steady state at U | uplift 2U | 25 kyr |

The reference for T and S is a Richardson extrapolation of two fine-step
explicit finite-volume runs. Case E is scored against the Newton steady state.

Every arm is single-threaded. [Thread scaling](#thread-scaling) is a separate
program.

### What it does not cover

- **Slopes close to S_c.** The steepest slope is about 0.77 S_c in case T and 0.89 S_c in case S.
- **Rivers.** The hillslopes run alone, with fixed edges. `hillslope_coupling_scheme`, and the choice of
  step that a coupled model would impose, are not tested.
- **Other solvers.** The Q-imp and modular implicit solvers are run only by the
  [related drivers](#related-verification-drivers).
- **Newton's tolerance.** Every Newton run is solved to 1e-11 m/yr. A looser tolerance takes fewer
  iterations, so Newton's times are upper bounds where that accuracy is not needed.
- **Newton's iterative linear solver.** It takes over above 40,000 unknowns (nonlinear transient
  steps). The largest problem here, P2 at 150², has 17,420, so every Newton run uses the direct solver.

## Laptop or server

| | `laptop` | `server` |
|---|---|---|
| grids | 25², 50² | 25², 50², 100², 150² |
| repeats | 3 | 5 |
| time budget | 20 min per invocation | none |
| thermal safeguards | on | off (the canary is still recorded) |
| reference CFL | 0.025 | 0.0125 |

(`P1` grids are 5 rows by *n* columns.) The default is `laptop` under WSL and
`server` elsewhere, so **pass `--profile` explicitly**. Laptop timings are
subject to thermal throttling and should not be quoted.

## Running on a server

### 1. Build

You need a C++17 compiler, the usual [build dependencies](building_from_source.md)
and **Eigen 3**. Without Eigen the Newton arms cannot run.

```sh
cd /path/to/lsdtt3
git status --short           # (before building) should be empty: results are labelled by commit
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLSDTT_EIGEN=ON -DBUILD_TESTING=ON \
    > /tmp/lsdtt3_configure.log || tail /tmp/lsdtt3_configure.log
grep "Eigen3 *:" /tmp/lsdtt3_configure.log              # must say ON
grep CMAKE_BUILD_TYPE build/CMakeCache.txt        # must be Release
cmake --build build -j 8 --target lsdtt-perron-p7 lsdtt-test-hillslope-newton \
    lsdtt-test-explicit-fv-hillslope-solver
```

Rebuild after every `git pull`; the benchmark cannot tell that a binary is stale.

### 2. Check

```sh
export RESULTS=/path/to/results/$(date +%Y%m%d)_$(git rev-parse --short HEAD)
mkdir -p "$RESULTS"
for t in hillslope-newton explicit-fv-hillslope-solver; do      # both must say exit 0
    ./build/tests/lsdtt-test-$t > "$RESULTS/test_$t.log"; echo "$t exit $?"
done
./build/tests/lsdtt-perron-p7 "$RESULTS/smoke" --profile server --smoke   # seconds
./build/tests/lsdtt-perron-p7 "$RESULTS/dry" --profile server --dry-run \
    | tee "$RESULTS/dry_run.log" | grep -E "^===|--- case|case total|predicted total"
```

The smoke run must end with `P7 driver finished`. The dry run times a few steps
on each grid, takes a few minutes, and predicts the cost of every case **on this
machine**. Use its figures, not the table
below, to set job limits.

### 3. Split the work into jobs

There are 8 jobs, one per problem and grid. Each runs cases E, T and S in turn
in one directory, so that they share the reference runs. These are measured times,
one core of an AMD EPYC 9654P, the default five repeats, one job at a time:

| job | problem, grid | measured |
|---|---|---|
| 0 | P1, 25² | 0.5 min |
| 1 | P2, 25² | 3 min |
| 2 | P1, 50² | 1.6 min |
| 3 | P2, 50² | 21 min |
| 4 | P1, 100² | 8 min |
| 5 | P2, 100² | 2 h 40 min |
| 6 | P1, 150² | 23 min |
| 7 | P2, 150² | **8 h 45 min** |
| | all, one after another | **12 h 25 min** |

The dry run on the same machine predicted 18 h in total. P2 at 150² scales steeply
(the explicit arms and references as about n⁴), so do not extrapolate the table to larger grids.

To shorten it, add `--repeats 3` (it does not shorten
the references). Or run jobs 0–5 only (up to 100²), about 3¼ h:
`for j in 0 1 2 3 4 5; do bash "$RESULTS/run_lem_benchmark.sh" $j; done`.
Do not pass `--grids`, `--problem` or `--case` to the script: they override the job's own.

The predictions are extrapolated from a few steps at steady state and
individual runs can be well off. On P2 150², three checks gave: Newton in case T, `dt` = 1 kyr,
predicted 30 s and took 68 s; the same in case E, 30 s and 1.5 s; explicit finite-volume in case T, CFL 0.9,
31 s and 12 s (laptop). Allow a margin of two on job limits.

Save this as `$RESULTS/run_lem_benchmark.sh`. It runs one job by number, or all
of them in order:

```bash
#!/bin/bash
# usage: run_lem_benchmark.sh <job 0-7 | all> [extra driver options]
set -u
: "${LSDTT3:?set LSDTT3 to the lsdtt3 checkout}"
: "${RESULTS:?set RESULTS to the output directory}"
which=${1:?job number or all}; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
jobs=()
for n in 25 50 100 150; do for p in P1 P2; do jobs+=("$p $n"); done; done
fail=0
run_one() {
    local p n c rc=0; read -r p n <<< "$1"; shift
    local out="$RESULTS/${p}_n${n}"
    if [ -e "$out" ]; then echo "SKIP $out already exists"; return 0; fi
    mkdir -p "$out"
    { date; hostname; lscpu; echo "affinity: $(taskset -cp $$)"
      git -C "$LSDTT3" rev-parse HEAD; git -C "$LSDTT3" status --short
      uptime; } > "$out/provenance.txt"
    # E first: its reference is the operator check that T and S reuse.
    for c in E T S; do
        "$LSDTT3/build/tests/lsdtt-perron-p7" "$out" --profile server \
            --problem "$p" --grids "$n" --case "$c" "$@" > "$out/run_$c.log" 2>&1 \
            || { rc=1; echo "$p n=$n case $c FAILED, see $out/run_$c.log"; }
    done
    echo "$rc" > "$out/exit_code"
    echo "$p n=$n exit $rc"
    [ "$rc" -eq 0 ] || fail=1
}
if [ "$which" = all ]; then
    for j in "${jobs[@]}"; do run_one "$j" "$@"; done
else
    run_one "${jobs[$which]}" "$@"
fi
exit $fail
```

!!! danger "One output directory per job, and a new one per build"
    The driver caches references in `<out_dir>/refs` and **appends** to its CSVs.
    Jobs sharing a directory can read each other's half-written references. A
    rerun into the same directory duplicates rows, and after a rebuild it would
    reuse references made by the old code. The script skips a directory that
    already exists, finished or not; delete a killed job's directory to run it again.

### 4a. Run from a shell

Pin to one physical core, inside `tmux` or `nohup` so that it survives logout:

```sh
export LSDTT3=/path/to/lsdtt3       # RESULTS as set in step 2
nproc; taskset -cp $$               # the CPUs you are allowed to use
CPU=2                               # choose one of them
nohup taskset -c $CPU bash "$RESULTS/run_lem_benchmark.sh" all > "$RESULTS/all.log" 2>&1 &
```

Jobs run smallest grid first. Use an otherwise idle machine: other
processes, including other benchmark jobs, share memory bandwidth, cache and
turbo headroom.
### 4b. Run under Slurm

Submit an array. `%1` runs one job at a time, so jobs do not compete.
Save as `$RESULTS/lem_benchmark.sbatch`:

```bash
#!/bin/bash
#SBATCH --job-name=lem-bench
#SBATCH --array=0-7%1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --mem=8G
#SBATCH --time=30:00:00
# Activate whatever environment you built in here (modules, conda).
srun --cpu-bind=cores bash "$RESULTS/run_lem_benchmark.sh" "$SLURM_ARRAY_TASK_ID"
```

```sh
export LSDTT3=/path/to/lsdtt3       # RESULTS as set in step 2
cd "$RESULTS" && sbatch --export=ALL,LSDTT3,RESULTS lem_benchmark.sbatch
```

Set `--time` from your dry run. The 8 GB request has not been measured at 150². If
your site caps jobs below the job 7 prediction, use `--repeats 3`, or `--budget-min`,
which skips work that does not fit and marks it `skipped_budget`. The budget
applies to each of a job's three cases separately. Skipped work does **not** give a failing exit code; step 5 looks for it.
Keep all
jobs on the same node type (`--constraint` or `--nodelist`), or times are not
comparable.

### 5. Check the results

```sh
cd "$RESULTS"
grep -L '^0$' */exit_code                   # failed jobs: should print nothing
ls -d P?_n* | wc -l; ls P?_n*/exit_code | wc -l   # both should be 8
cut -d, -f10 P?_n*/p7_runs__*.csv | sort | uniq -c   # run status counts
grep -h "WARNING\|FAIL\|skipped_budget" P?_n*/run_*.log
grep -h "canary baseline" P?_n*/run_*.log          # compare between invocations

# one table per kind
for k in runs references matched step_limits; do
    awk 'FNR==1 && NR!=1 {next} {print}' P?_n*/p7_${k}__*.csv > all_$k.csv
done
```

With nothing skipped there are 2790 rows of status `completed`. Statuses other than `completed` are `failed`, `invalid_supercritical` (a slope
above S_c, not scored) and `skipped_budget`.

### 6. Plot the results

The plot script is `examples/perron_p7.py` in
[lsdviztools3](https://github.com/LSDtopotools/lsdviztools3). It needs only NumPy,
pandas and matplotlib, so it runs on the server or on a copy of the results elsewhere:

```sh
python /path/to/lsdviztools3/examples/perron_p7.py --results "$RESULTS" --out "$RESULTS/plots"
```

It finds the result files in every job's directory, and can be run while the
benchmark is still going: it plots the cases that have data and ignores a
half-written last line. Do not run it on the benchmark's own core.

| figure | shows |
|---|---|
| `pareto_T`, `pareto_S` | wall time against error for each arm, by problem and grid |
| `time_to_band_T`, `time_to_band_S` | time to reach each error band against grid size; hollow markers are upper bounds |
| `case_E_cost` | wall time of every setting in case E |
| `step_limits` | explicit finite-volume substep against slope ratio, with the CFL formula |
| `newton_effort_T`, `newton_effort_S` | Newton iterations per step, and rejected adaptive steps |

Directories with `smoke`, `dry` or `superseded` in their name, below `--results`, are ignored.
If it stops with `duplicate ... rows`, two runs of the same benchmark are under
`--results`: plot them separately. It also prints run statuses, the cases
present, the canary range between files and the spread between repeats. In the
Pareto plots, a note in a panel gives the difference between `C85` and the
Roering law where that exceeds its timestep error.

## Reading the results

| file | contents |
|---|---|
| `p7_runs__*.csv` | one row per timed run: error, time, steps, iterations |
| `p7_matched__*.csv` | time for each arm to reach each error band, and Newton's observed order |
| `p7_references__*.csv` | operator agreement, reference self-consistency, distance from steady state |
| `p7_step_limits__*.csv` | the explicit finite-volume stable step as the slope ratio evolves (T and S) |
| `p7_manifest.txt` | CPU, compiler, settings, canary baseline |

- **`flag` in the matched table.** `interpolated` is a time between two tested
  settings. `at_cheapest` is an upper bound: the cheapest setting already meets
  the band. `unreachable` means no *tested* setting meets it.
- **Compare arms within one case of one job.** Arms are interleaved there. Across cases or jobs, first
  compare the canary baselines (a fixed kernel timed at the start of each invocation).
- **Look at the repeats.** The matched table uses medians. Check the spread of
  `elapsed_s` in the runs table before interpreting a small ratio.
- **Compare like with like.** The order of the arms depends on the problem, the case and the
  error band. Quote all three with any ratio, and do not extrapolate
  to grids that were not run.
- **Read `at_cheapest` carefully.** The explicit arms' step is set by stability, so their cheapest
  setting often beats the error band, and its time is an upper bound. The ratio of Newton's
  time to it is then a lower bound. Nor can those arms be made cheaper by accepting
  more error, whereas Newton can take longer steps: the Pareto plots show both.
- **Use the runs table for case E.** Newton is scored there against its own
  steady state, so its error is zero or near zero by construction. Zero-error
  points cannot be interpolated and are dropped from the matched table. The
  independent check is the operator row (`newton_steady`) in the references.
- **`C85` is scored against its own flux law.** `constitutive_deviation_rms_m` gives its
  difference from the Roering reference (the Newton steady state in case E).
  That difference can be large where slopes exceed 0.85 of S_c, so do not read
  a small `C85` error as agreement with the Roering law.

## Thread scaling

The Newton and TR-BDF2 solves are serial; the explicit finite-volume solver is threaded.
Measure its scaling on a whole node, with the cores you intend to use:

```sh
cmake --build build -j 8 --target explicit-fv-hillslope-grid-scaling
export OMP_PROC_BIND=close OMP_PLACES=cores
taskset -c 0-7 ./build/tests/explicit-fv-hillslope-grid-scaling explicit_fv 9 0 8 \
    > "$RESULTS/explicit_fv_threads.csv"
```

The arguments are mode, repeats, grid (0 runs 250², 500² and 1000²) and maximum threads.
Check that CPUs 0–7 are distinct physical cores (`lscpu -e`), and run
[the machine's ceiling test](../what_is_lsdtt3/running_benchmarks.md#measure-the-machines-ceiling-first)
first. It uses a different surface and parameters from the main benchmark, so
do not combine the two sets of times.

## Related verification drivers

These use the same Perron fixtures and check accuracy and robustness rather than
speed. Unlike the benchmark above, they also run the Q-imp solver of
[Perron (2011)](#references) and the modular implicit solver of
[Ren et al. (2026)](#references), hence `perron-ren` in their names. They are not needed for the benchmark above.

| target (in `build/tests/`) | measures | arguments |
|---|---|---|
| `lsdtt-perron-ren-p1-p2` | equilibrium against the analytical solutions | `<out_dir> [p1\|p2\|all]` |
| `lsdtt-perron-ren-p3` | equilibrium timestep independence | `<out.csv>` |
| `lsdtt-perron-ren-p4` | transient timestep convergence | `<out.csv> [full-p2]` (`full-p2` takes hours) |
| `lsdtt-perron-ren-p5` | stability and robustness envelope | `<out.csv>` |
| `lsdtt-perron-ren-p6` | spatial refinement and anisotropy | `<out.csv>` |

## Fluvial algorithms

There is no fluvial benchmark suite yet. When one is written it belongs on this
page.

## References

- Perron, J. T. (2011). Numerical methods for nonlinear hillslope transport laws.
  *Journal of Geophysical Research*, 116, F02021.
  [doi:10.1029/2010JF001801](https://doi.org/10.1029/2010JF001801). Source of the
  benchmark problems and analytical solutions, and of the Q-imp solver.
- Ren, Y., Zhang, Y., Yuan, X., Pan, B., Zhang, Q., & Geng, H. (2026). A modular
  implicit numerical method for hillslope sediment transport laws. *Journal of
  Geophysical Research: Earth Surface*, 131, e2025JF008675.
  [doi:10.1029/2025JF008675](https://doi.org/10.1029/2025JF008675). Also uses the
  Perron test. Its solver is run only by the related verification drivers, not by
  `lsdtt-perron-p7`.
