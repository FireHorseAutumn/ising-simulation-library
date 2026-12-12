# ising-simulation-library

An Ising model places binary spins on a graph. Geometry, coupling strengths, and external fields determine whether those spins order, frustrate, or undergo a phase transition.

This repository implements Monte Carlo sampling for Ising and general `q`-state Potts models on arbitrary weighted graphs. **OCaml runs the simulations. Haskell independently enumerates small systems and checks the results.**

## Implemented

- Arbitrary undirected graphs, including parallel edges
- Periodic square lattices through a convenience constructor
- Ising models with independent coupling `J_ij` on every bond and field `h_i` on every site
- General `q`-state Potts models with independent couplings and per-site, per-state fields
- Ising Metropolis sweeps and Wolff cluster updates
- Potts Metropolis and heat-bath sweeps and Swendsen–Wang cluster updates
- Energy, magnetization, and Potts state-population time series with autocorrelation-aware error estimates
- Automatic blocking, thermalization drift checks, replica `Rhat`, and effective sample sizes
- Replica jackknife uncertainties, Binder-cumulant crossings, and finite-size scaling fits
- Canonical histogram reweighting with overlap effective sample sizes and replica jackknife uncertainties
- Deterministic checkpoints containing the model, spins, and random-generator state
- Shared text formats for Ising and Potts models and exact-oracle cases

The Hamiltonian is

```text
H = -sum_(i,j) J_ij s_i s_j - sum_i h_i s_i,    s_i in {-1,+1}
```

Wolff updates require zero fields and nonnegative couplings. Metropolis supports mixed-sign couplings and nonuniform fields.

## Correctness

The Haskell oracles independently enumerate the Boltzmann distribution on tiny systems: `2^N` Ising configurations and `q^N` Potts configurations. The suite covers 14 Ising cases and five Potts cases, including `q = 3` and `q = 4`, periodic squares, weighted chains, a frustrated triangle, open graphs, parallel edges, stars, isolated sites, nonuniform fields, and zero-coupling graphs.

Exact thermodynamic moments are compared between the two languages. Deterministic Metropolis, heat-bath, Wolff, and Swendsen–Wang samples are compared with those references using explicit statistical tolerances where each algorithm applies.

The tests also check single-site energy changes, seeded determinism, graph validation, Potts state counts, and checkpoint continuation. Split checkpoint/resume CSV trajectories match uninterrupted runs exactly. Statistical tests cover blocking, drift detection, replica diagnostics, jackknife estimates, crossing interpolation and error propagation, and known scaling exponents. Histogram reweighting is checked against independent exact enumeration of all 16 two-by-two Ising configurations and against deterministic Metropolis replicas at a nearby temperature.

## Build and test

Requires OCaml 5, Dune, and GHC with `runghc`.

```bash
dune build @all
dune runtest
```

## Run a square lattice

```bash
dune exec -- bin/ising_cli.exe \
  --algorithm metropolis \
  --width 16 --height 16 \
  --temperature 2.269 \
  --thermalization 1000 \
  --sweeps 5000 \
  --output _build/run.csv \
  --checkpoint _build/run.chk
```

A Metropolis sweep is `N` single-spin attempts. A Wolff update is one independent cluster.

## Run an arbitrary graph

Create a model file:

```text
sites 4
temperature 1.1
edge 0 1 0.4
edge 1 2 0.8
edge 2 3 1.2
edge 3 0 0.65
```

Then pass it to the executable:

```bash
dune exec -- bin/ising_cli.exe \
  --graph cases/open_square_weighted.model \
  --algorithm wolff \
  --thermalization 1000 \
  --sweeps 5000
```

Use `field 0.1` for a uniform field or `field 2 -0.2` to override one site. An explicit `--temperature` overrides the file value.

Resume a checkpoint with:

```bash
dune exec -- bin/ising_cli.exe \
  --algorithm wolff \
  --resume _build/run.chk \
  --temperature 1.1 \
  --thermalization 0 \
  --sweeps 5000
```

## Run a Potts model

The Potts Hamiltonian is

```text
H = -sum_(i,j) J_ij delta(s_i,s_j) - sum_i h_(i,s_i),    s_i in {0,...,q-1}
```

Each site has one field value per state. The reported Potts magnetization is `(q * n_max - N) / (N * (q - 1))`, where `n_max` is the largest state population; the CSV also includes every state fraction.

```bash
dune exec -- bin/potts_cli.exe \
  --q 3 --width 16 --height 16 \
  --algorithm heat-bath \
  --temperature 1.0 \
  --thermalization 1000 \
  --sweeps 5000 \
  --output _build/potts.csv \
  --checkpoint _build/potts.chk
```

A local sweep is `N` single-site updates. A Swendsen–Wang step rebuilds and recolors all clusters once. Swendsen–Wang requires zero fields and nonnegative couplings; Metropolis and heat bath support mixed-sign couplings and general fields.

A Potts model file starts with `potts Q`. A two-argument `field STATE VALUE` directive sets a uniform field for one state; `field SITE STATE VALUE` overrides one site and state:

```text
potts 3
sites 4
temperature 1.1
field 0 0.15
field 2 1 -0.25
edge 0 1 0.4
edge 1 2 -0.3
edge 2 3 0.8
```

Run it with `dune exec -- bin/potts_cli.exe --graph potts_cases/weighted_chain_fields.model --algorithm heat-bath`. Resume a Potts checkpoint with `--resume`, the selected `--algorithm`, and an explicit `--temperature`.

## Run the critical-analysis workflow

The zero-field square-Ising workflow runs independent Wolff replicas at several sizes and temperatures, rejects groups that fail its convergence gates, and writes a complete result directory:

```bash
dune exec -- bin/critical_analysis.exe \
  --sizes 8,16,32 \
  --replicas 4 \
  --thermalization 4000 \
  --sweeps 20000 \
  --output-dir results/ising_critical \
  --code-version "$(git rev-parse HEAD)"
```

The output directory must be empty. It receives `experiment.json`, `replicas.csv`, `observables.csv`, `reweighting.csv`, `binder_crossings.csv`, `scaling.csv`, `summary.txt`, and one final checkpoint per replica under `checkpoints/`.

Groups require finite thermalization drift z-scores of at most 3, replica `Rhat <= 1.05`, effective sample sizes of at least 200, and at least 16 automatic blocks. Rejected groups remain in the CSVs with explicit reasons and are excluded from crossings and scaling fits. Observable uncertainties use delete-one-replica jackknives; crossing errors propagate the Binder uncertainties through the interpolated crossing.

The susceptibility is `N * <m^2> / T`, heat capacity is `N * Var(energy_per_spin) / T^2`, and the Binder cumulant is `1 - <m^4> / (3 * <m^2>^2)`. Scaling fits use the exact critical temperature `2.269185314213022`.

## Histogram reweighting

By default, the critical-analysis driver adds four intermediate target temperatures between each adjacent pair of simulated temperatures. Set `--reweighting-points N` to change that count; zero restricts the output to the simulated temperatures.

For each lattice size and target temperature, the driver uses the nearest accepted source group. Samples drawn at source temperature `T0` receive canonical weights at target temperature `T`:

```text
w_i proportional to b_i * exp((1/T0 - 1/T) * E_i)
```

`E_i` is total energy. Raw time-series samples have base weight `b_i = 1`; the library also accepts explicit base weights for exact or previously tabulated histograms. The calculation subtracts the maximum logarithmic weight before exponentiation. Reweighted observables use the same delete-one-replica jackknife as direct estimates.

`reweighting.csv` records both temperatures and the overlap effective sample size `(sum_i w_i)^2 / sum_i(w_i^2)`, pooled across replicas. Rows below the configured `--minimum-ess` remain visible with `overlap_reliable=false`; they should not be treated as well-supported estimates, and the jackknife does not repair poor histogram overlap. Endpoint rows use uniform weights and reproduce the direct observables.

## Possible directions

The next steps are parallel tempering, classical vector-spin models, and one-way adapters from spin snapshots to electronic tight-binding calculations. Probabilistic inference and discrete optimization can reuse the same weighted-graph core.

A longer-term physics connection is to couple magnetic configurations to Bogoliubov-de Gennes models. That could connect spin order and fluctuations with the kernel-polynomial and unconventional-superconductivity research in [kpm-bdg](https://github.com/FireHorseAutumn/kpm-bdg) and [kpm-kubo](https://github.com/FireHorseAutumn/kpm-kubo). Those electronic and superconducting integrations are future work.
