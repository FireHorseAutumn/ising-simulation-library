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

The tests also check single-site energy changes, seeded determinism, graph validation, Potts state counts, and checkpoint continuation. Split checkpoint/resume CSV trajectories match uninterrupted runs exactly.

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

## Possible directions

The next steps are richer statistical analysis, classical vector-spin models, and one-way adapters from spin snapshots to electronic tight-binding calculations. Probabilistic inference and discrete optimization can reuse the same weighted-graph core.

A longer-term physics connection is to couple magnetic configurations to Bogoliubov-de Gennes models. That could connect spin order and fluctuations with the kernel-polynomial and unconventional-superconductivity research in [kpm-bdg](https://github.com/FireHorseAutumn/kpm-bdg) and [kpm-kubo](https://github.com/FireHorseAutumn/kpm-kubo). Those electronic and superconducting integrations are future work.
