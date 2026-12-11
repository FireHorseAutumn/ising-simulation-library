# ising-simulation-library

An Ising model places binary spins on a graph. Geometry, coupling strengths, and external fields determine whether those spins order, frustrate, or undergo a phase transition.

This repository implements Monte Carlo sampling for that model on arbitrary weighted graphs. **OCaml runs the simulation. Haskell independently enumerates small systems and checks the results.**

## Implemented

- Arbitrary undirected graphs, including parallel edges
- Periodic square lattices through a convenience constructor
- Independent coupling `J_ij` on every bond and field `h_i` on every site
- Metropolis sweeps and Wolff cluster updates
- Energy and magnetization time series with autocorrelation-aware error estimates
- Deterministic checkpoints containing the graph, couplings, fields, spins, and random-generator state
- A shared text format for models and exact-oracle cases

The Hamiltonian is

```text
H = -sum_(i,j) J_ij s_i s_j - sum_i h_i s_i,    s_i in {-1,+1}
```

Wolff updates require zero fields and nonnegative couplings. Metropolis supports mixed-sign couplings and nonuniform fields.

## Correctness

The Haskell oracle independently enumerates the Boltzmann distribution on tiny systems. The current suite covers 14 model cases: periodic squares, weighted chains, a frustrated triangle, open graphs, parallel edges, stars, isolated sites, and zero-coupling graphs.

Exact thermodynamic moments are compared between the two languages. Deterministic Metropolis and compatible Wolff samples are then compared with those references using explicit statistical tolerances.

The tests also check single-spin energy changes, seeded determinism, graph validation, and checkpoint continuation. Split checkpoint/resume CSV trajectories match uninterrupted runs exactly.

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

## Possible directions

The next steps are general Potts models, richer statistical analysis, and one-way adapters from spin snapshots to electronic tight-binding calculations. Probabilistic inference and discrete optimization can reuse the same weighted-graph core.

A longer-term physics connection is to couple magnetic configurations to Bogoliubov-de Gennes models. That could connect spin order and fluctuations with the kernel-polynomial and unconventional-superconductivity research in [kpm-bdg](https://github.com/FireHorseAutumn/kpm-bdg) and [kpm-kubo](https://github.com/FireHorseAutumn/kpm-kubo). Those electronic and superconducting integrations are future work.
