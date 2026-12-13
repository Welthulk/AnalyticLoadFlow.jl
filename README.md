# AnalyticLoadFlow.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://soptim.github.io/AnalyticLoadFlow.jl/)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)
[![Julia](https://img.shields.io/badge/Julia-1.12+-9558B2.svg)](https://julialang.org/)
[![Registry](https://img.shields.io/badge/Julia-General%20Registry-success.svg)](https://github.com/JuliaRegistries/General)
[![GitHub release](https://img.shields.io/github/v/release/SOPTIM/AnalyticLoadFlow.jl)](https://github.com/SOPTIM/AnalyticLoadFlow.jl/releases)
[![GitHub stars](https://img.shields.io/github/stars/SOPTIM/AnalyticLoadFlow.jl?style=social)](https://github.com/SOPTIM/AnalyticLoadFlow.jl)

Julia package implementing the Analytic Power Series Load Flow:

- Sparse Y-Bus interface
- PQ, PV and Slack buses
- Transformers with ratio and phase shift (PST), regulated PST outer loop
- Padé evaluation
- Optional Newton-Raphson polish
- MATPOWER case import (PEGASE-sized networks)
- Open-source reference implementation

## Notebooks (run in the browser)

No installation required, the workshop notebooks run on Google Colab:

| Notebook | Open |
|---|---|
| **Verification**: the hand calculations of theory Section 7 (two-bus, four-bus) against the solver, digit by digit | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/SOPTIM/AnalyticLoadFlow.jl/blob/main/notebooks/workshop_verification.ipynb) |
| **Tour**: Y-bus data contract, series coefficients, Padé, germ variants, PV buses and Q limits, sparse path | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/SOPTIM/AnalyticLoadFlow.jl/blob/main/notebooks/workshop_tour.ipynb) |
| **Transformers and PST**: branch model, the two embeddings of theory Section 6.5 by hand, angle sweep, regulated PST | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/SOPTIM/AnalyticLoadFlow.jl/blob/main/notebooks/workshop_pst.ipynb) |
| **Large network**: PEGASE 2869 from a MATPOWER file, convention detection, timing, diagnostics | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/SOPTIM/AnalyticLoadFlow.jl/blob/main/notebooks/workshop_large_network.ipynb) |

See `notebooks/README.md`; the notebooks are generated from the Literate sources in `docs/lit/`.


## Project Status

AnalyticLoadFlow.jl is provided by SOPTIM AG as a compact reference implementation of an analytic power-series based AC load-flow approach.

The repository is intentionally kept small and mostly static. It is provided for study, reproducibility, and experimentation with the method. SOPTIM AG does not maintain AnalyticLoadFlow.jl as an industrial power-flow product, does not provide commercial support for it, and does not offer it as part of a commercial product or service.

The code is made available under the Apache-2.0 license. This does not imply any warranty, maintenance obligation, support commitment, or product roadmap by SOPTIM AG.

## Feature Matrix

| Feature | Status | Notes |
| --- | --- | --- |
| PQ buses / PQ load flow | Supported | APSLF PQ core |
| PV buses | Supported | outer-loop PV handling and direct PV kernel |
| Q-limit handling | Supported, limited | PV→PQ switching when `Qmin`/`Qmax` are violated |
| NR polish | Optional | rectangular Newton post-processing |
| Padé evaluation | Supported | used for series evaluation / analytical continuation |
| 400 V LV PQ-only example | Included | synthetic educational radial street-feeder case |
| Parametric tiled-grid scaling example | Included | synthetic one-voltage-level sparse Y-bus, configurable with `--buses=N`, includes timing output |
| Transformers, phase shifters (PST) | Supported | complex tap `ratio·e^{jφ}`, non-symmetric Y-bus, both embeddings of theory Section 6.5 |
| Regulated PST | Supported | outer loop on the angle to meet a branch active-power setpoint |
| MATPOWER case import | Included | `.m` reader with detection of angle unit/sign and ratio convention; PEGASE 2869 example |
| Transformer tap control / OLTC | Not included | no voltage-regulator logic |
| Industrial support/productization | Not included | reference implementation only |

## Changelog

See CHANGELOG.md for notable user-visible changes.

## What is included

- APSLF solver core
- Padé evaluation and stability indicator helpers
- Internal Newton polish where used by the solver core
- Self-contained Y-bus examples, a PST example and a PEGASE-sized MATPOWER example
- Colab notebooks
- Theory article in `docs/src/theorie-eng.md`

## What is not included

- Third-party network-framework integration
- CGMES or other network-model import (only the compact MATPOWER reader)
- Benchmark or rescue suites
- GUI, Web UI, or API service layer
- Industrial support promise

## Installation

From the Julia package registry:

```julia
using Pkg
Pkg.add("AnalyticLoadFlow")
using AnalyticLoadFlow
```

From a local checkout, run commands with `julia --project=.` from the repository root.

## Run the example

The easiest way to run the synthetic IEEE-118-sized integration case directly is:

```bash
julia --project=. examples/synthetic_118_ybus_demo.jl
```

The direct 400 V low-voltage street-feeder example is:

```bash
julia --project=. examples/lv_400v_streets_ybus_demo.jl
```

The LV 400 V example is a synthetic radial street-feeder case with one transformer/slack bus and PQ loads only. It is intended as a compact educational integration example, not as a real distribution-grid model.

The parametric tiled-grid scaling example can be run with a requested maximum bus count and timing samples:

```bash
julia --project=. examples/tiled_grid_scaling_demo.jl --buses=100 --samples=3
```

The tiled-grid scaling example is synthetic educational data. It is useful for observing scaling behavior and timing on generated sparse Y-bus networks. It is not a benchmark suite and not a real grid model.

The phase-shifting transformer example (angle sweep, both embeddings, regulated PST):

```bash
julia --project=. examples/pst_ybus_demo.jl --shift=10 --target=0.6
```

The large-network example downloads `case2869pegase.m` from the MATPOWER repository into `data/_downloaded/` (git-ignored) on first use and solves it with the sparse direct PV kernel in a fraction of a second:

```bash
julia --project=. examples/pegase_matpower_demo.jl
julia --project=. examples/pegase_matpower_demo.jl --case=case1354pegase --qlimits
```

The reusable minimal integration template remains available for multiple cases:

```bash
julia --project=. examples/minimal_ybus_demo.jl
julia --project=. examples/minimal_ybus_demo.jl --case=9 --inner=pq
julia --project=. examples/minimal_ybus_demo.jl --case=lv400 --inner=pq
julia --project=. examples/minimal_ybus_demo.jl --case=118 --inner=pq
julia --project=. examples/minimal_ybus_demo.jl --case=all --inner=pq
```

- `--case=9 --inner=pq` runs the small teaching case with outer-loop PV handling and shows limited Q-limit handling for PV buses via PV→PQ switching.
- `--case=lv400` runs the synthetic 400 V low-voltage radial street-feeder case; it is PQ-only and does not demonstrate Q-limit switching.
- `--case=118` runs the synthetic 118-bus-sized integration case; it is generated data, not the official IEEE 118 benchmark.
- `--case=all` runs the 9-bus, LV 400 V, and synthetic 118-bus cases.
- `--inner=pq` uses the outer-loop PV logic with PQ inner solves.

The console examples are thin entry points: reusable demo data and solver helpers live in `src/demo_cases.jl`, while presentation and argument parsing stay in `examples/`. The examples print summaries for users and intentionally return `nothing` from `main`. They provide the same NamedTuple data contract: `Y`, `bustype`, `Pspec`, `Qspec`, `Vm`, `Qmin`, `Qmax`, and `slack`.

The `tiled_grid_scaling_demo.jl` script is the direct entry point for synthetic tiled-grid timing runs. The `lv_400v_streets_ybus_demo.jl` and `synthetic_118_ybus_demo.jl` scripts are the shortest direct entry points for their generated examples. The `minimal_ybus_demo.jl` script remains the console integration template and supports the 9-bus, LV 400 V, synthetic 118-bus, and combined runs. The LV 400 V and 118-bus cases are synthetic generated data; the LV case is not a real grid model, and the 118-bus case is not the official IEEE 118 benchmark data. Tests validate the reusable helpers and solver path directly via `using AnalyticLoadFlow`; they do not include example scripts.

## Architecture

See `docs/src/architecture_overview.md` for the public interface, Y-bus data model, directory structure, solver flow, and feature scope.

## Basic usage

```julia
using AnalyticLoadFlow

spec = (
    Y = Y,
    bustype = bustype,
    Pspec = Pspec,
    Qspec = Qspec,
    Vm = Vm,
    Qmin = Qmin,
    Qmax = Qmax,
    slack = slack_bus,
)

res = solve_pf_apslf(
    spec;
    mode = :direct,
    order = 40,
    use_pade = true,
    nr_polish = true,
)
```


The germ, the order-0 state of the series, is chosen by the `germ` keyword (theory Section 6.5). The default `:deviation` keeps the flat germ and embeds the row sums of `Y` (line charging, bus shunts, transformer and PST terms) with the parameter `s`; `:noload` uses the linear no-load solution as germ. Both are exact, so pure APSLF is a load-flow solution without Newton polish; the legacy `:flat` germ on the full `Y` is not. The germ is not a Newton-style start value. If Newton polish is enabled, it starts from the APSLF solution.

## Theory

See `docs/src/theorie-eng.md` for the theory article.

## Citation

If AnalyticLoadFlow.jl contributes to your research or publications, please cite the repository:

Schmitz, U.
AnalyticLoadFlow.jl
https://github.com/SOPTIM/AnalyticLoadFlow.jl

## Development and maintenance

AnalyticLoadFlow.jl is developed and maintained by Udo Schmitz. Every change is reviewed, tested and released by the maintainer, who understands the code and is responsible for it.

AI coding tools are used as an aid during development. Substantial parts of the code were written with their assistance. No change enters a release without human review.

## License 

Source code license: Apache-2.0. Refer to `LICENSE` for the full license text.
