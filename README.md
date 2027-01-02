# Amalthea.jl

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20359892.svg)](https://doi.org/10.5281/zenodo.20359892)
[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://vdiego28.github.io/Amalthea.jl/stable/)
[![CI](https://github.com/vdiego28/Amalthea.jl/actions/workflows/run_tests.yml/badge.svg)](https://github.com/vdiego28/Amalthea.jl/actions/workflows/run_tests.yml)

> [!IMPORTANT]
> **Amalthea.jl** is a performance-engineering fork of [Luna.jl](https://github.com/LupoLab/Luna.jl) that provides a native Rust backend (`amalthea`) for numerical kernels. Its retained Julia interfaces are intended to remain API-compatible with Luna.jl, with compatibility checked by Julia-oracle/native equivalence tests—not promised unconditionally as the hard fork evolves.

Amalthea.jl is a flexible platform for the simulation of nonlinear optical dynamics—both in waveguides (such as optical fibres) and free-space geometries—using the unidirectional pulse propagation equation (UPPE) and its approximate forms, such as the commonly used generalised nonlinear Schrödinger equation (GNLSE). Some of the key features of Amalthea.jl:

- A variety of propagation geometries treated in a unified way:
    - Single-mode (mode-averaged) propagation in waveguides
    - Multi-mode propagation in waveguides with arbitrary (including non-symmetric) mode-shapes, full polarisation resolution, and intermodal coupling for arbitrary nonlinear polarisation terms
    - Waveguides with arbitrarily varying material properties and cross-sections (e.g. tapered fibres)
    - Free-space propagation with radial symmetry
    - Full (3+1)-dimensional free-space propagation
- Both field-resolved and envelope propagation equations
- A range of linear and nonlinear optical effects:
    - Modal dispersion and loss in waveguides
    - Optical Kerr effect (third-order nonlinearity)
    - Raman scattering in molecular gases or glasses
    - Strong-field photoionisation and plasma dynamics for carrier-resolved fields
- A built-in interface for the running and processing of multi-dimensional [parameter scans](#running-parameter-scans) in serial or parallel
- A standard library of [plotting](#plotting-results) and [processing](#output-processing) functions, including calculation of spectrograms and beam properties
- **Rust-resident propagation backend** with LLVM auto-vectorized CPU kernels
  and an experimental, explicitly opt-in CUDA backend. The legacy
  `dispatch.rs` AVX/CUDA/Vulkan selector is detection-only and is not wired
  into propagation.

Amalthea.jl is designed to be extensible: adding e.g. a new type of waveguide or a new nonlinear effect is straightforward, even without editing the main source code.

Amalthea.jl was originally derived from a codebase developed for modelling ultrafast pulse propagation in gas-filled hollow capillary fibres and hollow-core photonic crystal fibres. It is also excellent for modelling propagation in solid-core fibres.

Amalthea.jl is written in the [Julia programming language](https://julialang.org/), chosen for its unique combination of readability, ease of use, and speed, and accelerated by [Rust](https://www.rust-lang.org/) for maximum performance. If you want to use Amalthea.jl but are new to Julia, see [the relevant section of this README](#new-to-julia).

There are two ways of using Amalthea.jl:
1. A very simple high-level interface for the most heavily optimised applications: propagation in gas-filled hollow capillary fibres and hollow-core photonic crystal fibres (consisting of the function [`prop_capillary`](#quickstart) and some helper functions to create input pulses); or propagation of simple GNLSE simulations (consisting of the function [`prop_gnlse`](#gnlse)).
2. A low-level interface which allows for full control and customisation of the simulation parameters, the use of custom waveguide modes and gas fills (including gas mixtures), and free-space propagation simulations.

For a short introduction on how to use the simple interface, see the [Quickstart](#quickstart) or [GNLSE](#gnlse) sections below. More information, including on the internals of Amalthea.jl, can be found in the [Documentation](https://vdiego28.github.io/Amalthea.jl/stable/).

Amalthea.jl v1.1.1 includes the separate `amalthea-native` 0.1.1 Python beta.
It provides CPU GNLSE and scalar/modal capillary simulations without a Julia
runtime, with NumPy results and optional HDF5 output. See the
[Python guide](docs/src/python_native.md) and [release downloads](https://github.com/vdiego28/Amalthea.jl/releases/tag/v1.1.1).

For a source checkout, see the [unreleased changes](CHANGELOG.md#unreleased)
and [standalone Python execution paths](docs/dev/native-port/PYTHON_SUPPORT_MATRIX.md#execution-paths).
Rebuild the Julia native library and standalone wheel separately when
testing changes to their respective Rust bindings.

## Relationship to Luna.jl

Amalthea.jl is an independent hard fork of [Luna.jl](https://github.com/LupoLab/Luna.jl), not a set of changes intended to land upstream. The Julia-level API, physics models, and much of the original interface layer come directly from that project; what Amalthea.jl adds is a from-scratch Rust numerical backend (`amalthea/`) that the compute-critical kernels are offloaded to, plus a resident native-Rust stepper that removes the per-step Julia↔Rust callback round-trip entirely (see [`docs/dev/native-port/ARCHITECTURE.md`](docs/dev/native-port/ARCHITECTURE.md)).

Compatibility is tested against the fork's retained Julia implementation,
which serves as the Luna-compatible numerical oracle. The hosted matrix runs
on Linux, macOS, and Windows with Julia LTS/current/pre-release and covers
mode-averaged, radial, modal, and free-space propagation on `RealGrid` and
`EnvGrid`, including single-step and full-solve Julia/native comparisons.
Amalthea does not continuously test against the tip of upstream Luna.jl, so
this is a tested compatibility intention rather than a claim that every
current or future Luna API behaves identically.

Two things worth being explicit about:

- **Why a hard fork and not a PR series.** Luna.jl is still maintained by the Lupo Lab, but it isn't set up to take in a change of this scope (a parallel native backend plus a new build/FFI toolchain) through its normal contribution path. Diverging as a fork was the practical way to pursue this direction without blocking on upstream review bandwidth for a change this large.
- **What stays intact.** The MIT license and copyright notice from the original authors (Chris Brahms and John Travers) are preserved in [`LICENSE`](LICENSE), as required by that license, and they're credited in [`CITATION.cff`](CITATION.cff) and the [Credits & Acknowledgements](#credits--acknowledgements) section below. If you're citing this software, please cite both the original Luna.jl work and this fork — see [Citing](#citing).

If you're deciding which one to use: Luna.jl is the actively-maintained, PR-accepting original; Amalthea.jl trades that contribution model for raw throughput on the numerical hot path. They're expected to diverge further over time rather than reconverge.

## The Rust Backend (`amalthea`)

The `amalthea` crate provides the high-performance numerical engine that powers the most compute-intensive parts of the simulation. Key features include:

- **Resident CPU propagation**: eligible simulations use the native CPU
  backend by default. LLVM performs target-appropriate auto-vectorization;
  the CUDA-resident backend is opt-in, with hardware-verified slices across
  mode-averaged, radial, modal, and free-space geometries. Supported grids,
  responses, and dispatch restrictions are listed in the
  [support matrix](docs/dev/native-port/NATIVE_SUPPORT_MATRIX.md#cross-cutting-notes).
  Standing GPU CI remains deferred. `dispatch.rs` detects hardware for its own tests but is not a
  propagation dispatcher, and there is no Vulkan implementation.
- **Parallelised transforms**: resident radial QDHT automatically uses Julia's
  configured BLAS provider for production-sized batches, with a Rayon fallback
  for small or deterministic work.
- **Raman solver**: the time-domain matrix-exponential recurrence has real
  AVX2 (`x86_64`) and NEON (Apple/Linux AArch64) kernels plus a scalar portable
  fallback; oscillator accumulation order is preserved.
- **Controlled concurrency**: standard Julia `TransModal` responses use
  scratch-isolated callback batching, while process-parallel scans default to
  one Julia/Rayon/FFTW thread per worker to avoid oversubscription.
- **Cross-platform**: builds and runs on Linux, macOS, and Windows, including
  Linux ARM64 and Apple Silicon. CUDA is optional; ordinary installations use
  the resident CPU backend and do not need an NVIDIA GPU or CUDA toolkit. The
  `Scans.jl`/`QueueExec` file-locking path also supports Windows through
  `LockFileEx`/`UnlockFileEx`, exercised by CI on every push
  (`windows-2025-vs2026` runner). See `docs/dev/BACKLOG.md`'s "Windows
  scan-lock validation" entry.

The Rust backend is called transparently via Julia's `ccall` interface; no Rust knowledge is needed to use Amalthea.jl.

## Performance and reproducible comparison

The public benchmark runs the same workload through Julia and the
resident native CPU backend in one Amalthea checkout. This keeps the
package version and dependencies fixed. Check the
[numerical comparisons](docs/dev/TEST_AUDIT_LOG.md#2027-01-02--final-workload-comparisons)
for the configurations tested and the [support matrix](docs/dev/native-port/NATIVE_SUPPORT_MATRIX.md)
for cases that use Julia.

In the 2026-08-10 helium benchmark, Julia finished slightly sooner
on the measured host.

| Version and host | Julia oracle | Native CPU | Julia/native ratio | Final-field relative error |
|---|---:|---:|---:|---:|
| `v1.0.3` (`65489dd`), Linux `x86_64`, AMD Zen 3 (`znver3`), Julia 1.12.6, one thread | 0.986 s | 1.113 s | 0.885× | 1.66e-9 |

These are medians of five warmed complete solves for a 125 μm × 3 m helium
capillary at 1 bar, 800 nm, 10 fs, and 120 μJ, with Kerr and PPT plasma on and
Raman and shot noise off. Run the comparison on your target machine
to measure how the two paths perform there.

```bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
AMALTHEA_BENCHMARK_TRIALS=5 \
julia --startup-file=no --project test/benchmark_julia_vs_native.jl
```

The script prints every sample and refuses to report a ratio unless the two
final fields agree within the repository's `1e-6` full-solve tier. The
[native-step dashboard](https://vdiego28.github.io/Amalthea.jl/) tracks
the performance of the native backend across commits.

For standalone Python, [paired local runs](docs/dev/native-port/PORT_LOG.md#2027-01-02--envelope-transforms-and-modal-timings--codex)
measured 13–16% shorter median solve times for two modal envelope
workloads compared with the earlier wheel rebuilt on the same host.
The saved arrays matched exactly. See the
[comparison procedure](docs/dev/native-port/TESTING.md#local-modal-comparisons)
for the inputs, controls and timing method.

The focused 2026-08-24 optimization audit on the same Linux Zen 3 host found
30–48% lower native fixed-step medians and 31–50% lower adaptive-solve medians
across five affected radial/rotational-Raman/shot-noise fixtures. Per-step
Julia-visible allocations fell from 16 KB–787 KB to 96 bytes. These are
pinned-core, ten-sample measurements of individual components. For
commands and guidance on interpreting the JSON reports, see
[`test/performance_audit/README.md`](test/performance_audit/README.md).

## Installation

Amalthea.jl requires Julia 1.10 or newer. It is not yet registered in Julia's
General registry, so install the latest tagged release directly from GitHub
(currently `v1.1.1`):

```julia
pkg> add https://github.com/vdiego28/Amalthea.jl#v1.1.1
```

Check the [Releases page](https://github.com/vdiego28/Amalthea.jl/releases)
and substitute a newer stable tag when available.

On Linux or macOS, the equivalent one-command installer provisions Julia via
Juliaup when needed and can be rerun to update Amalthea:

```bash
curl -fsSL https://raw.githubusercontent.com/vdiego28/Amalthea.jl/main/install.sh | bash
```

The normal installation is CPU-only and requires neither CUDA nor an NVIDIA
GPU. The installer downloads a checksum-verified native library when the
release contains one.

| Platform | Release binary |
|---|---|
| Linux `x86_64` | Yes |
| Linux ARM64/AArch64 | Yes |
| macOS Apple Silicon | Yes |
| Windows `x86_64` | Yes |
| Intel macOS, Windows ARM64, ARM32, musl Linux, other systems | Source build; not release-tested |

For a source build, install the current stable Rust toolchain using
[rustup](https://rustup.rs/). The code uses Rust 2024 let chains, which
require at least Rust 1.88. A git checkout and the `main` development
branch build from source even on platforms with a release binary.

```julia
using Pkg
Pkg.add(url="https://github.com/vdiego28/Amalthea.jl", rev="main")
```

To compile and enable the experimental CUDA backend, build in a fresh Julia
process and restart Julia afterward:

```julia
ENV["AMALTHEA_CUDA_BUILD"] = "required"
using Pkg
Pkg.build("Amalthea")
```

```julia
ENV["AMALTHEA_USE_RUST_CUDA_NATIVE"] = "1"
ENV["AMALTHEA_NATIVE_GPU"] = "on"
using Amalthea
```

See the complete [installation and configuration guide](docs/src/installation.md)
for Linux, macOS, Windows, ARM, source prerequisites, CPU/CUDA switching,
environment-variable syntax, updating, verification, and troubleshooting.

On Apple Silicon, leave `AMALTHEA_QDHT_BLAS=auto` so radial simulations use
Julia's configured provider (including Accelerate when Julia is configured for
it). Use process-parallel scans with the default `threads_per_worker=1`, then
run the 5–10 minute Apple diagnostic before tuning process/thread topology:

```bash
python3 test/performance_audit/run_apple_quick_test.py
```

It records the M-chip topology, Julia/Rust/FFTW/BLAS providers, 1/2/4-thread
results, modal and scan correctness, and a portable-versus-host-native thin-LTO
diagnostic. The normal portable library is restored even if the diagnostic
fails. Thin LTO is not enabled in production by this runner.

## Quickstart

Use `prop_capillary` to simulate a pulse in a gas-filled hollow capillary
fibre. This example uses a 3 m fibre with a 125 μm core radius and helium
at 1 bar. The input pulse has 120 μJ of energy and a duration of 10 fs
at 800 nm. The grid covers 150 nm to 4 μm and a time window of 1 ps.

For this helium example, the default model resolves the carrier and
uses PPT ionisation. Set `plasma=:ADK` to select ADK. To propagate
the complex envelope, set `envelope=true` and leave plasma off.
Both ionisation models require the carrier-resolved field.

```julia
using Amalthea

output = prop_capillary(125e-6, 3, :He, 1;
    λ0=800e-9, energy=120e-6, τfwhm=10e-15,
    λlims=(150e-9, 4e-6), trange=1e-12)

size(output["Eω"])  # (4097, 201)
```

Allow extra time on the first run for compilation, FFT planning and
caching the PPT rates. The result stays in memory. Each column of
`output["Eω"]` holds the complex spectrum at one of the 201 positions
in `output["z"]`, from 0 to 3 m. The solver chooses its internal steps
independently. For a carrier-resolved field the real FFT stores
`Nt ÷ 2 + 1` frequencies, where `Nt = length(output["grid"]["t"])`.

Input shot noise is on by default, so the plotted spectra can vary
between runs. To repeat the same realisation, load `Random` and pass
a fresh `rng=MersenneTwister(42)` to each identical call.

### Multi-mode propagation

The default `modes=:HE11` averages the nonlinear response over the
fundamental mode. For a spatially resolved calculation, use an integer
mode count. Here `modes=4` includes HE₁₁ through HE₁₄. The shorter
400 fs time window reduces the cost while keeping the same wavelength
limits.

```julia
output_multimode = prop_capillary(125e-6, 3, :He, 1;
    λ0=800e-9, modes=4, energy=120e-6, τfwhm=10e-15,
    trange=400e-15, λlims=(150e-9, 4e-6))

size(output_multimode["Eω"])  # (2049, 4, 201)
```

The dimensions are frequency, mode and saved position. Even `modes=1`
computes the spatially varying nonlinear polarisation and projects it
onto HE₁₁. This can give a different result from `modes=:HE11` when
photoionisation matters. See the [interface guide](https://vdiego28.github.io/Amalthea.jl/stable/interface.html)
for other mode choices.

### Plotting results

Install the optional `PyPlot` package once with `pkg> add PyPlot` in
your Julia environment. Load it in each plotting session to enable
Amalthea's plotting methods. Start with the evolution of the spectrum
and pulse along the fibre.

```julia
using PyPlot
Plotting.prop_2D(output)
```

![Spectrum and pulse along the capillary](assets/readme_modeAvgProp.png)

Compare the spectrum at the input, midpoint and output. The positions
are in metres.

```julia
Plotting.spec_1D(output, [0, 1.5, 3]; log10=true)
```

![Spectra at three positions](assets/readme_modeAvgSpec.png)

To see the ultraviolet pulse in time, select the 180–220 nm band.

```julia
Plotting.time_1D(output, [2, 2.5, 3];
    trange=(-10e-15, 30e-15), bandpass=(180e-9, 220e-9))
```

![Bandpass-filtered ultraviolet pulse](assets/readme_modeAvgTime.png)

For the four-mode result, `modes=:sum` adds the spectral energy
densities at the output. Omit it to inspect the modes separately.

```julia
Plotting.spec_1D(output_multimode; log10=true, modes=:sum)
```

![Output spectrum summed over four modes](assets/readme_multiModeSpec.png)

The [Plotting module](https://vdiego28.github.io/Amalthea.jl/stable/modules/Plotting.html)
also provides `Plotting.stats` and `Plotting.spectrogram`.

### Output processing
The `Processing` module contains many useful functions for more detailed processing and manual plotting, including:
- Spectral energy density on frequency or wavelength axis with optional spectral resolution setting (`Processing.getEω` and `Processing.getIω`)
- Time-domain fields and pulse envelopes with flexible frequency bandpass and linear (dispersive) propagation operators (`Processing.getEt`)
- Energy (`Processing.energy`) and peak power (`Processing.peakpower`) including after frequency bandpass
- FWHM widths in frequency (`Processing.fwhm_f`) and time (`Processing.fwhm_t`) as well as time-bandwidth product (`Processing.time_bandwidth`)
- g₁₂ coherence between multiple fields (`Processing.coherence`)

## GNLSE propagation

Use `prop_gnlse` to solve the generalised nonlinear Schrödinger
equation in an optical fibre. This supercontinuum example uses
parameters from Fig. 3 of Dudley et al., *Rev. Mod. Phys.* **78**,
1135 (2006).

```julia
using Amalthea

γ = 0.11
flength = 15e-2
βs = [0.0, 0.0, -1.1830e-26, 8.1038e-41, -9.5205e-56, 2.0737e-70,
      -5.3943e-85, 1.3486e-99, -2.5495e-114, 3.0524e-129, -1.7140e-144]
output = prop_gnlse(γ, flength, βs;
    λ0=835e-9, τfwhm=50e-15, power=10e3, pulseshape=:sech,
    λlims=(400e-9, 2400e-9), trange=12.5e-12)
```

With [PyPlot installed](#plotting-results), display the spectrum
against wavelength alongside the pulse in time.

```julia
using PyPlot
Plotting.prop_2D(output, :λ; dBmin=-40.0,
    λrange=(400e-9, 1300e-9), trange=(-1e-12, 5e-12))
```

![GNLSE propagation example](assets/readme_gnlse_scg.png)

## Examples

The [simple interface](examples/simple_interface/) and
[low-level interface](examples/low_level_interface/) directories contain
complete simulations. Start with a single script. Plotting examples use
`PyPlot`. The PPT comparison also requires `GSL`. Install the optional
packages in your Julia environment before running those examples.

To run the full collection from the project root, use
`julia --project examples/low_level_interface/run_all.jl`. Each example
runs in a fresh process with temporary data and output paths. The runner
draws any open figures before reporting success and lists failures at
the end. Set `MPLBACKEND=Agg` for headless plotting. Full simulations can
require substantial time, memory and disk space. Run an individual script
directly to keep its output files.

## The low-level interface

The low-level API lets you construct fields, transforms and operators
directly. The [automated examples](test/test_examples_smoke.jl) parse each
script and run ten shortened simulations through the solver. They cover
mode averages, modal projection, GNLSE, Raman, mixtures and step-index
fibres. Plot rendering and full-length trajectories are separate checks.
See the [testing guide](docs/dev/native-port/TESTING.md) and
[review register](docs/dev/TEST_AUDIT_LOG.md#review-register) for details.
If an example fails, [open an issue](https://github.com/vdiego28/Amalthea.jl/issues/new)
with the script, versions, settings and error.

## Running parameter scans
Amalthea.jl comes with a built-in interface which allows for the running of single- and multi-dimensional parameter scans with very little additional code. An example can be found in the [examples folder](examples/simple_interface/scan.jl) and more information is available in the [documentation](https://vdiego28.github.io/Amalthea.jl/stable/scans.html).

## New to Julia?
There are many resources to help you learn Julia. A good place to start is [Julia Academy](https://juliaacademy.com/) which has several courses for learning Julia depending on your current experience. There are additional resources linked from the [Julia website](https://julialang.org/learning/).

To edit and run Julia code, a very good option is the [Julia extension](https://www.julia-vscode.org/) for [Visual Studio Code](https://code.visualstudio.com/).

Julia fully supports [Unicode symbols in code](https://docs.julialang.org/en/v1/manual/variables/), including Greek letters. Amalthea.jl makes heavy use of this to name variables `ω` instead of `omega`, `π` instead of `pi`, etc. In any Julia console you can enter many Unicode characters using [a backslash and the tab key](https://docs.julialang.org/en/v1/manual/unicode-input/), for example `\omega<tab>` will result in `ω`, and `\ne<tab>` will result in `≠` (and the latter is equivalent to `!=`). For even faster entry of Greek letters specifically, you can use [this AutoHotkey script](https://github.com/q2apro/ahk_greekletters) or a number of other solutions.

## Getting help & contributing
If something does not work as expected, you have found a bug, or you simply want some advice, please [open a new issue](https://github.com/vdiego28/Amalthea.jl/issues/new) on this GitHub repository.

Amalthea.jl is being actively developed on this GitHub repository. To contribute a bugfix or a new feature, please create a pull request here. If you are new to GitHub, follow any one of the [many](https://github.com/firstcontributions/first-contributions) [useful](https://akrabat.com/the-beginners-guide-to-contributing-to-a-github-project/) [guides](https://codeburst.io/a-step-by-step-guide-to-making-your-first-github-contribution-5302260a2940) around to learn the (very simple!) GitHub workflow.

## Credits & Acknowledgements

**Amalthea.jl** is developed by Diego Andrés Valenzuela Berríos (Pontificia Universidad Católica de Chile).

This project is a fork of [Luna.jl](https://github.com/LupoLab/Luna.jl), originally developed by Chris Brahms ([@chrisbrahms](https://github.com/chrisbrahms)) and John Travers ([@jtravs](https://github.com/jtravs)) at the [Lupo Lab](https://lupo-lab.com/). We gratefully acknowledge their foundational work.

## Citing

For Amalthea.jl v1.1.1, please cite the archived release.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25250742.svg)](https://doi.org/10.5281/zenodo.25250742)

```bibtex
@software{valenzuela_berrios_2026_amalthea_1_1_1,
  author    = {Valenzuela Berríos, Diego Andrés and Brahms, Christian and Travers, John C.},
  title     = {Amalthea.jl},
  year      = {2026},
  version   = {1.1.1},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25250742},
  url       = {https://doi.org/10.5281/zenodo.25250742}
}
```

For a version-independent reference, use the Amalthea.jl concept DOI
[`10.5281/zenodo.20359892`](https://doi.org/10.5281/zenodo.20359892).

## References
1. Kolesik, M., Moloney, J.V., 2004. Nonlinear optical pulse propagation simulation: From Maxwell's to unidirectional equations. Physical Review E - Statistical, Nonlinear, and Soft Matter Physics 70. https://doi.org/10.1103/PhysRevE.70.036604
2. Dormand, J.R., Prince, P.J., 1986. Runge-Kutta triples. Computers & Mathematics with Applications 12, 1007–1017. https://doi.org/10.1016/0898-1221(86)90025-8
3. Dormand, J.R., Prince, P.J., 1980. A family of embedded Runge-Kutta formulae. Journal of Computational and Applied Mathematics 6, 19–26. https://doi.org/10.1016/0771-050X(80)90013-3
4. Hult, J., 2007. A Fourth-Order Runge–Kutta in the Interaction Picture Method for Simulating Supercontinuum Generation in Optical Fibers. Journal of Lightwave Technology 25, 3770–3775. https://doi.org/10.1109/JLT.2007.909373
5. Geissler, M., Tempea, G., Scrinzi, A., Schnürer, M., Krausz, F., Brabec, T., 1999. Light Propagation in Field-Ionizing Media: Extreme Nonlinear Optics. Physical Review Letters 83, 2930–2933. https://doi.org/10.1103/PhysRevLett.83.2930
6. Perelomov, A.M., Popov, V.S., Terent 'ev, M.V., 1966. Ionization of atoms in an alternating electric field. Soviet Physics JETP 23, 1393–1409.
7. Ammosov, M.V., Delone, N.B., Krainov, V.P., 1986. Tunnel Ionization Of Complex Atoms And Atomic Ions In Electromagnetic Field. Soviet Physics JETP 64, 1191–1194. https://doi.org/10.1117/12.938695
8. Börzsönyi, A., Heiner, Z., Kalashnikov, M.P., Kovács, A.P., Osvay, K., 2008. Dispersion measurement of inert gases and gas mixtures at 800 nm. Applied Optics 47, 4856. https://doi.org/10.1364/AO.47.004856
9. Ermolov, A., Mak, K.F., Frosz, M.H., Travers, J.C., Russell, P.S.J., 2015. Supercontinuum generation in the vacuum ultraviolet through dispersive-wave and soliton-plasma interaction in a noble-gas-filled hollow-core photonic crystal fiber. Physical Review A 92, 033821. https://doi.org/10.1103/PhysRevA.92.033821
10. Lehmeier, H.J., Leupacher, W., Penzkofer, A., 1985. Nonresonant third order hyperpolarizability of rare gases and N2 determined by third harmonic generation. Optics Communications 56, 67–72. https://doi.org/10.1016/0030-4018(85)90069-0
