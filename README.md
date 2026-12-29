# Particle Radical Diffusion Simulator (v2)

High-performance **3D Monte Carlo reaction-diffusion simulator** and **interactive Web UI** for modeling oligomeric radical diffusion and propagation inside multi-layer concentric polymer latex particles.

---

## Key Highlights

- **380× Faster Multi-Threaded Julia Engine ([`code/fastSim.jl`](code/fastSim.jl))**  
  Built on stack-allocated immutable 3D geometry (`Vec3`), exact multi-layer ray-sphere intersection, and `Threads.@threads` parallelization across CPU cores (~45 ms for 1,000 radicals × 1,000 steps across 10 concentric shells).
- **Zero-Package-Install Local Web Server ([`ui/server.jl`](ui/server.jl))**  
  Uses only Julia's built-in standard libraries (`LinearAlgebra`, `Random`, `Statistics`, `Sockets`, `DelimitedFiles`, `Dates`, `Printf`) — runs out of the box on Julia 1.8+ with sub-second JIT warmup.
- **Interactive Multi-Layer Particle & Radical Configuration UI ([`ui/index.html`](ui/index.html))**
  - **Preset Configuration Manager:** View active configuration specs, switch between 6 built-in scientific presets, or type a name to save, update (`↻`), and manage custom configurations directly inside the UI.
  - **Arbitrary Concentric Layers:** Add, split (`÷`), delete (`×`), or auto-generate `N` shells (Equal Volume or Equal Thickness) with independent per-layer **outer radius (`nm`)**, **$T_g$ (`°C`)**, **$w_{p,\text{init}}$**, and **$w_{p,\text{end}}$**.
  - **Kinetics & Radical Controls:** Reaction temperature $T_{\text{rxn}}$, piecewise-linear $w_p(t)$ window, Per-Layer Local $w_p$ vs. Global Outer-Layer $w_p$ propagation coupling, optional Fox Equation $T_g(w_p)$ plasticization, radical count $N$, chain length $z_0$, propagation step count, fixed vs. adaptive $\tau$, entry geometry, and wall boundary rules.
  - **4 Live Scientific Visualizations:**
    1. **3D Orbit & 2D Slice Particle & Trajectory Player** (with timeline scrubber & motion trails)
    2. **Live Radial Property Profile** ($\log_{10} D_{\text{rad}}(r)$, $T_g(r)$, and $w_p(r)$ showing glassy diffusion cliffs)
    3. **Penetration Depth Analysis** (Deepest radius `minDepth` vs. final radial position histogram, Depth-vs-Time quantile fan chart, and Layer Reach `%`)
    4. **Residence Duration & Velocity Diagnostics** (Mean dwell time per layer & radial bin, plus simulated vs. theoretical $\sqrt{6D/\tau}$ RMS velocity)
  - **One-Click Exports:** Export standalone `.jl` scripts, per-radical `.csv` results, or `.json` configuration files. Includes a standalone in-browser JS physics engine ([`ui/sim_fallback.js`](ui/sim_fallback.js)) if opened offline without a Julia server.

---

## Quick Start

### 1. Prerequisites
- Install [Julia](https://julialang.org/downloads/) (1.10+ recommended; no third-party Julia packages required).

### 2. Launch the Interactive UI
- **Windows (one click):** Double-click [`run_ui.bat`](run_ui.bat)
- **Command line (any OS):**
  ```bash
  julia --threads=auto ui/server.jl --open
  ```
  Then open `http://127.0.0.1:8088` in your browser.

---

## Running Headless Simulations in Julia

You can also call [`code/fastSim.jl`](code/fastSim.jl) directly from any Julia script (or click **Export `.jl`** in the UI to auto-generate a script for your setup):

```julia
include("code/fastSim.jl")
using .ParticleSimEngine

layers = [
    LayerSpec(0.0,  51.0,  25.4, 0.78, 1.0, "Rubbery Core"),
    LayerSpec(51.0, 62.1, 102.1, 0.89, 1.0, "Glassy Barrier"),
    LayerSpec(62.1, 75.0,  35.0, 0.80, 1.0, "Outer Shell"),
]

cfg = SimConfig(
    layers = layers,
    reaction_temp_c = 70.0,
    n_radicals = 2000,
    zmer_init = 4,
    n_prop_steps = 100,
    prop_mode = :local,
    n_time_steps = 1000,
)

res = run_simulation(cfg)
println("Runtime: ", round(res.elapsed_ms, digits=2), " ms on ", res.threads_used, " threads")
println("Median deepest radius: ", round(res.frame_depth_quantiles[3, end], digits=2), " nm")
```

---

## Repository Structure

```text
particle_simulation_v2/
├── code/
│   └── fastSim.jl         # Allocation-free, multi-threaded 3D Monte Carlo physics engine
├── ui/
│   ├── server.jl          # Zero-dependency Julia local HTTP API & static file server
│   ├── json_utils.jl      # Dependency-free RFC 8259 JSON parser & serializer
│   ├── index.html         # Interactive configuration & visualization dashboard
│   ├── styles.css         # Scientific dashboard styling
│   ├── app.js             # UI state, presets manager, 3D/2D canvas & chart renderers
│   └── sim_fallback.js    # Standalone browser JS port of the 3D physics engine
├── run_ui.bat             # Windows launcher (starts Julia with --threads=auto)
├── LICENSE                # MIT License
└── README.md
```

---

## License

Released under the [MIT License](LICENSE).
