<div align="center">

# 🫧 Particle Radical Diffusion Simulator (v2)

**Shoot a thousand tiny polymer radicals into a layered latex "onion" and watch who makes it to the core.**

A 3D Monte Carlo reaction–diffusion simulator with an interactive Web UI, a multi-threaded Julia engine, and a browser fallback engine that runs with nothing installed.

![Julia](https://img.shields.io/badge/Julia-1.8%2B-9558B2?logo=julia&logoColor=white)
![Dependencies](https://img.shields.io/badge/third--party%20packages-0-10b981)
![Engines](https://img.shields.io/badge/engines-Julia%20%2B%20Browser%20JS-38bdf8)
![License](https://img.shields.io/badge/license-MIT-f59e0b)

![Screenshot of the Web UI running the built-in 10-layer preset on the Julia engine](assets/web_ui_screenshot.png)

<sub>An actual screenshot: the built-in <i>10-Layer Alternating Tg</i> preset, run on the Julia engine with 16 threads.</sub>

</div>

---

## 📚 Table of Contents

- [What is this, in plain English?](#-what-is-this-in-plain-english)
- [Highlights](#-highlights)
- [Julia vs. JavaScript: the speed showdown](#-julia-vs-javascript-the-speed-showdown)
- [Quick Start](#-quick-start)
- [A tour of the Web UI](#-a-tour-of-the-web-ui)
- [Custom configurations (the fun part)](#-custom-configurations-the-fun-part)
- [How to read every plot](#-how-to-read-every-plot)
- [Glossary: what does all this notation mean?](#-glossary-what-does-all-this-notation-mean)
- [Built-in presets](#-built-in-presets)
- [Scripting without the UI](#-scripting-without-the-ui)
- [Repository structure](#-repository-structure)
- [FAQ & troubleshooting](#-faq--troubleshooting)

---

## 🧅 What is this, in plain English?

Picture a **latex particle**, the kind of microscopic polymer bead found in paints, coatings, and adhesives. This one is built in **concentric layers** like an onion: a core plus one or more shells, about 80 nanometres across in total.

Now drop in **radicals**: short, reactive polymer chains that land on the surface. Each one does two things at once:

1. **🎲 Wanders randomly** (Brownian motion). How fast it wanders depends on the layer it is in.
2. **📈 Grows longer** each time it grabs a monomer molecule. Longer chains are bigger and slower.

The key idea is that **each layer can be soft or hard**:

| Layer state | Everyday analogy | What happens to a radical |
|---|---|---|
| 🟢 **Rubbery** (its Tg is below the reaction temperature) | Warm honey | Moves around quickly |
| 🔴 **Glassy** (its Tg is above the reaction temperature) | Hard candy | Slows to a crawl; the layer acts as a **diffusion barrier** |

The simulator follows every radical in 3D through every layer boundary and bounce off the outer wall, then answers questions like:

- 🎯 *How deep do radicals get before the reaction stops?*
- 🧱 *Does a glassy shell trap radicals near the surface?*
- ⏱️ *How long do radicals spend in each layer?*
- 🧪 *What changes if I heat the reactor by 10 °C, or swap the order of my shells?*

---

## ✨ Highlights

| | Feature | Why it's cool |
|---|---|---|
| 🚀 | **Multi-threaded Julia engine** ([`code/fastSim.jl`](code/fastSim.jl)) | Allocation-free inner loop and exact ray–sphere boundary crossing, spread across all your CPU cores. About **20× faster** than the browser engine (measured below). |
| 🌐 | **Browser fallback engine** ([`ui/sim_fallback.js`](ui/sim_fallback.js)) | A line-by-line JS port of the physics. Open `ui/index.html` with no server and it still works. |
| 🧅 | **Unlimited concentric layers** | Add, split (`÷`), delete (`×`), or auto-generate N shells. Each layer has its own radius, Tg, and polymer fraction. |
| 💾 | **Custom config manager** | Name it, save it, update it (`↻`), delete it. Saved to disk and to your browser. |
| 📊 | **4 live scientific panels** | 3D orbit / 2D slice trajectory player, radial property profile, penetration-depth analysis, and dwell-time / velocity diagnostics. |
| 🎛️ | **Live previews** | Change a layer's Tg and the diffusion profile and particle colours update before you even press Run. |
| 📤 | **One-click exports** | Standalone `.jl` script, per-radical `.csv`, or a shareable `.json` config. |
| 📦 | **Zero third-party packages** | Only Julia's standard library. The server, JSON parser, and HTTP handling are all hand-rolled. |

---

## ⚡ Julia vs. JavaScript: the speed showdown

The UI has an **Engine** dropdown in the header. *Auto* uses the Julia server when it's running; *Browser JS* forces the in-browser engine so you can compare the two. Here is how they did on the same workload:

> **Workload:** built-in *10-Layer Alternating Tg* preset · 1,000 time steps · 40 propagation steps · fixed seed
> **Machine:** 16-thread CPU · Julia 1.11.4 · JS engine run in headless Google Chrome (V8)

| Radicals (N) | 🌐 Browser JS (1 thread) | 🟣 Julia (1 thread) | 🟣 Julia (16 threads) | Julia (16 threads) vs. JS |
|---:|---:|---:|---:|---:|
| 1,000 | 0.90 s | 0.47 s | **0.045 s** | **≈ 20×** |
| 5,000 | 4.46 s | 2.35 s | **0.23 s** | **≈ 19×** |
| 10,000 | 9.34 s | 4.68 s | **0.44 s** | **≈ 21×** |
| 25,000 | 23.0 s | 11.5 s | **1.10 s** | **≈ 21×** |

```mermaid
xychart-beta
    title "Run time for 10,000 radicals (seconds, lower is better)"
    x-axis ["Browser JS (1 thread)", "Julia (1 thread)", "Julia (16 threads)"]
    y-axis "Seconds" 0 --> 10
    bar [9.34, 4.68, 0.44]
```

**What the numbers say:**

- 🧮 On a single core, Julia is about **2× faster** than V8 JavaScript. The physics code is the same; Julia simply compiles it to tighter machine code.
- 🧵 Multi-threading adds roughly **10× more** on 16 threads, because every radical is independent and can be simulated in parallel.
- 🖱️ In the UI, the **Compute Performance** card (top right) shows the time and engine for every run, so you can try this yourself.

> [!NOTE]
> Times are best-of-N runs measured with the engine's own timer and **exclude** JIT warm-up. Your numbers will vary with CPU, thread count, and browser.

---

## 🚀 Quick Start

### 1. Install Julia and the requirements

| Platform | Command |
|---|---|
| 🪟 **Windows** | Double-click [`install.bat`](install.bat). It installs Julia via `winget`/`juliaup` if needed. |
| 🍎🐧 **macOS / Linux** | `chmod +x install.sh && ./install.sh` |
| 🟣 **Already have Julia 1.8+** | `julia --threads=auto install.jl` |

The installer sets up [`Project.toml`](Project.toml), precompiles the standard-library packages, and runs a quick test simulation to confirm everything works.

### 2. Launch the UI

| Platform | Command |
|---|---|
| 🪟 **Windows** | Double-click [`run_ui.bat`](run_ui.bat) |
| 💻 **Any OS** | `julia --project=. --threads=auto ui/server.jl --open` |

Then open **http://127.0.0.1:8088** (the server picks the next free port if 8088 is busy). The default preset runs automatically when the page loads.

> [!TIP]
> **No Julia?** Open `ui/index.html` directly in your browser. The JS engine takes over automatically; it's slower, but every feature still works.

**Keyboard shortcut:** `Ctrl + Enter` (or `⌘ + Enter`) runs the simulation from anywhere on the page.

---

## 🧭 A tour of the Web UI

The screen has three zones: a **header**, a **configuration sidebar** on the left, and a **results dashboard** on the right.

### 🔝 Header

| Control | What it does |
|---|---|
| 🟢 **Engine badge** | Green: connected to Julia (shows version and thread count). Blue: running on the browser engine. |
| **Engine dropdown** | *Auto (Julia preferred)* or *Browser JS*, for the speed comparison above. |
| **Quick Switch Config** | Jump to any built-in or saved configuration. |
| **Export .jl / Export CSV / Save Config / Load Config** | See [Exports](#-exports). |

### ⬅️ Sidebar: building your experiment

<details open>
<summary><b>📁 Preset Configuration</b>: your saved experiments</summary>

- The **Current Config** card shows the active setup's name, a one-line summary, and a status pill: 🟢 **Saved / Active** or 🟡 **Modified** (you've changed something since loading or saving).
- Type a name and press **+ Save Config** (or `Enter`) to store the current setup.
- Below that is a list of your **Saved** configs (with `↻` update and `×` delete buttons), followed by the built-in **Presets**. Click any card to load it.

The summary line reads like this:

```
10L (R=82.88nm) • Tg:25.4–102.1°C • T=70°C • N=1000 • z₀=4(+30)
 │       │              │             │        │          └ chains start 4 units long and grow up to 30 more
 │       │              │             │        └ number of radicals simulated
 │       │              │             └ reaction temperature
 │       │              └ lowest–highest layer Tg
 │       └ outer particle radius
 └ number of layers
```

</details>

<details open>
<summary><b>🧅 1. Particle Layers</b>: sculpt the onion</summary>

Each row of the table is one layer, starting from the core (L1) and going outwards.

| Column | Meaning |
|---|---|
| **Layer** | `L1` is the core and higher numbers are further out. The colour swatch matches the 3D view. |
| **r_in → r_out (nm)** | The layer's inner and outer radius. You only edit `r_out`; each layer's inner radius is the previous layer's outer radius. |
| **Tg (°C)** | Glass-transition temperature of that layer's polymer. Above the reaction temperature, the layer is glassy. |
| **wp_init / wp_end** | Polymer weight fraction at the start and end of the conversion window (see [Glossary](#-glossary-what-does-all-this-notation-mean)). |
| **D_rad (nm²/s)** | Live preview of how fast a fresh radical diffuses in this layer, with a 🟢 **Rubbery** / 🔴 **Glassy** badge. |
| `÷` / `×` | Split the layer in half at its mid-radius, or delete it. |

**Toolbar helpers:**

- **+ Add Outer Shell**: adds a new layer 6 nm thick on the outside, copying the current outer layer's properties.
- **Generate N Shells…**: builds a whole particle from a layer count, total radius, core radius, and spacing rule (*Equal Volume* or *Equal Thickness*).
- **Cycle Paper Tg**: sets the shells to alternate between 25.4 / 45.1 / 102.1 °C, as in the reference study.
- **Batch Set All Wp / Tg**: applies one value to every layer at once.

</details>

<details>
<summary><b>🔥 2. Reaction & Polymer Kinetics</b>: set the reactor</summary>

| Setting | Plain-English meaning |
|---|---|
| **Reaction T (°C)** | Reactor temperature. A higher T makes more layers rubbery and speeds up growth. |
| **Wp Start t / Wp End t (s)** | The time window over which each layer's `wp` changes linearly from `wp_init` to `wp_end`, i.e. the particle hardening as monomer is consumed. |
| **Monomer Propagation Coupling** | *Per-Layer Local*: growth speed depends on the layer the radical is in right now. *Global Outer-Layer*: every radical grows on the outer layer's schedule (the simpler legacy model). |
| **Fox Equation** (checkbox) | Lowers each layer's Tg according to how much monomer is dissolved in it (monomer acts as a plasticiser). |
| **Advanced: Monomer Tg, Mw, kp A, kp Ea** | Monomer properties and the Arrhenius constants for the growth-rate coefficient `kp`. The defaults are typical acrylic values. |

</details>

<details>
<summary><b>🎲 3. Radical & Monte Carlo Setup</b>: how the dice are rolled</summary>

| Setting | Options and meaning |
|---|---|
| **Number of Radicals (N)** | More radicals give smoother statistics but take longer to run. |
| **Radical Radius (nm)** | Size of the radical. It stops this far from the outer wall. |
| **Initial Chain (z-mer₀)** | Starting chain length in monomer units. |
| **Propagation Steps** | How many monomers each radical can add. This also sets the total simulated time `T`. |
| **Time Step (τ) Mode** | *Fixed Step Count* splits `T` into N equal steps. *Adaptive Max Step Size* chooses `τ` so that about 90% of steps stay shorter than the length you set. |
| **Initial Radical Location** | *Random on Outer Surface* (default) · *Single Surface Point* `(-R, 0, 0)`, which produces a visible plume · *Uniform Throughout Particle* · *Custom Radial Shell r₀* |
| **Outer Wall Boundary** | What happens when a radical hits the surface: *Random Gaussian Bounce* · *Random Isotropic Direction* · *Specular Mirror Reflection* (like a billiard ball) |
| **Random Walk Step Rule** | *3D Gaussian Brownian* (textbook diffusion) · *Constant RMS Speed* (random direction, fixed speed) · *Ballistic Between Collisions* (keeps its heading until it hits something) |
| **Random Seed** | `0` gives a different result every run; any other number makes runs exactly reproducible. |

</details>

### ➡️ Dashboard: the results

**The KPI strip** across the top summarises each run:

| Card | What it tells you |
|---|---|
| **Particle Architecture** | Outer radius and layer count. |
| **Total Reaction Time (T)** | Simulated time for the chains to grow, plus the step count and time-step size `τ`. |
| **Median Deepest Radius** | Half of the radicals got closer to the centre than this. **Lower means deeper penetration.** IQR shows the spread (middle 50%). |
| **Core (Layer 1) Reach** | Percentage of radicals that entered the core at least once, plus the average final chain length. |
| **Compute Performance** | Wall-clock time and which engine ran it. |

Below the strip are **four interactive panels**, explained in [How to read every plot](#-how-to-read-every-plot).

---

## 🎨 Custom configurations (the fun part)

This is where you design your own experiments. The general workflow:

![Illustration of the three custom-config steps: design layers, save and sync presets, export](assets/custom_config_workflow.svg)

<sub>Illustration of the workflow (not a screenshot).</sub>

**1. Design**

Start from a preset or use **Generate N Shells…**, then tweak individual layers. Things to try:

- 🧱 **Barrier hunting:** give one middle shell a high Tg (e.g. 105 °C at T = 70 °C) and watch the **Layer Reach %** chart collapse below it.
- 🔄 **Swap order:** put the glassy shell outside vs. inside and compare median depths.
- 🌡️ **Heat it up:** raise *Reaction T* past a shell's Tg and watch its badge flip from 🔴 Glassy to 🟢 Rubbery.

**2. Save and iterate**

- Name the setup and press **+ Save Config**. If a config with the same name exists, it is updated in place.
- Changing anything turns the status pill 🟡 **Modified**. Press `↻` on the saved card to overwrite it with your changes.
- Configs are stored in **two places** so they're hard to lose:
  - `ui/saved_presets.json` on disk, written by the Julia server. It is git-ignored, so it stays private.
  - Your browser's `localStorage`, so they still work in offline/JS-only mode. The two are merged automatically when the server starts.

<a id="-exports"></a>

**3. Share and reproduce**

| Button | Output | Use it for |
|---|---|---|
| **Save Config** | `particle_config.json` | Send to a colleague, who loads it with **Load Config**. |
| **Export .jl** | `custom_particle_sim.jl` | A standalone script for parameter sweeps or HPC runs, with no UI needed. |
| **Export CSV** | `particle_radical_results.csv` | One row per radical: `deepest_radius_nm, final_radius_nm, deepest_layer, final_zmer`, ready for Excel, Python, or R. |

---

## 🔍 How to read every plot

Each panel has toggle buttons in its top-right corner that switch between views.

### Panel 1: Multi-Layer Particle & Radical Trajectories

**Views:** `3D Orbit` / `2D Slice` · **Colouring:** `By Tg` / `By log₁₀D`

- **Rings** are the layer boundaries. **White dots** are radicals, and their faint **trails** show where each one has just been.
- **3D Orbit:** drag to rotate and scroll to zoom.
- **2D Slice:** flattens every radical onto one plane while keeping its true distance from the centre, so depth is easy to judge.
- The **timeline bar** below the view lets you pause and scrub through the run. The readout shows the time `t` and the average chain length `z`.

**Colour legend (By Tg)**, comparing each layer's Tg with the reaction temperature T:

| Colour | Condition | Meaning |
|---|---|---|
| 🟢 Emerald | Tg more than 28 °C below T | Very soft; fast diffusion |
| 🔵 Cyan | Tg up to 28 °C below T | Rubbery |
| 🟠 Amber | Tg up to 15 °C above T | Mildly glassy; slowing down |
| 🔴 Rose | Tg more than 15 °C above T | Glassy barrier |

`By log₁₀D` colours layers on a continuous scale from 🔴 slow (~10² nm²/s) to 🔵 fast (~10⁷ nm²/s).

### Panel 2: Live Radial Profile

**Views:** `log₁₀ D_rad` / `Layer Tg (°C)` / `Layer Wp`

A "cross-section graph" of the particle: the **x-axis** is the distance from the centre (0 = core, right edge = surface).

- **Solid cyan line:** conditions at the start (t = 0, chain length z₀).
- **Dashed amber line:** a preview of conditions later in the run, with longer chains and a harder particle.
- In the `log₁₀ D_rad` view, a **sudden drop is a "diffusion cliff"**: the glassy layer acting as a wall. Since the axis is logarithmic, a drop of 1 means **10× slower**.
- In the Tg view, a **green dashed line** marks the reaction temperature. Layers above it are glassy.
- **Max/Min D ratio** tells you how much faster the fastest layer is than the slowest.

### Panel 3: Radical Penetration Depth Analysis

**Views:** `Deepest Histogram` / `Depth vs Time` / `Layer Reach %`

- **Deepest Histogram:**
  - Blue bars show the closest each radical ever came to the centre (`minDepth`).
  - The amber line shows where radicals ended up at the end of the run.
  - Bars piled up on the **left** mean deep penetration.
- **Depth vs Time:** a "fan chart" of how deep the radicals have reached over time.
  - The bold line is the median, the dark band is the middle 50%, and the light band covers 5–95%.
  - A curve that falls fast means quick penetration. A flat stretch at a layer boundary means that layer is blocking them.
- **Layer Reach %:**
  - Blue bars give the cumulative % of radicals that got at least as deep as layer L.
  - Green bars give the % whose deepest point was exactly in layer L.

### Panel 4: Residence Duration & Velocity Diagnostics

**Views:** `Layer Dwell (s)` / `Radial Dwell (nm)` / `RMS Velocity`

- **Layer Dwell:** the average time one radical spent in each layer. A layer much thicker than its neighbours, such as the core, naturally collects more time.
- **Radial Dwell:** the same information in 1-nm slices, for finer detail.
- **RMS Velocity:** a built-in **sanity check**.
  - Amber rings show the theoretical speed √(6D/τ) and cyan dots show what the simulation actually produced.
  - Dots sitting inside their rings confirm the random walk is calibrated correctly.

### Visual decoder

![Annotated examples of the 2D slice plume, the depth-vs-time fan chart with a glassy wall, and the RMS velocity check](assets/visual_plot_decoder.svg)

<sub>Annotated illustration built from real simulation output of the <i>Single Entry Plume</i> and <i>Mid-Shell Glassy Wall</i> presets.</sub>

---

## 📖 Glossary: what does all this notation mean?

| Symbol / term | Pronounced | Plain-English meaning |
|---|---|---|
| **Radical** | | A growing polymer chain with a reactive end. It's the "particle" being tracked. |
| **Latex particle** | | A polymer bead roughly 50–500 nm across, dispersed in water (as in paint). |
| **nm** | nanometre | One billionth of a metre. A human hair is about 80,000 nm wide. |
| **R, r** | | `R` is the outer radius of the whole particle; `r` is any distance from its centre. |
| **Tg** | "T-g" | **Glass-transition temperature.** Below it a polymer is hard and glassy; above it, soft and rubbery. |
| **T_rxn** | | Reaction (reactor) temperature. |
| **ΔT** | "delta T" | `T_rxn − Tg`. Positive means rubbery and negative means glassy; it drives how fast things diffuse. |
| **wp** | "w-p" | **Polymer weight fraction**: the share of a layer that is polymer rather than monomer. 0.80 means 80% polymer. As wp → 1, the layer runs out of monomer and stiffens. |
| **Monomer** | | The small building-block molecule that chains add to grow. |
| **z-mer, z₀** | | Chain length in monomer units. `z₀` is the starting length, and the chain gains +1 with every propagation step. |
| **Propagation** | | One growth event: the radical adds one monomer. |
| **kp, A, Ea** | | Growth-rate coefficient from the Arrhenius law, `kp = A·exp(−Ea / RT)`. Higher T means faster growth. |
| **D_mon** | | Diffusion coefficient of a single monomer, from a free-volume model of wp and ΔT. |
| **D_rad** | "D-rad" | Diffusion coefficient of the radical: `D_mon / z^(0.5 + 1.75·wp)`. Longer chains and stiffer layers both slow it down. Units are nm²/s. |
| **log₁₀ D** | "log D" | Powers of ten. `log₁₀ D = 7` means D = 10,000,000 nm²/s. Each step of 1 is a factor of 10. |
| **Diffusion cliff** | | A sharp drop in D at a glassy layer boundary. |
| **Fox equation** | | A rule for how dissolved monomer lowers a polymer's Tg: `1/Tg = wp/Tg_polymer + (1−wp)/Tg_monomer`. |
| **Monte Carlo** | | Simulating many random trials and studying the statistics, like rolling dice thousands of times. |
| **Brownian motion** | | Random jiggling caused by molecular collisions. |
| **τ** | "tau" | Simulation time step. Smaller is more accurate but slower. |
| **T** (total time) | | Simulated time needed for chains to complete all their propagation steps (outer-layer schedule). |
| **minDepth** | | The closest distance to the centre a radical ever reached. |
| **Median** | | The middle value: half are above and half below. |
| **IQR** | | Interquartile range: the span of the middle 50% (25th to 75th percentile). |
| **Quantile (5%, 95%)** | | The value that 5% (or 95%) of radicals fall below. |
| **Dwell / residence time** | | How long a radical spends inside a region. |
| **RMS velocity** | | Root-mean-square speed, a typical speed for random motion. |
| **√(6D/τ)** | | Theoretical RMS speed for 3D diffusion over one time step. Used to verify the simulation. |
| **Specular reflection** | | Mirror-like bounce: the angle in equals the angle out. |

---

## 🧪 Built-in presets

| Preset | Layers | What it shows |
|---|:-:|---|
| **Paper: 10-Layer Alternating Tg (82.88 nm)** | 10 | Shells cycling through 25.4 / 45.1 / 102.1 °C: repeated soft–hard banding from the reference study. |
| **Paper: Core + High-Tg Glassy Shell** | 2 | The simplest barrier: a soft core wrapped in a 102 °C glassy shell. |
| **Wall Study: Mid-Shell Glassy Barrier** | 6 | A single glassy wall buried mid-particle at 80 °C. Does it trap radicals in the outer shells? |
| **Multi-Layer Per-Layer Wp & Tg Gradient** | 5 | A smooth gradient from a dense, hard core to a swollen, soft shell, with the Fox equation on. |
| **3D Plume: Single Surface Entry Point** | 4 | Every radical enters at one spot `(-R, 0, 0)` and fans out as a plume. Great in 3D. |
| **Baseline: 1-Layer Homogeneous Particle** | 1 | A control experiment with no layers. Compare everything else against this. |

---

## 🧑‍💻 Scripting without the UI

The engine is a plain Julia module, so you can use it in your own scripts. You can also click **Export .jl** to have one generated for your current setup.

```julia
include("code/fastSim.jl")
using .ParticleSimEngine

layers = [
    #         r_in  r_out   Tg    wp_init wp_end  name
    LayerSpec(0.0,  51.0,  25.4, 0.78,   1.0,   "Rubbery Core"),
    LayerSpec(51.0, 62.1, 102.1, 0.89,   1.0,   "Glassy Barrier"),
    LayerSpec(62.1, 75.0,  35.0, 0.80,   1.0,   "Outer Shell"),
]

cfg = SimConfig(
    layers          = layers,
    reaction_temp_c = 70.0,
    n_radicals      = 2000,
    zmer_init       = 4,
    n_prop_steps    = 100,
    prop_mode       = :local,   # or :global
    n_time_steps    = 1000,
    seed            = 42,       # reproducible
)

res = run_simulation(cfg)
println("Runtime: ", round(res.elapsed_ms, digits = 2), " ms on ", res.threads_used, " threads")
println("Median deepest radius: ", round(res.frame_depth_quantiles[3, end], digits = 2), " nm")
```

Run it with `julia --project=. --threads=auto my_script.jl`. Without `--threads=auto`, Julia uses only one thread.

---

## 📁 Repository structure

```text
particle_simulation_v2/
├── code/
│   └── fastSim.jl          # 🧠 Physics engine: geometry, diffusion model, multi-threaded Monte Carlo
├── ui/
│   ├── server.jl           # 🌐 Zero-dependency local HTTP server + JSON API
│   ├── json_utils.jl       # 🔤 Hand-written JSON parser/serializer
│   ├── index.html          # 🖼️ Dashboard layout
│   ├── styles.css          # 🎨 Dark scientific theme
│   ├── app.js              # 🎛️ UI logic, presets manager, canvas charts & 3D renderer
│   └── sim_fallback.js     # 🌍 Browser JS port of the physics engine
├── assets/                 # 📸 README screenshot & illustrations
├── Project.toml            # 📦 Julia project dependencies (standard library only)
├── install.bat / .sh / .jl # 🛠️ One-shot installers + self-test
├── run_ui.bat              # ▶️ Windows launcher
├── LICENSE                 # MIT
└── README.md
```

**How the pieces talk to each other:**

```mermaid
flowchart LR
    U["You in the browser"] --> A["app.js UI"]
    A -->|"POST /api/simulate"| S["server.jl"]
    S --> E["fastSim.jl (multi-threaded)"]
    E --> S --> A
    A -.->|"no server? fallback"| J["sim_fallback.js"]
    A <-->|"GET/POST /api/presets"| P[("ui/saved_presets.json")]
    A <--> L[("browser localStorage")]
```

---

## ❓ FAQ & troubleshooting

<details>
<summary><b>The badge says "Browser JS Engine (Standalone)". Why isn't Julia being used?</b></summary>

The page couldn't reach the Julia server. Make sure `run_ui.bat` (or `julia --project=. ui/server.jl`) is running and that you opened the URL the server printed, rather than the HTML file directly. The engine dropdown should be set to *Auto*.
</details>

<details>
<summary><b>Julia only reports 1 thread.</b></summary>

Start Julia with `--threads=auto` (the launchers already do this), or set the environment variable `JULIA_NUM_THREADS=auto`.
</details>

<details>
<summary><b>The first run after starting the server is slow.</b></summary>

That's Julia compiling the engine (JIT). The server runs a warm-up simulation at startup, so this should already be done by the time the page loads.
</details>

<details>
<summary><b>Where are my saved configs stored?</b></summary>

In `ui/saved_presets.json` (when the Julia server is running) and in your browser's `localStorage` under `particleSim_customPresets_v1`. Use **Save Config** to export a portable `.json` file.
</details>

<details>
<summary><b>Port 8088 is already in use.</b></summary>

The server automatically tries the next 15 ports, so check the console for the actual URL. You can also choose a port with `--port=9000`.
</details>

---

<div align="center">

Released under the [MIT License](LICENSE) · Made with 🟣 Julia, 🌐 vanilla JS, and many random walks.

</div>
