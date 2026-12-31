<div align="center">

# 🫧 Particle Radical Diffusion Simulator (v2)

**Shoot a thousand tiny polymer radicals into a layered latex "onion" and watch who makes it to the core.**

A 3D Monte Carlo reaction–diffusion simulator with an interactive Web UI, a multi-threaded Julia engine, and a browser fallback engine that runs with nothing installed.

[![Launch Live Demo](https://img.shields.io/badge/%F0%9F%9A%80_Launch_Live_Web_Demo-Try_in_Browser-0ea5e9?style=for-the-badge)](https://monkiedein.github.io/particle_simulation_v2/)
[![Read Paper on arXiv](https://img.shields.io/badge/%F0%9F%93%84_Read_the_Paper-arXiv%3A2612.47145-b31b1b?style=for-the-badge)](https://arxiv.org/abs/2612.47145)

![Julia](https://img.shields.io/badge/Julia-1.8%2B-9558B2?logo=julia&logoColor=white)
![Dependencies](https://img.shields.io/badge/third--party%20packages-0-10b981)
![Engines](https://img.shields.io/badge/engines-Julia%20%2B%20Browser%20JS-38bdf8)
![License](https://img.shields.io/badge/license-MIT-f59e0b)

![Screenshot of the Web UI running the built-in 10-layer preset on the Julia engine](assets/web_ui_screenshot.png)

<sub>Live Web UI running the built-in <i>10-Layer Alternating Tg</i> preset on the Julia engine with 16 threads (63.6 ms for 1,000 radicals × 1,000 steps across 10 concentric shells).</sub>

</div>

---

## 📚 Table of Contents

- [What is this, in plain English?](#-what-is-this-in-plain-english)
- [Quick Start](#-quick-start)
- [Highlights](#-highlights)
- [Julia vs. JavaScript: the speed showdown](#-julia-vs-javascript-the-speed-showdown)
- [A tour of the Web UI](#-a-tour-of-the-web-ui)
- [Custom configurations (the fun part)](#-custom-configurations-the-fun-part)
- [How to read every plot](#-how-to-read-every-plot)
- [Practical tips: choosing your settings](#-practical-tips-choosing-your-settings)
- [Glossary: what does all this notation mean?](#-glossary-what-does-all-this-notation-mean)
- [Built-in presets & 3 quick experiments](#-built-in-presets--3-quick-experiments)
- [Scripting without the UI](#-scripting-without-the-ui)
- [Repository structure](#-repository-structure)
- [Citation](#-citation)
- [FAQ & troubleshooting](#-faq--troubleshooting)

---

## 🧅 What is this, in plain English?

Picture a **latex particle**—the kind of microscopic polymer bead found in water-based paints, coatings, and adhesives. This one is built in **concentric layers** like an onion: a spherical core wrapped in one or more shells, typically 50–100 nanometres in radius.

Now drop in **radicals**: short, reactive polymer chains that enter from the water phase and land on the outer surface. Each radical does two things at once:

1. **🎲 Wanders randomly in 3D** (Brownian motion). How fast it moves depends on the layer it is currently inside.
2. **📈 Grows longer** every time it reacts with a monomer molecule (**propagation**). Longer chains are bulkier and diffuse more slowly.

The key physics is that **each layer can be soft or hard**, depending on its glass-transition temperature (**Tg**) and how much liquid monomer is swelling it (**1 − wp**):

| Layer state | Everyday analogy | What happens to a radical |
|---|---|---|
| 🟢 **Rubbery** (`Tg` below reaction temp `T`) | Warm honey | Moves around freely and crosses shells quickly |
| 🔴 **Glassy** (`Tg` above reaction temp `T`, high `wp`) | Hard candy | Slows down by 10×–10,000×; the shell acts as a **diffusion barrier** |

### How one simulation runs under the hood

1. **Spawn:** `N` radicals start at the outer surface (or a single surface point, or throughout the volume) with initial chain length `z₀` (e.g., 4 monomer units).
2. **Step & cross layers accurately:** Over each tiny time step `τ`, the engine computes **exact 3D ray–sphere intersections** against every shell boundary. If a radical crosses from a rubbery layer into a glassy layer mid-step, its remaining sub-step continues with its speed rescaled to the new layer's diffusivity—so radicals never "tunnel" across thin 2-nm barriers.
3. **Grow & slow down:** Each time a radical adds a monomer (`z → z + 1`), its diffusion coefficient drops according to `D_rad = D_mon / z^(0.5 + 1.75·wp)`.
4. **Measure:** The simulator tracks every radical's **closest approach to the centre (`minDepth`)**, where it ends up, how long it lingers in each shell, and how well its simulated speed matches diffusion theory.

> [!NOTE]
> **Two helpful "aha!" details for first-time users:**
> - **Why did the hero run finish in 20.2 ms when `Wp End t` is 1,800 s?** Total reaction time `T` (~20–35 ms) is the lifetime of a *single* radical adding 30–60 monomers—at 70 °C with 20% monomer (`wp = 0.80`), propagation happens every ~0.5 ms! Meanwhile, `Wp Start t → Wp End t` (0 → 1,800 s) models the slower macroscopic conversion of the whole reactor. To see high-conversion vitrification during a single radical's lifetime, raise `wp_init` directly (e.g., `0.88–0.92`) or shorten `Wp End t`.
> - **Why did 100% of radicals still reach the core in the default 10-layer preset?** Diffusion plunges off a true "glassy cliff" only when **both** `Tg > T_rxn` **and** polymer weight fraction `wp` is high (little liquid monomer left to soften the shell). At `wp = 0.80`, the 102 °C shells are only ~3.5× slower than the core; at `wp = 0.88` (as in the *Mid-Shell Glassy Barrier* preset below), the barrier is **870× slower** and visibly traps radicals!

---

## 🚀 Quick Start

### 0. Try the Live Demo right now (zero install)

👉 **[Launch the Interactive Web Demo](https://monkiedein.github.io/particle_simulation_v2/)** — runs completely in your browser via the standalone JavaScript engine (`~0.9 s` for 1,000 radicals), including custom presets, 3D orbit/2D slice views, and `.jl` / `.csv` / `.json` exports.

Want the **~20× faster multi-threaded Julia engine** (for `5,000–50,000` radicals and local `saved_presets.json` syncing)? Follow Steps 1–3 below:

### 1. Download the repository

[Download directly here](https://github.com/MonkieDein/particle_simulation_v2/archive/refs/heads/main.zip), then **unzip** it and open the folder.

### 2. Install Julia and the requirements

| Platform | Command |
|---|---|
| 🪟 **Windows** | Double-click [`install.bat`](install.bat) — automatically installs Julia via `winget`/`juliaup` if missing. |
| 🍎🐧 **macOS / Linux** | `chmod +x install.sh && ./install.sh` |
| 🟣 **Already have Julia 1.8+** | `julia --threads=auto install.jl` |

The installer activates [`Project.toml`](Project.toml), precompiles the required standard-library packages (including `Statistics` and `DelimitedFiles` for Julia 1.11+), and runs a quick smoke test against the 3D kernel.

### 3. Launch the UI

| Platform | Command |
|---|---|
| 🪟 **Windows** | Double-click [`run_ui.bat`](run_ui.bat) |
| 💻 **Any OS** | `julia --project=. --threads=auto ui/server.jl --open` |

Open **http://127.0.0.1:8088** (if 8088 is busy, the server automatically tries the next 15 ports and prints the active URL). The default preset runs automatically as soon as the page loads.

> [!TIP]
> **No Julia installed?** Just double-click `ui/index.html` to open it straight in Chrome, Edge, Firefox, or Safari. The standalone JS engine takes over automatically so you can explore every control and chart anywhere.

**Keyboard shortcut:** Press `Ctrl + Enter` (or `⌘ + Enter` on macOS) from anywhere on the page to run the simulation.

---

## ✨ Highlights

| | Feature | Why it's cool |
|---|---|---|
| 🚀 | **Multi-threaded Julia engine** ([`code/fastSim.jl`](code/fastSim.jl)) | Stack-allocated `Vec3` math, exact ray–sphere boundary crossing, and `Threads.@threads` across all CPU cores—about **20× faster** than the browser engine. |
| 🌐 | **Zero-install browser engine** ([`ui/sim_fallback.js`](ui/sim_fallback.js)) | A line-by-line JavaScript port of the exact same 3D physics. Open `ui/index.html` offline with no server and every chart still works. |
| 🧅 | **Arbitrary concentric layers** | Add, split (`÷`), delete (`×`), or auto-generate `N` shells (*Equal Volume* or *Equal Thickness*), each with independent radius, `Tg`, `wp_init`, and `wp_end`. |
| 💾 | **Custom config manager** | Name it, save it, update it in place (`↻`), or delete it (`×`). Auto-synced between disk (`ui/saved_presets.json`) and browser `localStorage`. |
| 📊 | **4 live scientific panels (12 views)** | 3D orbit / 2D slice trajectory player, radial `log₁₀D` / `Tg` / `Wp` profiles, penetration histograms / quantile fans / layer reach %, and dwell-time / velocity verification. |
| 🎛️ | **Instant live previews** | Edit a layer's `Tg`, `wp_init`, or `Reaction T` and watch `D_rad`, the `Rubbery`/`Glassy` pill, and the radial profile update *before* you press Run. |
| 📤 | **One-click exports** | Download a standalone `.jl` script, per-radical `.csv` results, or a shareable `.json` config file. |
| 📦 | **Zero third-party packages** | Uses only Julia's standard library. The HTTP server ([`ui/server.jl`](ui/server.jl)) and RFC 8259 JSON parser ([`ui/json_utils.jl`](ui/json_utils.jl)) are completely self-contained. |

---

## ⚡ Julia vs. JavaScript: the speed showdown

The UI has an **Engine** dropdown in the top header. *Auto* uses the Julia server whenever it is running; *Browser JS* forces the in-browser engine so you can compare both engines side by side on the exact same configuration.

> **Workload:** built-in *10-Layer Alternating Tg* preset · 1,000 time steps · 40 propagation steps · fixed seed (`42`)
> **Machine:** 16-thread CPU · Julia 1.11.4 · Browser JS engine measured in headless Google Chrome (V8)

| Radicals (`N`) | Total 3D Steps | 🌐 Browser JS (1 thread) | 🟣 Julia (1 thread) | 🟣 Julia (16 threads) | Julia (16T) vs. JS |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 1,000,000 | 0.90 s | 0.47 s | **0.045 s** | **≈ 20×** |
| 5,000 | 5,000,000 | 4.46 s | 2.35 s | **0.23 s** | **≈ 19×** |
| 10,000 | 10,000,000 | 9.34 s | 4.68 s | **0.44 s** | **≈ 21×** |
| 25,000 | 25,000,000 | 23.0 s | 11.5 s | **1.10 s** | **≈ 21×** |

```mermaid
xychart-beta
    title "Run time for 10,000 radicals × 1,000 steps (seconds, lower is better)"
    x-axis ["Browser JS (1 thread)", "Julia (1 thread)", "Julia (16 threads)"]
    y-axis "Seconds" 0 --> 10
    bar [9.34, 4.68, 0.44]
```

**Why is Julia ~20× faster?**

- 🧮 **2× faster on a single core:** Both engines run the exact same algorithm, but Julia compiles immutable `Vec3` structs and `(t1, t2)` tuples directly into CPU registers with zero inner-loop heap allocations, whereas JS allocates short-lived arrays during shell checks.
- 🧵 **~10× more from multi-threading:** Radicals do not collide with each other, so Julia splits them across all CPU cores (`Threads.@threads`). Better yet, running on the Julia backend **never freezes your browser tab** during large 10,000–50,000 radical runs.
- 🖱️ **Try it live:** The **Compute Performance** KPI card (top right) reports exact milliseconds and engine name on every single run.

> [!NOTE]
> Times are best-of-N runs measured with each engine's internal timer and **exclude** JIT warm-up (which `ui/server.jl` performs automatically before printing the URL). Actual timings vary with CPU, thread count, and browser.

---

## 🧭 A tour of the Web UI

The dashboard has three zones: a **top header**, a **configuration sidebar** on the left, and a **live results workspace** on the right.

### 🔝 Header

| Control | What it does |
|---|---|
| 🟢 **Engine badge** | **Green dot:** connected to the multi-threaded Julia server (shows version & active threads). **Blue dot:** running in standalone Browser JS mode. |
| **Engine dropdown** | Switch between *Auto (Julia Preferred)* and *Browser JS (Compare / Standalone)* to benchmark engines on the fly. |
| **Quick Switch Config** | Dropdown menu grouping all your **Saved** custom configs and the 6 **Built-in Presets**. |
| **Export .jl / Export CSV / Save Config / Load Config** | One-click exports and JSON config import — see [Share & reproduce](#-exports). |
| **GitHub** | Direct link back to the [GitHub repository](https://github.com/MonkieDein/particle_simulation_v2) so Live Demo visitors can inspect the code or download the ~20× faster local Julia version. |

### ⬅️ Sidebar: building your experiment

Here is what the full left configuration sidebar looks like in the live UI—with a custom saved config, the **Generate N Shells…** auto-builder expanded, and the **Reaction Kinetics** & **Monte Carlo** sections below:

<table>
  <tr>
    <td align="center" width="50%">
      <img src="assets/ui_sidebar_custom_layers.png" alt="Sidebar showing Preset Configuration with Saved and Modified badges, Generate N Shells builder, and Particle Layers table" />
      <br /><sub><b>Upper sidebar:</b> Preset Configuration (<code>Modified</code> &amp; <code>SAVED</code> badges), <i>Generate N Shells…</i> builder, Batch Set bar, and live per-layer table.</sub>
    </td>
    <td align="center" width="50%">
      <img src="assets/ui_sidebar_kinetics_mc.png" alt="Sidebar showing Reaction and Polymer Kinetics with Advanced Arrhenius parameters and Radical and Monte Carlo Setup" />
      <br /><sub><b>Lower sidebar:</b> Reaction &amp; Polymer Kinetics (with <i>Advanced</i> Arrhenius fields expanded) and Radical &amp; Monte Carlo Setup.</sub>
    </td>
  </tr>
</table>

<details open>
<summary><b>📁 Preset Configuration</b> — manage saved &amp; built-in setups</summary>

- The **Current Config** box shows the active setup's name, a compact spec line, and a live status pill: 🟢 **Saved / Active** or 🟡 **Modified** (as soon as you edit any number).
- Type a name and click **+ Save Config** (or press `Enter`) to save the current setup.
- Saved configs appear at the top with a green `SAVED` tag plus `↻` (overwrite with current edits) and `×` (delete) buttons; built-in presets sit right underneath with a blue `PRESET` tag. Click any card to load and run it immediately.

How to read the spec line:

```text
10L (R=82.88nm) • Tg:25.4–102.1°C • T=70°C • N=1000 • z₀=4(+30)
 │       │              │             │        │          └ starts at 4-mer, grows up to +30 steps
 │       │              │             │        └ number of independent radicals simulated
 │       │              │             └ reaction temperature
 │       │              └ min–max layer Tg across all shells
 │       └ total outer radius of the particle
 └ number of concentric layers
```

</details>

<details open>
<summary><b>🧅 1. Particle Layers</b> — sculpt the onion</summary>

Each row is one concentric shell, ordered from the centre (**L1 Core**) outward:

| Column | Meaning |
|---|---|
| **Layer** | `L1` is the core; `L2`, `L3`, … are concentric shells moving outward. The colour square matches the 3D/2D particle view. |
| **r_in → r_out (nm)** | Inner and outer radius of that shell. You only edit `r_out`; `r_in` automatically follows the previous layer's `r_out` (with monotonic safety checks so layers never overlap). |
| **Tg (°C)** | Glass-transition temperature of the polymer in that layer. |
| **wp_init / wp_end** | Polymer weight fraction at the start and end of the conversion window (e.g., `0.80` = 80% polymer, 20% monomer). |
| **D_rad (nm²/s)** | Live diffusivity preview for an initial `z₀`-mer in this layer, paired with a 🟢 **Rubbery** or 🔴 **Glassy** pill. |
| `÷` / `×` | Split a layer cleanly into two shells at its midpoint radius, or remove it. |

**Toolbar shortcuts:**

- **+ Add Outer Shell:** appends a 6 nm outer shell copying the previous shell's `Tg` and `wp`.
- **Generate N Shells…:** auto-builds 1–20 shells from a Core radius, Total radius, and spacing mode—**Equal Volume** (outer shells get thinner so every shell holds the same polymer volume, matching emulsion synthesis stages!) or **Equal Thickness** (uniform `Δr`).
- **Cycle Paper Tg:** applies the reference alternating `25.4 / 45.1 / 102.1 °C` pattern across all shells in one click.
- **Batch Set All Wp / Tg:** stamps one `wp_init` or `Tg` across every layer at once.

</details>

<details>
<summary><b>🔥 2. Reaction &amp; Polymer Kinetics</b> — set the reactor</summary>

| Setting | Plain-English meaning |
|---|---|
| **Reaction T (°C)** | Reactor temperature. Raising `T` softens layers (turning glassy barriers rubbery) and speeds up monomer addition. |
| **Wp Start t / Wp End t (s)** | Time window over which each layer's `wp` ramps linearly from `wp_init` to `wp_end` as monomer is consumed. |
| **Monomer Propagation Coupling** | **Per-Layer Local Wp:** radical growth rate uses the `wp(t)` of whichever layer the radical is currently inside. **Global Outer-Layer Wp:** uses only the outer layer's `wp(t)` schedule (matches legacy single-schedule models). |
| **Fox Equation** (checkbox) | Dynamically lowers each layer's effective `Tg` based on how much liquid monomer (`1 − wp`) is dissolved inside it. |
| **Advanced: Monomer Tg, Mw, kp A, kp Ea** | Monomer glass-transition temperature (used by Fox equation), molecular weight (`g/mol`), and Arrhenius parameters (`kp = A·exp(−Ea/RT)`). Defaults match typical acrylic monomer kinetics. |

</details>

<details>
<summary><b>🎲 3. Radical &amp; Monte Carlo Setup</b> — configure the random walk</summary>

| Setting | Options &amp; meaning |
|---|---|
| **Number of Radicals (N)** | Ensemble size (`1–50,000`). Larger `N` reduces statistical noise in histograms and quantiles. |
| **Radical Radius (nm)** | Physical exclusion radius of the radical; it reflects at `R_particle − r_rad`. |
| **Initial Chain (z-mer₀)** | Starting oligomer length in monomer units when entering the particle (typically `3–5`). |
| **Propagation Steps** | Number of monomer additions simulated (`z_final = z₀ + steps`), which also determines the total simulated time `T`. |
| **Time Step (τ) Mode** | **Fixed Step Count:** divides `T` into `N_steps` equal steps. **Adaptive Max Step Size:** automatically picks `τ` so 90% of 3D steps stay shorter than your target `Max Step Length (nm)`. |
| **Initial Radical Location** | **Random on Outer Surface** (standard emulsion entry) · **Single Surface Point `(-R, 0, 0)`** (creates a directional 3D plume) · **Uniform Throughout Particle** · **Custom Radial Shell `r₀`**. |
| **Outer Wall Boundary** | When a radical hits the particle surface: **Random Gaussian Bounce** (inward thermal resample) · **Random Isotropic Direction** · **Specular Mirror Reflection** (angle in = angle out). |
| **Random Walk Step Rule** | **3D Gaussian Brownian** (standard diffusion) · **Constant RMS Speed** (fixed speed, random direction each step) · **Ballistic Between Collisions** (keeps direction until hitting the outer wall). |
| **Random Seed** | `0` uses a fresh random seed every run; any positive integer makes runs 100% repeatable. |

</details>

### ➡️ Right Workspace: KPI strip & 4 live panels

Across the top sit **5 KPI summary cards**:

| Card | What it tells you at a glance |
|---|---|
| **Particle Architecture** | Outer radius `R` (nm) and total number of concentric layers. |
| **Total Reaction Time (T)** | Physical time required for the reference propagation steps, plus step count and time step `τ`. |
| **Median Deepest Radius** | Half of all radicals penetrated closer to the centre (`r = 0`) than this distance. **Smaller number = deeper penetration.** `IQR` is the middle 50% spread (25th–75th percentile). |
| **Core (Layer 1) Reach** | Percentage of radicals that entered Layer 1 at least once, plus the mean final chain length (`z-mer`). |
| **Compute Performance** | Exact solve time in milliseconds and which backend ran it (Julia thread count vs. Browser JS). |

---

## 🎨 Custom configurations (the fun part)

Everything in the UI is built around rapid experimentation: sculpt a particle, test a hypothesis in 45 milliseconds, save the winners, and export reproducible scripts.

![Illustration of the three custom-config steps: design layers, save and sync presets, export](assets/custom_config_workflow.svg)

<sub>Overview of the three-stage custom configuration workflow: design → save &amp; dual-sync → export.</sub>

1. **Design freely:** Start from any built-in preset or open **Generate N Shells…**, then adjust individual radii, `Tg`, and `wp` values. Every edit updates the radial diffusivity profile and particle colours instantaneously.
2. **Save & iterate safely:**
   - The **Current Config** card flips from 🟢 `Saved / Active` to 🟡 `Modified` whenever you change a parameter, so you always know if your latest tweak has been saved.
   - Type a descriptive name and click **+ Save Config** (saving with an existing name updates it in place, or click `↻` on any `SAVED` card to overwrite it with your current tweaks).
   - **Dual-sync storage:** Custom presets are automatically saved both to **`ui/saved_presets.json`** on disk (git-ignored so your personal lab setups stay private) and to your browser's **`localStorage`** (so they stay available offline and merge automatically when you reconnect to the Julia server).

<a id="-exports"></a>

3. **Share & reproduce anywhere:**

| Button | File produced | Best used for |
|---|---|---|
| **Save Config** | `particle_config.json` | Sharing an exact setup with teammates (re-import anytime via **Load Config**). |
| **Export .jl** | `custom_particle_sim.jl` | Running headless parameter sweeps, batch jobs, or cluster runs with `julia --project=. --threads=auto`. |
| **Export CSV** | `particle_radical_results.csv` | Downstream plotting in Python, R, MATLAB, or Excel (`radical_id, deepest_radius_nm, final_radius_nm, deepest_layer, final_zmer`). |

---

## 🔍 How to read every plot

Each of the 4 dashboard panels has **view toggle buttons** in its top-right corner—giving **12 distinct views** in total. The hero screenshot at the top shows the 4 default views; the two live screenshots below show the remaining 8 views in action!

### Alternate views in action: Mid-Shell Glassy Barrier (`wall_exp_mid_glassy`)

![Live Web UI showing 2D Slice colored by log10D, Layer Tg with reaction temperature line, Depth vs Time quantile fan, and RMS Velocity check](assets/ui_alternate_plots.png)

<sub>Live Web UI on the 6-layer <i>Mid-Shell Glassy Barrier</i> preset (80 °C, <code>L4</code> has <code>Tg = 102.1 °C</code> and <code>wp = 0.88</code>, creating an <b>870×</b> diffusivity drop): <b>2D Slice</b> (radicals clustering along the purple glassy ring), <b>Layer Tg (°C)</b> (green dashed <code>T_rxn = 80°C</code> line), <b>Depth vs Time</b> (quantile fan), and <b>RMS Velocity</b> (cyan simulated dots landing right inside the amber theoretical rings).</sub>

### Remaining views in action: 3D Single-Point Entry Plume (`single_entry_plume`)

![Live Web UI showing 3D Orbit single entry plume bursting from (-R,0,0), Layer Wp profile, Layer Reach percent, and Radial Dwell distribution](assets/ui_plume_reach_dwell.png)

<sub>Live Web UI on the 4-layer <i>3D Plume</i> preset paused early at <code>t = 245 µs</code>: <b>3D Orbit</b> (radicals fanning out from the single entry point <code>(-R, 0, 0)</code> on the left), <b>Layer Wp</b>, <b>Layer Reach %</b>, and <b>Radial Dwell (nm)</b> (note the huge green dwell-time mountain inside the semi-glassy shell at <code>r = 52–61 nm</code>!).</sub>

---

### Panel-by-panel breakdown

#### Panel 1: Multi-Layer Particle & Radical Trajectories
**Views:** `3D Orbit` / `2D Slice` · **Colouring:** `By Tg` / `By log₁₀D`

- **Rings** mark shell boundaries; **white dots** are sampled radicals (~65 trajectories) and faint **trails** show their recent paths.
- **3D Orbit:** click-and-drag to rotate the sphere in 3D, scroll to zoom.
- **2D Slice:** maps every radical onto a cross-section while preserving its **exact 3D distance `r` from the centre**—making it easy to spot radicals stalling inside a barrier ring (as in the 2D screenshot above).
- **Timeline bar:** pause (`⏸`), drag the scrubber to inspect any instant from `t = 0` to `T`, toggle `Trails`, and read live `t` and mean chain length `z`.

**`By Tg` colour scale** (comparing each layer's effective `Tg` against `T_rxn`):

| Colour | Condition | Physical meaning |
|---|---|---|
| 🟢 Emerald | `Tg` > 28 °C below `T_rxn` | Soft, rubbery — very fast diffusion |
| 🔵 Cyan | `Tg` up to 28 °C below `T_rxn` | Intermediate rubbery |
| 🟠 Amber | `Tg` up to 15 °C above `T_rxn` | Mildly glassy — noticeable slowdown |
| 🔴 Rose | `Tg` > 15 °C above `T_rxn` | Strong glassy barrier |

`By log₁₀D` switches to a continuous speed gradient from 🔴 slow (`≤ 10² nm²/s`) through 🟣 moderate to 🔵 fast (`≥ 10⁷ nm²/s`).

#### Panel 2: Live Radial Profile (`log₁₀ D_rad` / `Layer Tg` / `Layer Wp`)
Think of this as slicing the particle from **centre (`r = 0`, left)** to **outer surface (`r = R`, right)**:

- **Solid cyan line:** initial state (`t = 0`, chain length `z₀`).
- **Dashed amber line:** preview of the later reaction state (longer chain `z₀ + n_prop_steps` and higher conversion).
- **`log₁₀ D_rad`:** a vertical drop is a **diffusion cliff**. Because the axis is base-10 log, a drop of `1` = **10× slower**, `2` = **100× slower**, `3` = **1,000× slower**. Check **`Init Max/Min D ratio`** in the bottom-right corner for the exact contrast factor!
- **`Layer Tg (°C)`:** draws a **green dashed `T_rxn` line**—any shell rising above that line is glassy.
- **`Layer Wp`:** shows each layer's initial polymer weight fraction (`wp_init`, cyan) vs. end target (`wp_end`, amber).

#### Panel 3: Radical Penetration Depth Analysis
- **`Deepest Histogram`:** blue bars show each radical's **closest approach to the centre (`minDepth`)**; the amber overlay curve shows where radicals happened to be at the final instant `t = T`. Bars shifted **left (toward 0 nm)** mean deeper penetration into the core.
- **`Depth vs Time`:** a quantile fan chart tracking inward progress from `r = R` (top) down toward `r = 0` (bottom). The bold cyan line is the **median (50%)**, the dark band is the **IQR (25%–75%)**, the light band is **5%–95%**, and dashed horizontal lines mark layer boundaries. A plateau along a boundary means that shell is blocking inward movement.
- **`Layer Reach %`:** blue bars = cumulative % of radicals that penetrated *into or past* Layer `L`; green bars = exact % whose deepest point stopped inside Layer `L`.

#### Panel 4: Residence Duration & Velocity Diagnostics
- **`Layer Dwell (s)`:** mean time one radical spends inside each layer (`L1`–`L_n`). Glassy barriers and thick cores naturally accumulate longer dwell times.
- **`Radial Dwell (nm)`:** finer 1-nm radial bins—great for spotting radicals piling up right inside a thin glassy shell (like the green spike at `52–61 nm` in the Plume screenshot above!).
- **`RMS Velocity`:** a built-in **physics verification chart**. Amber open rings show the theoretical Einstein–Smoluchowski 3D step velocity `√(6D / τ)` for `z = z₀` in each layer; cyan filled dots show the actual RMS velocity measured from the Monte Carlo simulation. **When every cyan dot sits bulls-eye inside its amber ring, your simulation step physics is numerically verified!**

### Quick visual decoder

![Annotated examples of the 2D slice plume, the depth-vs-time fan chart with a glassy wall, and the RMS velocity check](assets/visual_plot_decoder.svg)

<sub>Annotated cheat sheet built from real simulation outputs of the <i>Single Entry Plume</i> and <i>Mid-Shell Glassy Wall</i> presets.</sub>

---

## 🎯 Practical tips: choosing your settings

Not sure which knob to turn? Use this quick guide:

| Goal or question | Recommended setting |
|---|---|
| **Fast interactive tweaking (`final_r`, dwell, barrier checks)** | `N = 500–1,000` radicals, `N_steps = 1,000` (~45 ms on Julia). |
| **Smooth publication histograms & quantiles** | `N = 5,000–25,000` radicals on the Julia engine (~0.2–1.1 s). |
| **Quantitative `minDepth` near the particle core** | Switch `Time Step (τ) Mode` to **Adaptive Max Step Size** (e.g., `max_step_nm = 5–15 nm`) or raise `N_steps` (`10,000–100,000` on Julia) so the RMS step length `ℓ₀` is smaller than the radial accuracy you need. |
| **Very thin barrier shells (1–3 nm)** | Use **Adaptive Max Step Size** or higher `N_steps`, then confirm cyan dots sit inside amber rings in **RMS Velocity**. |
| **My `Tg` values are dry polymer `Tg` (no monomer)** | Check **Plasticize layer Tg(wp) dynamically via Fox Equation** so dissolved monomer (`1 − wp`) softens each layer automatically. Leave unchecked if your `Tg` values already match fixed-`Tg` literature setups. |
| **Layers have very different `wp_init` values** | Keep **Per-Layer Local Wp** selected so a radical entering a monomer-poor core (`wp = 0.92`) grows more slowly than one in a swollen outer shell (`wp = 0.72`). |
| **Exact reproducible figures for a paper** | Set **Random Seed** to any non-zero integer (e.g., `42`), then click **Save Config** or **Export .jl**. |

### 📏 Time-Step Accuracy: Why Lower `N_steps` Overestimates `minDepth`

Every Monte Carlo step advances a radical along a straight 3D chord of typical RMS length $\ell_{\text{step}} = \sqrt{6 D_{\text{rad}} \tau}$ and records the closest point along that chord to the centre (`r = 0`).

- **Final position (`final_r`) and layer dwell times** converge quickly (already accurate around `N_steps = 1,000`).
- **Deepest penetration (`minDepth`) is sensitive to step size:** when `N_steps` is too low, each straight chord is longer than the distance to the origin and skips over sub-step Brownian excursions that dip closer to `r = 0`—**causing `minDepth` to be systematically overestimated** (less penetration than true continuous 3D Brownian motion).

Measured convergence on the default 10-layer preset (`N = 10,000` radicals, 16-thread Julia):

| `N_steps` | Time step `τ` | Init RMS step `ℓ₀` | `minDepth` Median | `final_r` Median | Core (L1) Dwell | Runtime (16T Julia) |
|---:|---:|---:|---:|---:|---:|---:|
| **10** | 2.70 ms | ~533 nm | **26.64 nm** *(large bias)* | 70.01 nm | 3.99 ms | 57 ms |
| **1,000** | 27.0 µs | ~53.3 nm | **8.27 nm** | 66.90 nm | 4.97 ms | 0.40 s |
| **100,000** | 0.27 µs | ~5.3 nm | **3.88 nm** *(near 3D limit)* | 65.96 nm | 5.15 ms | 17.2 s |

*(Because 3D Brownian motion is transient, `minDepth` does **not** shrink to 0 forever—it converges to a finite physical limit once `ℓ₀` becomes small relative to `minDepth`.)*

### 🧭 Choosing `Fixed Step Count` vs. `Adaptive Max Step Size` & Overriding the 50,000-Step Cap

- **Fixed Step Count (`T / N_steps`):** Best for fast, predictable runtimes when exploring trends, final positions, and dwell times. Watch the live **step resolution readout** right underneath the input (`ℓ₀ ≈ ... nm`) to see how coarse or fine your chords are.
- **Adaptive Max Step Size (`max_step_nm`):** Automatically computes $\tau$ so that **90% of initial 3D steps stay shorter than your chosen `max_step_nm`**. Note that required steps scale quadratically ($N_{\text{steps}} \propto 1 / \text{max\_step\_nm}^2$), so halving `max_step_nm` requires **4×** more steps.
- **No silent clamping — interactive override prompt:** Whenever your setup (in either mode) requires more than the default **50,000-step** safety cap, the Web UI pops up a confirmation dialog comparing the **spatial step resolution (`ℓ₀`)** and **estimated completion time** for both **Capped (50,000)** and **Full Override**, letting you decide based on your accuracy needs and compute budget. In headless Julia scripts, pass `allow_step_override = true` in `SimConfig` to run above 50,000 steps without clamping.

---

## 📖 Glossary: what does all this notation mean?

| Symbol / term | Pronounced | Plain-English meaning |
|---|---|---|
| **Radical** | | A growing polymer chain with a reactive end—the "walker" being tracked in 3D. |
| **Latex particle** | | A microscopic polymer sphere (~50–500 nm across) suspended in water, as in emulsion paints and coatings. |
| **nm** | nanometre | One billionth of a metre (`10⁻⁹ m`). A human hair is roughly 80,000 nm wide. |
| **R, r** | | `R` (or `R_particle`) is the particle's outer radius; `r` is any radial distance from the centre (`r = 0`). |
| **Tg** | "T-g" | **Glass-transition temperature.** Below `Tg`, a polymer is rigid and glassy; above `Tg`, soft and rubbery. |
| **T_rxn** | | Reaction (reactor) temperature in °C. |
| **ΔT** | "delta T" | `T_rxn − Tg`. Positive = rubbery (fast); negative = glassy (slow). |
| **wp** | "w-p" | **Polymer weight fraction:** share of a layer's mass that is polymer (`0.80` = 80% polymer, 20% liquid monomer). As `wp → 1`, monomer runs out and the layer hardens. |
| **Monomer** | | Small reactive molecule that radicals add one by one to grow longer. |
| **z-mer, z₀** | | Polymer chain length in monomer units. Starts at `z₀` and increments by `+1` on every propagation event. |
| **Propagation** | | One chain-growth reaction step (radical + monomer → longer radical). |
| **kp, A, Ea** | | Propagation rate constant from the Arrhenius law `kp = A·exp(−Ea / RT)`. Higher temperature speeds up growth. |
| **D_mon** | | Monomer self-diffusion coefficient from a 4-regime piecewise-linear free-volume model of `(wp, ΔT)`. |
| **D_rad** | "D-rad" | Radical diffusion coefficient (`nm²/s`): `D_mon / z^(0.5 + 1.75·wp)`. Longer chains and higher `wp` both slow it down sharply. |
| **log₁₀ D** | "log D" | Base-10 logarithm of diffusivity. `log₁₀ D = 7` means `10,000,000 nm²/s`; every drop of `1` means **10× slower**. |
| **Diffusion cliff** | | A steep multi-order-of-magnitude drop in `D_rad` at a glassy shell boundary. |
| **Fox equation** | | Mixing rule for monomer-plasticized `Tg` (in Kelvin): `1/Tg_eff = wp/Tg_polymer + (1−wp)/Tg_monomer`. |
| **Monte Carlo** | | Running thousands of randomized 3D trajectories and measuring their ensemble statistics. |
| **Brownian motion** | | Random thermal jiggling caused by molecular collisions. |
| **τ** | "tau" | Discrete simulation time step (`T / N_steps`). |
| **T** (total time) | | Simulated time needed for a chain to complete `n_prop_steps` monomer additions (outer-layer reference schedule). |
| **minDepth** | | Closest distance from the centre (`r = 0`) that a radical reached at any point during the run. |
| **Median / IQR** | | **Median** = middle value (50% deeper, 50% shallower). **IQR** = interquartile range (25th to 75th percentile). |
| **Quantile (5%, 95%)** | | Value below which 5% (or 95%) of radicals fall—defines the outer edges of the fan chart. |
| **Dwell / residence time** | | Average time a radical spends inside a specific layer or 1-nm radial ring. |
| **RMS velocity** | | Root-mean-square speed across random 3D steps. |
| **√(6D / τ)** | | Theoretical 3D Brownian RMS step speed over time step `τ`. Used in Panel 4 to verify the physics engine. |
| **Specular reflection** | | Mirror-like bounce off the outer particle wall (angle in = angle out). |

---

## 🧪 Built-in presets & 3 quick experiments

| Preset | Layers | What it demonstrates |
|---|:-:|---|
| **Paper: 10-Layer Alternating Tg (82.88 nm)** | 10 | Equal-volume shells cycling `25.4 / 45.1 / 102.1 °C`—repeated soft–hard banding from the reference study. |
| **Paper: Core + High-Tg Glassy Shell** | 2 | Classic core–shell barrier: a soft rubbery core wrapped in a high-`wp` (`0.887`), `102.1 °C` glassy shell. |
| **Wall Study: Mid-Shell Glassy Barrier** | 6 | A single `102.1 °C`, `wp = 0.88` glassy wall buried mid-particle at 80 °C (`870×` diffusivity drop). |
| **Multi-Layer Per-Layer Wp & Tg Gradient** | 5 | Smooth gradient from a dense, high-`Tg` core (`95 °C, wp 0.92`) to a swollen soft outer shell (`18 °C, wp 0.72`), with the **Fox Equation** enabled. |
| **3D Plume: Single Surface Entry Point** | 4 | All 400 radicals enter at a single spot `(-R, 0, 0)` and spread inward as a 3D plume—great with the timeline scrubber! |
| **Baseline: 1-Layer Homogeneous Particle** | 1 | Uniform control particle (`R = 75 nm`, `Tg = 35 °C`) to compare against layered designs. |

### 🔬 Try these 3 quick experiments (takes 2 minutes!)

1. **Melt a glassy wall live:** Load *Paper: Core + High-Tg Glassy Shell* (`70 °C`) and note the huge drop in `log₁₀ D_rad` at `r = 51 nm`. Now change **Reaction T** from `70` → `110 °C`—watch the red **Glassy** badge flip to green **Rubbery** and the diffusivity cliff collapse right before you hit Run!
2. **Scrub a 3D entry plume:** Load *3D Plume: Single Surface Entry Point*, click `⏸ Pause`, drag the timeline slider all the way left, and slowly scrub forward. Then switch Panel 4 to **Radial Dwell (nm)** to see radicals accumulating inside the semi-glassy shell (`52–61 nm`).
3. **Build & benchmark your own barrier:** Click **Generate N Shells…** (`5` layers, `Equal Volume`), make Shell 3 a glassy wall (`Tg = 105 °C`, `wp_init = 0.90`), save it with **+ Save Config**, set `N = 5000`, and run once on **Auto (Julia)** vs. once on **Browser JS** to see the ~20× speedup firsthand.

---

## 🧑‍💻 Scripting without the UI

The physics engine is a clean, standalone Julia module—use it directly in scripts, notebooks, or parameter sweeps (or click **Export .jl** in the UI to auto-generate a ready-to-run script for your active setup):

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
    prop_mode       = :local,   # :local (per-layer Wp) or :global (outer-layer Wp)
    tau_mode        = :fixed_steps, # or :adaptive_step with max_step_nm = 10.0
    n_time_steps    = 1000,
    allow_step_override = false, # set true to exceed the default 50,000-step safety cap
    seed            = 42,       # deterministic reproducibility
)

res = run_simulation(cfg)
println("Runtime: ", round(res.elapsed_ms, digits = 2), " ms on ", res.threads_used, " threads")
println("Median deepest radius: ", round(res.frame_depth_quantiles[3, end], digits = 2), " nm")
```

Run with `julia --project=. --threads=auto my_script.jl`. *(Tip: omitting `--threads=auto` runs Julia on 1 thread only.)*

---

## 📁 Repository structure

```text
particle_simulation_v2/
├── .github/workflows/
│   └── pages.yml           # 🚀 Auto-deploys the Live Demo to GitHub Pages
├── code/
│   └── fastSim.jl          # 🧠 Physics engine: geometry, diffusion model, multi-threaded Monte Carlo
├── ui/
│   ├── server.jl           # 🌐 Zero-dependency local HTTP server + JSON API
│   ├── json_utils.jl       # 🔤 Hand-written RFC 8259 JSON parser/serializer
│   ├── index.html          # 🖼️ Dashboard layout
│   ├── styles.css          # 🎨 Dark scientific theme
│   ├── app.js              # 🎛️ UI state, presets manager, 3D/2D canvas & chart renderers
│   └── sim_fallback.js     # 🌍 Standalone browser JS port of the 3D physics engine
├── assets/                 # 📸 Live UI screenshots & annotated workflow/plot visuals
├── Project.toml            # 📦 Julia project dependencies (standard library only)
├── install.bat / .sh / .jl # 🛠️ One-click installers + engine self-test
├── run_ui.bat              # ▶️ Windows launcher (--project=. --threads=auto)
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
    A -.->|"no server? automatic fallback"| J["sim_fallback.js"]
    A <-->|"GET/POST /api/presets"| P[("ui/saved_presets.json")]
    A <--> L[("browser localStorage")]
```

---

## 📖 Citation

If you use this simulator in your research, please cite our paper: **[arXiv:2612.47145](https://arxiv.org/abs/2612.47145)**.

```bibtex
@misc{hau2026particle,
  title         = {High-Performance 3D Monte Carlo Reaction--Diffusion Simulation of Oligomeric Radicals in Multi-Layer Concentric Polymer Latex Particles},
  author        = {Jia Lin Hau},
  year          = {2026},
  eprint        = {2612.47145},
  archivePrefix = {arXiv},
  primaryClass  = {cond-mat.soft},
  url           = {https://arxiv.org/abs/2612.47145}
}
```

---

## ❓ FAQ & troubleshooting

<details>
<summary><b>The badge says "Browser JS Engine (Standalone)". Why isn't Julia being used?</b></summary>

The page couldn't reach the local Julia server. Make sure `run_ui.bat` (or `julia --project=. --threads=auto ui/server.jl`) is running, open the `http://127.0.0.1:8088` URL printed in the terminal (rather than opening `index.html` as a file), and keep the header **Engine** dropdown set to *Auto*.
</details>

<details>
<summary><b>Julia only reports 1 thread.</b></summary>

Launch Julia with `--threads=auto` (both `run_ui.bat` and `install.bat` already do this), or set the environment variable `JULIA_NUM_THREADS=auto`.
</details>

<details>
<summary><b>The first run after starting the server feels slower than later runs.</b></summary>

That is Julia's one-time JIT compilation. `ui/server.jl` runs a fast warmup simulation at startup so the first UI run is already near full speed; subsequent runs reuse the compiled native code.
</details>

<details>
<summary><b>Where are my saved custom configs stored?</b></summary>

In two places: `ui/saved_presets.json` on disk (managed by the Julia server and ignored by Git) and your browser's `localStorage` under `particleSim_customPresets_v1`. Click **Save Config** to download a portable `.json` file you can share or version-control.
</details>

<details>
<summary><b>Port 8088 is already in use.</b></summary>

The server automatically scans `8088` through `8103` and prints the bound URL in your terminal. You can also specify a port explicitly with `julia --project=. --threads=auto ui/server.jl --port=9000`.
</details>

---

<div align="center">

Released under the [MIT License](LICENSE) · Made with 🟣 Julia, 🌐 vanilla JS, and many random walks.

</div>
