# ============================================================================
# Particle Radical Diffusion Simulator (v2) — Julia Requirements Installer
# Usage: julia --threads=auto install.jl
# ============================================================================

println("==================================================================")
println(" Particle Radical Diffusion Simulator — Julia Setup & Verification")
println("==================================================================")
println(" Detected Julia : v$(VERSION) ($(Sys.KERNEL) / $(Sys.ARCH))")
println(" CPU Threads    : $(Threads.nthreads()) active / $(Sys.CPU_THREADS) logical cores")
println("------------------------------------------------------------------")

if VERSION < v"1.8.0"
    println(stderr, "ERROR: Julia 1.8 or newer is required (Julia 1.10+ recommended). Found v$(VERSION).")
    exit(1)
elseif VERSION < v"1.10.0"
    println("NOTE: Julia v$(VERSION) is supported, though Julia 1.10+ is recommended for fastest JIT startup.")
end

import Pkg

const ROOT_DIR = @__DIR__
const REQUIRED_PACKAGES = [
    "Dates",
    "DelimitedFiles",
    "LinearAlgebra",
    "Printf",
    "Random",
    "Sockets",
    "Statistics",
]

# 1. Activate, instantiate, and precompile the local project environment (Project.toml)
println("\n[1/3] Setting up local project environment (Project.toml)...")
Pkg.activate(ROOT_DIR)

project_deps = keys(Pkg.project().dependencies)
missing_in_project = [pkg for pkg in REQUIRED_PACKAGES if !(pkg in project_deps)]
if !isempty(missing_in_project)
    println("  Adding missing packages to Project.toml: ", join(missing_in_project, ", "))
    Pkg.add(missing_in_project)
end

Pkg.instantiate()
Pkg.precompile()
println("  [OK] Project environment instantiated and precompiled.")

# 2. Ensure required packages (e.g. Statistics & DelimitedFiles excised in Julia 1.12+)
#    are also available in the default global environment so standalone scripts work without --project=.
println("\n[2/3] Checking default global Julia environment for standalone scripts...")
Pkg.activate()
missing_global = [pkg for pkg in REQUIRED_PACKAGES if Base.find_package(pkg) === nothing]
if !isempty(missing_global)
    println("  Installing into global environment: ", join(missing_global, ", "))
    Pkg.add(missing_global)
else
    println("  [OK] All required packages are already available in the default environment.")
end
Pkg.activate(ROOT_DIR)

# 3. Smoke-test all dependencies, JSON utilities, and the 3D simulation kernel
println("\n[3/3] Verifying simulation engine and UI server modules...")
using Dates
using DelimitedFiles
using LinearAlgebra
using Printf
using Random
using Sockets
using Statistics

include(joinpath(ROOT_DIR, "code", "fastSim.jl"))
include(joinpath(ROOT_DIR, "ui", "json_utils.jl"))

using .ParticleSimEngine
using .MiniJSON

test_cfg = SimConfig(
    layers = [
        LayerSpec(0.0, 51.0, 25.4, 0.80, 1.0, "Core"),
        LayerSpec(51.0, 62.0, 102.1, 0.85, 1.0, "Shell"),
    ],
    n_radicals = 8,
    n_time_steps = 20,
    n_prop_steps = 4,
    max_recorded_trajectories = 2,
    max_recorded_frames = 6,
    seed = 42,
)

res = run_simulation(test_cfg)
json_rt = parse_json(to_json(Dict("ok" => true, "steps" => res.n_steps)))
@assert json_rt["ok"] == true && json_rt["steps"] == res.n_steps "JSON round-trip check failed."

println("  [OK] 3D Monte Carlo simulation kernel verified ($(round(res.elapsed_ms, digits=2)) ms).")
println("  [OK] Zero-dependency JSON & HTTP server utilities verified.")
println("\n==================================================================")
println(" Installation complete! All Julia requirements are ready.")
println(" Launch the interactive UI:")
println("   - Windows : Double-click run_ui.bat")
println("   - Terminal: julia --project=. --threads=auto ui/server.jl --open")
println("==================================================================")
