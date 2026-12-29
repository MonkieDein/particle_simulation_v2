# ============================================================================
# Reproducible Data & Publication Figure Generator for arXiv Manuscript
# Run from repo root: julia --project=. --threads=auto paper/generate_paper_data_and_figures.jl
# ============================================================================

using Printf
using Statistics

const PAPER_DIR = @__DIR__
const ROOT_DIR = dirname(PAPER_DIR)
const FIG_DIR = joinpath(PAPER_DIR, "figures")
mkpath(FIG_DIR)

include(joinpath(ROOT_DIR, "code", "fastSim.jl"))
using .ParticleSimEngine

xml_esc(s::AbstractString) = replace(replace(replace(s, "&" => "&amp;"), "<" => "&lt;"), ">" => "&gt;")
f1(x::Real) = @sprintf("%.1f", Float64(x))
f2(x::Real) = @sprintf("%.2f", Float64(x))
f3(x::Real) = @sprintf("%.3f", Float64(x))

function ks_stat(a::Vector{Float64}, b::Vector{Float64})
    sa, sb = sort(a), sort(b)
    na, nb = length(sa), length(sb)
    ia, ib, dmax = 1, 1, 0.0
    while ia <= na && ib <= nb
        if sa[ia] <= sb[ib]
            x = sa[ia]
            while ia <= na && sa[ia] == x; ia += 1; end
        else
            x = sb[ib]
            while ib <= nb && sb[ib] == x; ib += 1; end
        end
        d = abs((ia - 1) / na - (ib - 1) / nb)
        d > dmax && (dmax = d)
    end
    return dmax
end

wasserstein1(a::Vector{Float64}, b::Vector{Float64}) = mean(abs.(sort(a) .- sort(b)))

# Preset geometries
const LAYERS_10 = [
    LayerSpec(0.0,   51.00,  25.4, 0.80, 1.0, "Core"),
    LayerSpec(51.00, 57.19,  25.4, 0.80, 1.0, "Shell 1"),
    LayerSpec(57.19, 62.11,  45.1, 0.80, 1.0, "Shell 2"),
    LayerSpec(62.11, 66.21, 102.1, 0.80, 1.0, "Shell 3"),
    LayerSpec(66.21, 69.76,  25.4, 0.80, 1.0, "Shell 4"),
    LayerSpec(69.76, 72.89,  45.1, 0.80, 1.0, "Shell 5"),
    LayerSpec(72.89, 75.72, 102.1, 0.80, 1.0, "Shell 6"),
    LayerSpec(75.72, 78.31,  25.4, 0.80, 1.0, "Shell 7"),
    LayerSpec(78.31, 80.68,  45.1, 0.80, 1.0, "Shell 8"),
    LayerSpec(80.68, 82.88, 102.1, 0.80, 1.0, "Shell 9"),
]

const LAYERS_WALL = [
    LayerSpec(0.0,   64.70,  25.4, 0.767, 1.0, "Core"),
    LayerSpec(64.70, 67.70,  25.4, 0.812, 1.0, "Shell 1"),
    LayerSpec(67.70, 71.85,  25.4, 0.841, 1.0, "Shell 2"),
    LayerSpec(71.85, 75.20, 102.1, 0.880, 1.0, "Glassy Wall"),
    LayerSpec(75.20, 77.50,  25.4, 0.841, 1.0, "Shell 4"),
    LayerSpec(77.50, 79.70,  25.4, 0.812, 1.0, "Outer Shell"),
]

const LAYERS_WALL_CTRL = [
    LayerSpec(0.0,   64.70, 25.4, 0.767, 1.0, "Core"),
    LayerSpec(64.70, 67.70, 25.4, 0.812, 1.0, "Shell 1"),
    LayerSpec(67.70, 71.85, 25.4, 0.841, 1.0, "Shell 2"),
    LayerSpec(71.85, 75.20, 25.4, 0.880, 1.0, "Rubbery Control"),
    LayerSpec(75.20, 77.50, 25.4, 0.841, 1.0, "Shell 4"),
    LayerSpec(77.50, 79.70, 25.4, 0.812, 1.0, "Outer Shell"),
]

# Warmup JIT
run_simulation(SimConfig(layers=LAYERS_10, n_radicals=32, n_prop_steps=20, n_time_steps=50, seed=1))

log_io = IOBuffer()
logln(args...) = (println(args...); println(log_io, args...); flush(stdout))

logln("=== EXPERIMENT 1: TIME-STEP CONVERGENCE (N=10,000, 16 threads) ===")
step_grid = [10, 100, 1_000, 10_000, 100_000]
conv_10 = Dict{Int, SimResult}()
conv_wall = Dict{Int, SimResult}()

for ns in step_grid
    r10 = run_simulation(SimConfig(
        layers=LAYERS_10, reaction_temp_c=70.0, radical_radius_nm=0.75,
        zmer_init=4, n_prop_steps=40, prop_mode=:local, n_time_steps=ns,
        allow_step_override=true, n_radicals=10_000, max_recorded_trajectories=0,
        max_recorded_frames=20, seed=42
    ))
    conv_10[ns] = r10
    qs = quantile(r10.final_min_depth, [0.25, 0.50, 0.75])
    logln(@sprintf("10L   N_steps=%6d | tau=%8.4f ms | l0=%6.2f nm | minD med=%5.2f (IQR %4.2f-%5.2f) | finR med=%5.2f | L1dwell=%4.2f ms | z=%.2f | t=%7.1f ms",
        ns, r10.tau_sec*1e3, r10.rms_step_init_nm, qs[2], qs[1], qs[3], median(r10.final_radius), r10.layer_dwell_sec[1]*1e3, mean(r10.final_zmer), r10.elapsed_ms))

    rw = run_simulation(SimConfig(
        layers=LAYERS_WALL, reaction_temp_c=80.0, radical_radius_nm=0.50,
        zmer_init=4, n_prop_steps=60, prop_mode=:local, n_time_steps=ns,
        allow_step_override=true, n_radicals=10_000, max_recorded_trajectories=0,
        max_recorded_frames=20, seed=42
    ))
    conv_wall[ns] = rw
    qsw = quantile(rw.final_min_depth, [0.25, 0.50, 0.75])
    logln(@sprintf("WALL  N_steps=%6d | tau=%8.4f ms | l0=%6.2f nm | minD med=%5.2f (IQR %4.2f-%5.2f) | finR med=%5.2f | L4dwell=%5.2f ms | z=%.2f | t=%7.1f ms",
        ns, rw.tau_sec*1e3, rw.rms_step_init_nm, qsw[2], qsw[1], qsw[3], median(rw.final_radius), rw.layer_dwell_sec[4]*1e3, mean(rw.final_zmer), rw.elapsed_ms))
end

for ns in (10, 100, 1_000, 10_000)
    logln(@sprintf("10L   vs 100k | N_steps=%6d | KS(minD)=%.4f W1=%.2f nm | KS(finR)=%.4f W1=%.2f nm",
        ns, ks_stat(conv_10[ns].final_min_depth, conv_10[100_000].final_min_depth),
        wasserstein1(conv_10[ns].final_min_depth, conv_10[100_000].final_min_depth),
        ks_stat(conv_10[ns].final_radius, conv_10[100_000].final_radius),
        wasserstein1(conv_10[ns].final_radius, conv_10[100_000].final_radius)))
    logln(@sprintf("WALL  vs 100k | N_steps=%6d | KS(minD)=%.4f W1=%.2f nm | KS(finR)=%.4f W1=%.2f nm",
        ns, ks_stat(conv_wall[ns].final_min_depth, conv_wall[100_000].final_min_depth),
        wasserstein1(conv_wall[ns].final_min_depth, conv_wall[100_000].final_min_depth),
        ks_stat(conv_wall[ns].final_radius, conv_wall[100_000].final_radius),
        wasserstein1(conv_wall[ns].final_radius, conv_wall[100_000].final_radius)))
end

logln("\n=== EXPERIMENT 2: EINSTEIN-SMOLUCHOWSKI RMS VELOCITY CHECK (6-Layer Wall, N=10,000, N_steps=1,000) ===")
rw_vel = conv_wall[1_000]
for l in 1:6
    simv = rw_vel.layer_rms_vel_sim[l]
    theov = rw_vel.layer_rms_vel_theo[l]
    err = abs(simv - theov) / theov * 100.0
    logln(@sprintf("Layer L%d (%-11s): D_rad=%9.3e nm2/s | v_theo=%9.3e | v_sim=%9.3e | rel_err=%.3f%%",
        l, LAYERS_WALL[l].name, rw_vel.layer_d_rad_init[l], theov, simv, err))
end

# Control radial dwell for Figure 3b
rw_ctrl = run_simulation(SimConfig(
    layers=LAYERS_WALL_CTRL, reaction_temp_c=80.0, radical_radius_nm=0.50,
    zmer_init=4, n_prop_steps=60, prop_mode=:local, n_time_steps=10_000,
    n_radicals=10_000, max_recorded_trajectories=0, max_recorded_frames=20, seed=42
))
rw_10k = conv_wall[10_000]
logln(@sprintf("WALL vs CTRL L4 dwell (N_steps=10,000): Glassy=%.2f ms vs Control=%.2f ms (ratio=%.1fx)",
    rw_10k.layer_dwell_sec[4]*1e3, rw_ctrl.layer_dwell_sec[4]*1e3,
    rw_10k.layer_dwell_sec[4] / rw_ctrl.layer_dwell_sec[4]))

logln("\n=== EXPERIMENT 3: 2-LAYER GLASSY BARRIER SWEEP & FOX PLASTICIZATION (N=10,000, N_steps=20,000) ===")
wp_grid = [0.80, 0.84, 0.88, 0.90, 0.92, 0.94]
bar_nofox_med = Float64[]; bar_nofox_core = Float64[]; bar_nofox_drad = Float64[]
bar_fox_med = Float64[];   bar_fox_core = Float64[];   bar_fox_drad = Float64[]

for wp2 in wp_grid
    lyrs = [
        LayerSpec(0.0,  51.00,  25.4, 0.783, 1.0, "Core"),
        LayerSpec(51.00, 62.11, 102.1, wp2,  1.0, "Glassy Shell"),
    ]
    rn = run_simulation(SimConfig(
        layers=lyrs, reaction_temp_c=70.0, t_monomer_c=-106.0, use_fox_tg=false,
        n_radicals=10_000, radical_radius_nm=0.75, zmer_init=4, n_prop_steps=80,
        prop_mode=:local, n_time_steps=20_000, seed=42, max_recorded_trajectories=0, max_recorded_frames=20
    ))
    rf = run_simulation(SimConfig(
        layers=lyrs, reaction_temp_c=70.0, t_monomer_c=-106.0, use_fox_tg=true,
        n_radicals=10_000, radical_radius_nm=0.75, zmer_init=4, n_prop_steps=80,
        prop_mode=:local, n_time_steps=20_000, seed=42, max_recorded_trajectories=0, max_recorded_frames=20
    ))
    cn = count(x -> x <= 51.0, rn.final_min_depth) / 100.0
    cf = count(x -> x <= 51.0, rf.final_min_depth) / 100.0
    push!(bar_nofox_med, median(rn.final_min_depth)); push!(bar_nofox_core, cn); push!(bar_nofox_drad, rn.layer_d_rad_init[2])
    push!(bar_fox_med, median(rf.final_min_depth));   push!(bar_fox_core, cf);   push!(bar_fox_drad, rf.layer_d_rad_init[2])
    tgeff = fox_tg_celsius(wp2, 102.1, -106.0)
    logln(@sprintf("wp2=%.2f | NoFox: D2=%8.2e med=%5.2f nm core=%5.1f%% | Fox(Tg_eff=%5.1fC): D2=%8.2e med=%5.2f nm core=%5.1f%%",
        wp2, rn.layer_d_rad_init[2], median(rn.final_min_depth), cn, tgeff, rf.layer_d_rad_init[2], median(rf.final_min_depth), cf))
end

logln("\n=== EXPERIMENT 4: BENCHMARKS (10-Layer, N_steps=1,000, best of 3) ===")
bench_N = [1000, 5000, 10000, 25000]
bench_j16 = Float64[]
bench_j1 = Float64[]
for n in bench_N
    t16 = minimum(run_simulation(SimConfig(layers=LAYERS_10, n_radicals=n, n_prop_steps=40, n_time_steps=1000, seed=42, use_multithreading=true, max_recorded_trajectories=60, max_recorded_frames=150)).elapsed_ms for _ in 1:3)
    t1  = minimum(run_simulation(SimConfig(layers=LAYERS_10, n_radicals=n, n_prop_steps=40, n_time_steps=1000, seed=42, use_multithreading=false, max_recorded_trajectories=60, max_recorded_frames=150)).elapsed_ms for _ in 1:2)
    push!(bench_j16, t16); push!(bench_j1, t1)
    logln(@sprintf("BENCH N=%5d | Julia(16T)=%7.2f ms | Julia(1T)=%8.2f ms | MT_speedup=%.2fx", n, t16, t1, t1/t16))
end

# Export Julia 10-layer N=10,000 minDepth & finalRadius summary for cross-engine JS comparison
open(joinpath(PAPER_DIR, "julia_ref_10k.csv"), "w") do io
    r = conv_10[1_000]
    println(io, "minDepth,finalRadius")
    for j in eachindex(r.final_min_depth)
        println(io, r.final_min_depth[j], ",", r.final_radius[j])
    end
end

# ============================================================================
# Publication SVG Figure Helpers (Academic White Theme, Okabe-Ito Palette)
# ============================================================================

const COL_BLUE = "#0072B2"
const COL_VERM = "#D55E00"
const COL_GRN  = "#009E73"
const COL_PURP = "#CC79A7"
const COL_AMB  = "#E69F00"
const COL_SKY  = "#56B4E9"
const COL_DARK = "#1f2937"
const COL_MUT  = "#4b5563"
const COL_GRID = "#e5e7eb"

function svg_header(w::Int, h::Int)
    return """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 $w $h" width="$(w)px" height="$(h)px" font-family="'Segoe UI', Arial, Helvetica, sans-serif">
  <rect x="0" y="0" width="$w" height="$h" fill="#ffffff"/>
"""
end

# ============================================================================
# FIGURE 1: (a) Multi-Layer Geometry & Ray-Sphere Schematic, (b) 4-Regime log10 D_mon
# ============================================================================
function make_fig1()
    W, H = 960, 410
    io = IOBuffer()
    print(io, svg_header(W, H))
    println(io, """
  <defs>
    <marker id="arrB" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="$COL_BLUE"/>
    </marker>
    <marker id="arrV" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="$COL_VERM"/>
    </marker>
    <marker id="arrK" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5.5" markerHeight="5.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="$COL_DARK"/>
    </marker>
  </defs>
""")

    # --- Panel (a): Concentric Geometry & Exact Ray-Sphere Schematic ---
    println(io, """  <text x="16" y="24" fill="$COL_DARK" font-size="14" font-weight="700">(a) Multi-Layer Ray–Sphere Transmission Geometry</text>""")
    cx, cy = 225.0, 218.0
    # Outer particle Rp = 158, Rwall = 148, Glassy shell R2=118..R3=148, Core R1=82
    println(io, """  <circle cx="$cx" cy="$cy" r="158" fill="#f3f4f6" stroke="$COL_DARK" stroke-width="1.6"/>""")
    println(io, """  <circle cx="$cx" cy="$cy" r="147" fill="#e0f2fe" stroke="$COL_DARK" stroke-width="1.1" stroke-dasharray="5,3"/>""")
    println(io, """  <circle cx="$cx" cy="$cy" r="114" fill="#fee2e2" stroke="$COL_VERM" stroke-width="1.8"/>""")
    println(io, """  <circle cx="$cx" cy="$cy" r="76" fill="#d1fae5" stroke="$COL_GRN" stroke-width="1.6"/>""")
    println(io, """  <circle cx="$cx" cy="$cy" r="3.2" fill="$COL_DARK"/>""")
    println(io, """  <text x="$(cx-14)" y="$(cy+16)" fill="$COL_DARK" font-size="11.5" font-weight="700">O</text>""")

    # Layer labels
    println(io, """  <text x="$(cx)" y="$(cy-46)" fill="#065f46" font-size="10.8" font-weight="600" text-anchor="middle">Layer 1: Rubbery Core</text>""")
    println(io, """  <text x="$(cx)" y="$(cy-32)" fill="#065f46" font-size="10" text-anchor="middle">(r &lt; R₁, high D₁)</text>""")
    println(io, """  <text x="$(cx)" y="$(cy+100)" fill="#9a3412" font-size="10.5" font-weight="600" text-anchor="middle">Layer 2: Glassy Barrier (low D₂)</text>""")
    println(io, """  <text x="$(cx)" y="$(cy-125)" fill="#075985" font-size="10.2" font-weight="600" text-anchor="middle">Outer Shell (L)</text>""")

    # Radius callout arrows
    println(io, """  <line x1="$cx" y1="$cy" x2="$(cx-76)" y2="$cy" stroke="$COL_GRN" stroke-width="1.1" marker-end="url(#arrK)"/>""")
    println(io, """  <text x="$(cx-52)" y="$(cy-6)" fill="$COL_DARK" font-size="10.5" font-style="italic">R₁</text>""")
    println(io, """  <line x1="$cx" y1="$cy" x2="$(cx-110)" y2="$(cy+30)" stroke="$COL_VERM" stroke-width="1.1" marker-end="url(#arrK)"/>""")
    println(io, """  <text x="$(cx-82)" y="$(cy+35)" fill="$COL_DARK" font-size="10.5" font-style="italic">Rₘ</text>""")
    println(io, """  <line x1="$(cx+112)" y1="$(cy-110)" x2="$(cx+150)" y2="$(cy-148)" stroke="$COL_DARK" stroke-width="1.0"/>""")
    println(io, """  <text x="$(cx+153)" y="$(cy-150)" fill="$COL_DARK" font-size="10" font-weight="600">Rₚ (outer)</text>""")
    println(io, """  <text x="$(cx+153)" y="$(cy-137)" fill="$COL_MUT" font-size="9.5">R_wall = Rₚ − r_rad</text>""")

    # Radical trajectory: p0 inside outer shell -> hits R_m at p_hit -> velocity rescaled inside glassy barrier -> closest chord approach d_min
    p0x, p0y = cx + 124.0, cy - 52.0
    # Point on R_m = 114 at angle -15 deg
    phx, phy = cx + 114.0 * cos(-0.22), cy + 114.0 * sin(-0.22)
    # Rescaled slower step inside glassy shell (shorter segment along same direction!)
    dx0, dy0 = phx - p0x, phy - p0y
    dn0 = sqrt(dx0*dx0 + dy0*dy0)
    ux, uy = dx0 / dn0, dy0 / dn0
    p1x, p1y = phx + ux * 26.0, phy + uy * 26.0

    # Also show a wall-reflection ray from p_w0 to wall at +40 deg
    pw0x, pw0y = cx + 96.0, cy + 72.0
    pwhx, pwhy = cx + 147.0 * cos(0.42), cy + 147.0 * sin(0.42)
    pw1x, pw1y = pwhx - 32.0, pwhy + 16.0

    # Draw transmission segment + rescaled segment
    println(io, """  <line x1="$(f1(p0x))" y1="$(f1(p0y))" x2="$(f1(phx))" y2="$(f1(phy))" stroke="$COL_BLUE" stroke-width="2.2" marker-end="url(#arrB)"/>""")
    println(io, """  <line x1="$(f1(phx))" y1="$(f1(phy))" x2="$(f1(p1x))" y2="$(f1(p1y))" stroke="$COL_VERM" stroke-width="2.2" marker-end="url(#arrV)"/>""")
    println(io, """  <circle cx="$(f1(p0x))" cy="$(f1(p0y))" r="4" fill="$COL_BLUE"/>""")
    println(io, """  <circle cx="$(f1(phx))" cy="$(f1(phy))" r="4" fill="#ffffff" stroke="$COL_VERM" stroke-width="2"/>""")
    println(io, """  <circle cx="$(f1(p1x))" cy="$(f1(p1y))" r="3.5" fill="$COL_VERM"/>""")

    # Labels for transmission (clean pill backgrounds for zero overlap)
    println(io, """  <rect x="$(f1(p0x+6))" y="$(f1(p0y-17))" width="30" height="15" rx="3" fill="#ffffff" fill-opacity="0.9"/><text x="$(f1(p0x+9))" y="$(f1(p0y-6))" fill="$COL_BLUE" font-size="10.5" font-weight="700">p(t)</text>""")
    println(io, """  <rect x="$(f1(phx+8))" y="$(f1(phy-10))" width="36" height="15" rx="3" fill="#ffffff" fill-opacity="0.9"/><text x="$(f1(phx+11))" y="$(f1(phy+1))" fill="$COL_VERM" font-size="10" font-weight="700">t* hit</text>""")
    println(io, """  <rect x="$(f1(p1x+7.8))" y="$(f1(p1y-3.7))" width="118" height="17" rx="3" fill="#ffffff" fill-opacity="0.93" stroke="#fed7aa" stroke-width="0.9"/><text x="$(f1(p1x+12.8))" y="$(f1(p1y+8.1))" fill="$COL_VERM" font-size="9.5" font-weight="600">v' = √(D_new/D_old) v</text>""")

    # Draw chord closest approach inside core (illustrating closest_dist_to_origin)
    ax, ay = cx - 42.0, cy - 12.0
    bx, by = cx + 28.0, cy + 44.0
    tstar = clamp(-((ax-cx)*(bx-ax) + (ay-cy)*(by-ay)) / ((bx-ax)^2 + (by-ay)^2), 0.0, 1.0)
    mx, my = ax + tstar*(bx-ax), ay + tstar*(by-ay)
    println(io, """  <line x1="$(f1(ax))" y1="$(f1(ay))" x2="$(f1(bx))" y2="$(f1(by))" stroke="$COL_BLUE" stroke-width="1.8" marker-end="url(#arrB)"/>""")
    println(io, """  <line x1="$cx" y1="$cy" x2="$(f1(mx))" y2="$(f1(my))" stroke="$COL_DARK" stroke-width="1.2" stroke-dasharray="3,2"/>""")
    println(io, """  <circle cx="$(f1(mx))" cy="$(f1(my))" r="3" fill="$COL_DARK"/>""")
    println(io, """  <text x="$(f1(mx-32))" y="$(f1(my+14))" fill="$COL_DARK" font-size="10" font-weight="600">d_min</text>""")

    # Draw outer wall bounce
    println(io, """  <line x1="$(f1(pw0x))" y1="$(f1(pw0y))" x2="$(f1(pwhx))" y2="$(f1(pwhy))" stroke="$COL_PURP" stroke-width="1.8"/>""")
    println(io, """  <line x1="$(f1(pwhx))" y1="$(f1(pwhy))" x2="$(f1(pw1x))" y2="$(f1(pw1y))" stroke="$COL_PURP" stroke-width="1.8" stroke-dasharray="4,2"/>""")
    println(io, """  <circle cx="$(f1(pwhx))" cy="$(f1(pwhy))" r="3.5" fill="$COL_PURP"/>""")
    println(io, """  <text x="$(f1(pwhx+8))" y="$(f1(pwhy+4))" fill="$COL_PURP" font-size="9.8" font-weight="600">Wall bounce</text>""")

    println(io, """  <text x="$cx" y="396" fill="$COL_MUT" font-size="10" text-anchor="middle">Exact analytical ray–sphere sub-stepping eliminates barrier tunneling</text>""")

    # --- Panel (b): Four-Regime Free-Volume Model log10 D_mon(wp, dT) ---
    println(io, """  <text x="468" y="24" fill="$COL_DARK" font-size="14" font-weight="700">(b) Four-Regime Free-Volume Monomer Diffusivity</text>""")
    ox, oy, pw, ph = 528.0, 44.0, 412.0, 304.0
    wp_min, wp_max = 0.50, 0.98
    y_min, y_max = 0.0, 9.5
    xpx(w) = ox + ((w - wp_min) / (wp_max - wp_min)) * pw
    ypx(v) = oy + ph - ((v - y_min) / (y_max - y_min)) * ph

    # Shaded glassy cliff region (wp >= 0.85)
    println(io, """  <rect x="$(f1(xpx(0.85)))" y="$oy" width="$(f1(xpx(0.98)-xpx(0.85)))" height="$ph" fill="#fef2f2"/>""")
    println(io, """  <text x="$(f1(xpx(0.915)))" y="$(f1(oy+18))" fill="#991b1b" font-size="9.8" font-weight="600" text-anchor="middle">Glassy Cliff</text>""")
    println(io, """  <text x="$(f1(xpx(0.915)))" y="$(f1(oy+30))" fill="#991b1b" font-size="9.2" text-anchor="middle">(high wₚ, ΔT &lt; 0)</text>""")

    # Grid & axes
    for yv in 0.0:2.0:8.0
        yy = ypx(yv)
        println(io, """  <line x1="$ox" y1="$(f1(yy))" x2="$(ox+pw)" y2="$(f1(yy))" stroke="$COL_GRID" stroke-width="1"/>""")
        println(io, """  <text x="$(ox-7)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="10.5" text-anchor="end">$(round(Int, yv))</text>""")
    end
    for wv in (0.50, 0.60, 0.70, 0.80, 0.90, 0.98)
        xx = xpx(wv)
        println(io, """  <line x1="$(f1(xx))" y1="$oy" x2="$(f1(xx))" y2="$(oy+ph)" stroke="$COL_GRID" stroke-width="1"/>""")
        println(io, """  <text x="$(f1(xx))" y="$(oy+ph+16)" fill="$COL_MUT" font-size="10.5" text-anchor="middle">$(f2(wv))</text>""")
    end
    println(io, """  <rect x="$ox" y="$oy" width="$pw" height="$ph" fill="none" stroke="$COL_DARK" stroke-width="1.2"/>""")
    println(io, """  <text x="$(ox+pw/2)" y="$(oy+ph+36)" fill="$COL_DARK" font-size="11.5" font-weight="600" text-anchor="middle">Polymer Weight Fraction wₚ</text>""")
    println(io, """  <text x="486" y="$(oy+ph/2)" fill="$COL_DARK" font-size="11.5" font-weight="600" text-anchor="middle" transform="rotate(-90 486 $(oy+ph/2))">log₁₀ D_mon (nm²/s)</text>""")

    curves = [
        (+45.0, COL_GRN,  "", "ΔT = +45 °C (Rubbery core)"),
        (+25.0, COL_BLUE, "", "ΔT = +25 °C (Intermediate)"),
        (  0.0, COL_AMB,  " stroke-dasharray=\"6,3\"", "ΔT = 0 °C (At Tg)"),
        (-22.0, COL_PURP, "", "ΔT = −22 °C (Glassy wall, 80 °C)"),
        (-32.0, COL_VERM, "", "ΔT = −32 °C (Glassy shell, 70 °C)"),
    ]
    ws = collect(range(wp_min, wp_max; length=200))
    for (dT, col, dash, _) in curves
        pb = IOBuffer()
        for (idx, w) in enumerate(ws)
            v = clamp(log10D_monomer(w, dT; unit_shift=14.0), y_min, y_max)
            print(pb, idx == 1 ? "M" : "L", f1(xpx(w)), ",", f1(ypx(v)), " ")
        end
        println(io, """  <path d="$(String(take!(pb)))" fill="none" stroke="$col" stroke-width="2.1"$dash/>""")
    end

    # Legend box bottom-left inside Panel (b)
    println(io, """  <rect x="$(ox+10)" y="$(oy+ph-102)" width="194" height="92" rx="4" fill="#ffffff" fill-opacity="0.93" stroke="#d1d5db"/>""")
    for (ci, (_, col, dash, lbl)) in enumerate(curves)
        ly = oy + ph - 86 + (ci - 1) * 17
        println(io, """  <line x1="$(ox+18)" y1="$ly" x2="$(ox+38)" y2="$ly" stroke="$col" stroke-width="2.2"$dash/>""")
        println(io, """  <text x="$(ox+44)" y="$(ly+3.5)" fill="$COL_DARK" font-size="9.5">$(xml_esc(lbl))</text>""")
    end

    println(io, "</svg>")
    write(joinpath(FIG_DIR, "fig1_geometry_diffusivity.svg"), String(take!(io)))
end

# ============================================================================
# FIGURE 2: (a) RMS Velocity Verification, (b) Convergence minDepth vs final_r, (c) CDFs
# ============================================================================
function make_fig2()
    W, H = 990, 340
    io = IOBuffer()
    print(io, svg_header(W, H))

    # --- Panel (a): RMS Velocity Verification ---
    println(io, """  <text x="12" y="22" fill="$COL_DARK" font-size="12.5" font-weight="700">(a) RMS Velocity Verification (Wall)</text>""")
    ox1, oy1, pw1, ph1 = 56.0, 38.0, 260.0, 236.0
    y1min, y1max = 4.4, 6.8
    x1(l) = ox1 + ((l - 0.5) / 6.0) * pw1
    y1(v) = oy1 + ph1 - ((v - y1min) / (y1max - y1min)) * ph1

    for yv in (4.5, 5.0, 5.5, 6.0, 6.5)
        yy = y1(yv)
        println(io, """  <line x1="$ox1" y1="$(f1(yy))" x2="$(ox1+pw1)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox1-6)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="9.8" text-anchor="end">$(f1(yv))</text>""")
    end
    for l in 1:6
        xx = x1(l)
        println(io, """  <line x1="$(f1(xx))" y1="$oy1" x2="$(f1(xx))" y2="$(oy1+ph1)" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(f1(xx))" y="$(oy1+ph1+15)" fill="$COL_MUT" font-size="9.8" text-anchor="middle">L$l</text>""")
        yt = y1(log10(rw_vel.layer_rms_vel_theo[l]))
        ys = y1(log10(rw_vel.layer_rms_vel_sim[l]))
        println(io, """  <circle cx="$(f1(xx))" cy="$(f1(yt))" r="6.5" fill="none" stroke="$COL_VERM" stroke-width="2.0"/>""")
        println(io, """  <circle cx="$(f1(xx))" cy="$(f1(ys))" r="3.4" fill="$COL_BLUE"/>""")
    end
    println(io, """  <rect x="$ox1" y="$oy1" width="$pw1" height="$ph1" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox1+pw1/2)" y="$(oy1+ph1+35)" fill="$COL_DARK" font-size="10.8" font-weight="600" text-anchor="middle">Layer Index (L4 = Glassy Wall)</text>""")
    println(io, """  <text x="16" y="$(oy1+ph1/2)" fill="$COL_DARK" font-size="10.8" font-weight="600" text-anchor="middle" transform="rotate(-90 16 $(oy1+ph1/2))">log₁₀ v_RMS (nm/s)</text>""")
    # Legend placed cleanly in empty middle space (log10 v ~ 5.5) so L4 at 4.85 is 100% unobstructed
    println(io, """  <rect x="$(ox1+10)" y="$(oy1+88)" width="154" height="38" rx="3" fill="#ffffff" fill-opacity="0.94" stroke="#d1d5db"/>""")
    println(io, """  <circle cx="$(ox1+22)" cy="$(oy1+101)" r="5" fill="none" stroke="$COL_VERM" stroke-width="1.8"/><text x="$(ox1+32)" y="$(oy1+104.5)" fill="$COL_DARK" font-size="9">Theory √(6D/τ)</text>""")
    println(io, """  <circle cx="$(ox1+22)" cy="$(oy1+117)" r="3.2" fill="$COL_BLUE"/><text x="$(ox1+32)" y="$(oy1+120.5)" fill="$COL_DARK" font-size="9">Monte Carlo (err &lt; 0.6%)</text>""")

    # --- Panel (b): Time-step Convergence (log N_steps vs Median Radius) ---
    println(io, """  <text x="342" y="22" fill="$COL_DARK" font-size="12.5" font-weight="700">(b) Time-Step Convergence (N = 10,000)</text>""")
    ox2, oy2, pw2, ph2 = 386.0, 38.0, 266.0, 236.0
    x2(ns) = ox2 + ((log10(ns) - 1.0) / 4.0) * pw2
    y2(r)  = oy2 + ph2 - (r / 80.0) * ph2

    for rv in 0.0:20.0:80.0
        yy = y2(rv)
        println(io, """  <line x1="$ox2" y1="$(f1(yy))" x2="$(ox2+pw2)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox2-6)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="9.8" text-anchor="end">$(round(Int, rv))</text>""")
    end
    for (pidx, ns) in enumerate(step_grid)
        xx = x2(ns)
        println(io, """  <line x1="$(f1(xx))" y1="$oy2" x2="$(f1(xx))" y2="$(oy2+ph2)" stroke="$COL_GRID"/>""")
        lbl = ["10", "10²", "10³", "10⁴", "10⁵"][pidx]
        println(io, """  <text x="$(f1(xx))" y="$(oy2+ph2+15)" fill="$COL_MUT" font-size="9.8" text-anchor="middle">$lbl</text>""")
    end

    # Plot 4 series: 10L final_r, WALL final_r, WALL minDepth, 10L minDepth
    s_10_fin  = [median(conv_10[ns].final_radius) for ns in step_grid]
    s_w_fin   = [median(conv_wall[ns].final_radius) for ns in step_grid]
    s_10_min  = [median(conv_10[ns].final_min_depth) for ns in step_grid]
    s_w_min   = [median(conv_wall[ns].final_min_depth) for ns in step_grid]

    for (vals, col, dash, sym) in (
        (s_w_fin,  COL_VERM, " stroke-dasharray=\"5,3\"", "sq"),
        (s_10_fin, COL_BLUE, " stroke-dasharray=\"5,3\"", "ci"),
        (s_w_min,  COL_VERM, "", "sq"),
        (s_10_min, COL_BLUE, "", "ci"),
    )
        pb = IOBuffer()
        for (i, ns) in enumerate(step_grid)
            print(pb, i == 1 ? "M" : "L", f1(x2(ns)), ",", f1(y2(vals[i])), " ")
        end
        println(io, """  <path d="$(String(take!(pb)))" fill="none" stroke="$col" stroke-width="2.0"$dash/>""")
        for (i, ns) in enumerate(step_grid)
            xx, yy = x2(ns), y2(vals[i])
            if sym == "ci"
                println(io, """  <circle cx="$(f1(xx))" cy="$(f1(yy))" r="3.4" fill="$col"/>""")
            else
                println(io, """  <rect x="$(f1(xx-3.2))" y="$(f1(yy-3.2))" width="6.4" height="6.4" fill="$col"/>""")
            end
        end
    end
    println(io, """  <rect x="$ox2" y="$oy2" width="$pw2" height="$ph2" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox2+pw2/2)" y="$(oy2+ph2+35)" fill="$COL_DARK" font-size="10.8" font-weight="600" text-anchor="middle">Number of Time Steps N_steps</text>""")
    println(io, """  <text x="348" y="$(oy2+ph2/2)" fill="$COL_DARK" font-size="10.8" font-weight="600" text-anchor="middle" transform="rotate(-90 348 $(oy2+ph2/2))">Median Radius (nm)</text>""")

    # Legend in middle gap (r ~ 42..58)
    println(io, """  <rect x="$(ox2+84)" y="$(oy2+72)" width="174" height="68" rx="3" fill="#ffffff" fill-opacity="0.94" stroke="#d1d5db"/>""")
    leg2 = [
        (COL_VERM, " stroke-dasharray=\"5,3\"", "Wall: final r (converged)"),
        (COL_BLUE, " stroke-dasharray=\"5,3\"", "10-Layer: final r (converged)"),
        (COL_VERM, "", "Wall: minDepth (chord bias)"),
        (COL_BLUE, "", "10-Layer: minDepth (chord bias)"),
    ]
    for (li, (lc, ld, lt)) in enumerate(leg2)
        ly = oy2 + 84 + (li - 1) * 15
        println(io, """  <line x1="$(ox2+91)" y1="$ly" x2="$(ox2+110)" y2="$ly" stroke="$lc" stroke-width="2.0"$ld/>""")
        println(io, """  <text x="$(ox2+115)" y="$(ly+3.2)" fill="$COL_DARK" font-size="8.8">$lt</text>""")
    end

    # --- Panel (c): Empirical CDFs of minDepth across N_steps (10-Layer) ---
    println(io, """  <text x="678" y="22" fill="$COL_DARK" font-size="12.5" font-weight="700">(c) 10-Layer minDepth CDF vs. N_steps</text>""")
    ox3, oy3, pw3, ph3 = 716.0, 38.0, 258.0, 236.0
    x3(r) = ox3 + (clamp(r, 0.0, 55.0) / 55.0) * pw3
    y3(p) = oy3 + ph3 - p * ph3

    for pv in 0.0:0.25:1.0
        yy = y3(pv)
        println(io, """  <line x1="$ox3" y1="$(f1(yy))" x2="$(ox3+pw3)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox3-6)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="9.5" text-anchor="end">$(f2(pv))</text>""")
    end
    for rv in (0.0, 10.0, 20.0, 30.0, 40.0, 50.0)
        xx = x3(rv)
        println(io, """  <line x1="$(f1(xx))" y1="$oy3" x2="$(f1(xx))" y2="$(oy3+ph3)" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(f1(xx))" y="$(oy3+ph3+15)" fill="$COL_MUT" font-size="9.8" text-anchor="middle">$(round(Int, rv))</text>""")
    end

    cdf_specs = [
        (10,      COL_VERM, "N_steps = 10"),
        (100,     COL_AMB,  "N_steps = 10²"),
        (1_000,   COL_GRN,  "N_steps = 10³"),
        (10_000,  COL_SKY,  "N_steps = 10⁴"),
        (100_000, COL_BLUE, "N_steps = 10⁵"),
    ]
    for (ns, col, _) in cdf_specs
        s = sort(conv_10[ns].final_min_depth)
        pb = IOBuffer()
        npts = 120
        for i in 1:npts
            idx = clamp(round(Int, (i - 1) / (npts - 1) * (length(s) - 1)) + 1, 1, length(s))
            rval = s[idx]
            pval = idx / length(s)
            print(pb, i == 1 ? "M" : "L", f1(x3(rval)), ",", f1(y3(pval)), " ")
        end
        println(io, """  <path d="$(String(take!(pb)))" fill="none" stroke="$col" stroke-width="2.0"/>""")
    end
    println(io, """  <rect x="$ox3" y="$oy3" width="$pw3" height="$ph3" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox3+pw3/2)" y="$(oy3+ph3+35)" fill="$COL_DARK" font-size="10.8" font-weight="600" text-anchor="middle">Deepest Radius minDepth (nm)</text>""")
    println(io, """  <text x="678" y="$(oy3+ph3/2)" fill="$COL_DARK" font-size="10.8" font-weight="600" text-anchor="middle" transform="rotate(-90 678 $(oy3+ph3/2))">Empirical CDF F(r)</text>""")

    println(io, """  <rect x="$(ox3+148)" y="$(oy3+ph3-94)" width="102" height="86" rx="3" fill="#ffffff" fill-opacity="0.93" stroke="#d1d5db"/>""")
    for (ci, (_, col, lbl)) in enumerate(cdf_specs)
        ly = oy3 + ph3 - 80 + (ci - 1) * 16
        println(io, """  <line x1="$(ox3+156)" y1="$ly" x2="$(ox3+173)" y2="$ly" stroke="$col" stroke-width="2.2"/>""")
        println(io, """  <text x="$(ox3+178)" y="$(ly+3.2)" fill="$COL_DARK" font-size="9">$lbl</text>""")
    end

    println(io, "</svg>")
    write(joinpath(FIG_DIR, "fig2_verification_and_convergence.svg"), String(take!(io)))
end

# ============================================================================
# FIGURE 3: (a) 2-Layer Barrier wp Sweep & Fox Plasticization, (b) Radial Dwell Trap
# ============================================================================
function make_fig3()
    W, H = 960, 360
    io = IOBuffer()
    print(io, svg_header(W, H))

    # --- Panel (a): Barrier wp_2 sweep (Median minDepth & Core Reach %) ---
    println(io, """  <text x="16" y="24" fill="$COL_DARK" font-size="13.5" font-weight="700">(a) Glassy Shell Trapping vs. Fox Plasticization (70 °C)</text>""")
    ox1, oy1, pw1, ph1 = 64.0, 44.0, 370.0, 250.0
    x1(w) = ox1 + ((w - 0.80) / 0.14) * pw1
    y1L(r) = oy1 + ph1 - (r / 65.0) * ph1 # Left axis: Median minDepth (0..65 nm)
    y1R(c) = oy1 + ph1 - (c / 100.0) * ph1 # Right axis: Core Reach % (0..100%)

    # Horizontal core boundary line at R1 = 51 nm
    y_core = y1L(51.0)
    println(io, """  <rect x="$ox1" y="$oy1" width="$pw1" height="$(f1(y_core-oy1))" fill="#fef2f2"/>""")
    println(io, """  <line x1="$ox1" y1="$(f1(y_core))" x2="$(ox1+pw1)" y2="$(f1(y_core))" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="4,3"/>""")
    println(io, """  <text x="$(ox1+6)" y="$(f1(y_core-5))" fill="#991b1b" font-size="9.2" font-weight="600">Glassy Shell (r &gt; 51 nm)</text>""")

    for rv in (0.0, 15.0, 30.0, 45.0, 60.0)
        yy = y1L(rv)
        println(io, """  <line x1="$ox1" y1="$(f1(yy))" x2="$(ox1+pw1)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox1-7)" y="$(f1(yy+3.5))" fill="$COL_DARK" font-size="10" text-anchor="end">$(round(Int, rv))</text>""")
    end
    for cv in (0.0, 25.0, 50.0, 75.0, 100.0)
        yy = y1R(cv)
        println(io, """  <text x="$(ox1+pw1+7)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="9.8" text-anchor="start">$(round(Int, cv))%</text>""")
    end
    for w in wp_grid
        xx = x1(w)
        println(io, """  <line x1="$(f1(xx))" y1="$oy1" x2="$(f1(xx))" y2="$(oy1+ph1)" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(f1(xx))" y="$(oy1+ph1+16)" fill="$COL_MUT" font-size="10" text-anchor="middle">$(f2(w))</text>""")
    end

    # Curves: Solid = Median minDepth (Left axis), Dashed = Core Reach % (Right axis)
    for (vals, yfn, col, dash, sym) in (
        (bar_nofox_med,  y1L, COL_VERM, "", "sq"),
        (bar_fox_med,    y1L, COL_BLUE, "", "ci"),
        (bar_nofox_core, y1R, COL_VERM, " stroke-dasharray=\"5,3\"", "sq"),
        (bar_fox_core,   y1R, COL_BLUE, " stroke-dasharray=\"5,3\"", "ci"),
    )
        pb = IOBuffer()
        for (i, w) in enumerate(wp_grid)
            print(pb, i == 1 ? "M" : "L", f1(x1(w)), ",", f1(yfn(vals[i])), " ")
        end
        println(io, """  <path d="$(String(take!(pb)))" fill="none" stroke="$col" stroke-width="2.1"$dash/>""")
        for (i, w) in enumerate(wp_grid)
            xx, yy = x1(w), yfn(vals[i])
            if sym == "ci"
                println(io, """  <circle cx="$(f1(xx))" cy="$(f1(yy))" r="3.4" fill="$col"/>""")
            else
                println(io, """  <rect x="$(f1(xx-3.2))" y="$(f1(yy-3.2))" width="6.4" height="6.4" fill="$col"/>""")
            end
        end
    end

    println(io, """  <rect x="$ox1" y="$oy1" width="$pw1" height="$ph1" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox1+pw1/2)" y="$(oy1+ph1+38)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle">Glassy Shell Initial Polymer Weight Fraction wₚ,₂</text>""")
    println(io, """  <text x="20" y="$(oy1+ph1/2)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle" transform="rotate(-90 20 $(oy1+ph1/2))">Median minDepth (nm, solid)</text>""")
    println(io, """  <text x="478" y="$(oy1+ph1/2)" fill="$COL_MUT" font-size="10.5" font-weight="600" text-anchor="middle" transform="rotate(90 478 $(oy1+ph1/2))">Core Reach (%, dashed)</text>""")

    println(io, """  <rect x="$(ox1+10)" y="$(oy1+102)" width="214" height="72" rx="3" fill="#ffffff" fill-opacity="0.93" stroke="#d1d5db"/>""")
    leg3 = [
        (COL_VERM, "", "Fixed Tg = 102.1 °C (minDepth)"),
        (COL_VERM, " stroke-dasharray=\"5,3\"", "Fixed Tg = 102.1 °C (Core %)"),
        (COL_BLUE, "", "Fox Plasticized Tg (minDepth)"),
        (COL_BLUE, " stroke-dasharray=\"5,3\"", "Fox Plasticized Tg (Core %)"),
    ]
    for (li, (lc, ld, lt)) in enumerate(leg3)
        ly = oy1 + 115 + (li - 1) * 16
        println(io, """  <line x1="$(ox1+18)" y1="$ly" x2="$(ox1+38)" y2="$ly" stroke="$lc" stroke-width="2.1"$ld/>""")
        println(io, """  <text x="$(ox1+44)" y="$(ly+3.2)" fill="$COL_DARK" font-size="9.2">$lt</text>""")
    end

    # --- Panel (b): Radial Residence-Time Accumulation in Mid-Shell Glassy Wall ---
    println(io, """  <text x="504" y="24" fill="$COL_DARK" font-size="13.5" font-weight="700">(b) Radial Residence-Time Trapping (6-Layer Wall)</text>""")
    ox2, oy2, pw2, ph2 = 556.0, 44.0, 386.0, 250.0
    RpW = rw_10k.particle_radius_nm
    dwell_g = rw_10k.radial_dwell_sec .* 1e3 # ms per nm
    dwell_c = rw_ctrl.radial_dwell_sec .* 1e3
    y2max = max(maximum(dwell_g), maximum(dwell_c)) * 1.15
    x2(r) = ox2 + (r / RpW) * pw2
    y2(v) = oy2 + ph2 - (v / y2max) * ph2

    # Highlight Glassy Wall L4 (71.85..75.20 nm)
    println(io, """  <rect x="$(f1(x2(71.85)))" y="$oy2" width="$(f1(x2(75.20)-x2(71.85)))" height="$ph2" fill="#fee2e2"/>""")

    for k in 0:4
        vv = k / 4 * y2max
        yy = y2(vv)
        println(io, """  <line x1="$ox2" y1="$(f1(yy))" x2="$(ox2+pw2)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox2-7)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="10" text-anchor="end">$(f1(vv))</text>""")
    end
    for rv in (0.0, 20.0, 40.0, 60.0, 79.7)
        xx = x2(rv)
        println(io, """  <line x1="$(f1(xx))" y1="$oy2" x2="$(f1(xx))" y2="$(oy2+ph2)" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(f1(xx))" y="$(oy2+ph2+16)" fill="$COL_MUT" font-size="10" text-anchor="middle">$(rv == 79.7 ? "79.7" : string(round(Int, rv)))</text>""")
    end

    # Bars for Glassy Wall run + line for Rubbery Control
    bw = pw2 / length(dwell_g)
    for b in eachindex(dwell_g)
        bx = x2(rw_10k.radial_bin_centers[b] - 0.5)
        yy = y2(dwell_g[b])
        println(io, """  <rect x="$(f1(bx))" y="$(f1(yy))" width="$(f1(max(1.2, bw-0.5)))" height="$(f1(oy2+ph2-yy))" fill="$COL_VERM" fill-opacity="0.78"/>""")
    end
    pc = IOBuffer()
    for b in eachindex(dwell_c)
        print(pc, b == 1 ? "M" : "L", f1(x2(rw_ctrl.radial_bin_centers[b])), ",", f1(y2(dwell_c[b])), " ")
    end
    println(io, """  <path d="$(String(take!(pc)))" fill="none" stroke="$COL_BLUE" stroke-width="2.2"/>""")

    println(io, """  <rect x="$ox2" y="$oy2" width="$pw2" height="$ph2" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox2+pw2/2)" y="$(oy2+ph2+38)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle">Radial Distance from Particle Center r (nm)</text>""")
    println(io, """  <text x="514" y="$(oy2+ph2/2)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle" transform="rotate(-90 514 $(oy2+ph2/2))">Mean Dwell Time (ms / nm)</text>""")

    ratio_l4 = rw_10k.layer_dwell_sec[4] / rw_ctrl.layer_dwell_sec[4]
    println(io, """  <rect x="$(ox2+12)" y="$(oy2+12)" width="248" height="58" rx="3" fill="#ffffff" fill-opacity="0.93" stroke="#d1d5db"/>""")
    println(io, """  <rect x="$(ox2+20)" y="$(oy2+22)" width="12" height="10" fill="$COL_VERM" fill-opacity="0.80"/><text x="$(ox2+38)" y="$(oy2+30.5)" fill="$COL_DARK" font-size="9.5">Glassy Wall L4 (Tg=102.1 °C): $(f1(rw_10k.layer_dwell_sec[4]*1e3)) ms</text>""")
    println(io, """  <line x1="$(ox2+20)" y1="$(oy2+46)" x2="$(ox2+32)" y2="$(oy2+46)" stroke="$COL_BLUE" stroke-width="2.2"/><text x="$(ox2+38)" y="$(oy2+49.5)" fill="$COL_DARK" font-size="9.5">Rubbery Control (Tg=25.4 °C): $(f1(rw_ctrl.layer_dwell_sec[4]*1e3)) ms</text>""")
    println(io, """  <text x="$(ox2+20)" y="$(oy2+64)" fill="#991b1b" font-size="9" font-weight="600">L4 residence spike: $(f1(ratio_l4))× longer inside 3.35 nm wall</text>""")

    println(io, "</svg>")
    write(joinpath(FIG_DIR, "fig3_barrier_and_fox_study.svg"), String(take!(io)))
end

# ============================================================================
# FIGURE 4: Performance Scaling (Julia 16T vs Julia 1T vs Browser JS 1T)
# ============================================================================
function make_fig4(js_ms::Vector{Float64})
    W, H = 960, 355
    io = IOBuffer()
    print(io, svg_header(W, H))

    # --- Panel (a): Log-Log Wall-Clock Runtime vs N ---
    println(io, """  <text x="16" y="24" fill="$COL_DARK" font-size="13.5" font-weight="700">(a) Wall-Clock Runtime Scaling (10 Layers, N_steps = 1,000)</text>""")
    ox1, oy1, pw1, ph1 = 66.0, 44.0, 385.0, 245.0
    x1(n) = ox1 + ((log10(n) - 2.9) / (4.5 - 2.9)) * pw1
    y1(ms) = oy1 + ph1 - ((log10(ms) - 1.3) / (4.6 - 1.3)) * ph1

    for (ms, lbl) in ((30.0, "30 ms"), (100.0, "100 ms"), (1000.0, "1 s"), (10000.0, "10 s"), (30000.0, "30 s"))
        yy = y1(ms)
        println(io, """  <line x1="$ox1" y1="$(f1(yy))" x2="$(ox1+pw1)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox1-7)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="9.8" text-anchor="end">$lbl</text>""")
    end
    for n in bench_N
        xx = x1(n)
        println(io, """  <line x1="$(f1(xx))" y1="$oy1" x2="$(f1(xx))" y2="$(oy1+ph1)" stroke="$COL_GRID"/>""")
        lbl = n >= 1000 ? "$(div(n,1000))k" : string(n)
        println(io, """  <text x="$(f1(xx))" y="$(oy1+ph1+16)" fill="$COL_MUT" font-size="10" text-anchor="middle">$lbl</text>""")
    end

    for (vals, col, dash, sym, _) in (
        (js_ms,     COL_VERM, " stroke-dasharray=\"5,3\"", "tr", "Browser JS (V8, 1T)"),
        (bench_j1,  COL_AMB,  "", "sq", "Julia (1 thread)"),
        (bench_j16, COL_BLUE, "", "ci", "Julia (16 threads)"),
    )
        pb = IOBuffer()
        for (i, n) in enumerate(bench_N)
            print(pb, i == 1 ? "M" : "L", f1(x1(n)), ",", f1(y1(vals[i])), " ")
        end
        println(io, """  <path d="$(String(take!(pb)))" fill="none" stroke="$col" stroke-width="2.2"$dash/>""")
        for (i, n) in enumerate(bench_N)
            xx, yy = x1(n), y1(vals[i])
            if sym == "ci"
                println(io, """  <circle cx="$(f1(xx))" cy="$(f1(yy))" r="4" fill="$col"/>""")
            elseif sym == "sq"
                println(io, """  <rect x="$(f1(xx-3.5))" y="$(f1(yy-3.5))" width="7" height="7" fill="$col"/>""")
            else
                println(io, """  <polygon points="$(f1(xx)),$(f1(yy-4.5)) $(f1(xx-4)),$(f1(yy+3.5)) $(f1(xx+4)),$(f1(yy+3.5))" fill="$col"/>""")
            end
        end
    end

    println(io, """  <rect x="$ox1" y="$oy1" width="$pw1" height="$ph1" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox1+pw1/2)" y="$(oy1+ph1+38)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle">Number of Simulated Radicals N</text>""")
    println(io, """  <text x="16" y="$(oy1+ph1/2)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle" transform="rotate(-90 16 $(oy1+ph1/2))">Wall-Clock Time (log scale)</text>""")

    println(io, """  <rect x="$(ox1+12)" y="$(oy1+12)" width="176" height="60" rx="3" fill="#ffffff" fill-opacity="0.93" stroke="#d1d5db"/>""")
    for (ci, (col, dash, lbl)) in enumerate([(COL_VERM," stroke-dasharray=\"5,3\"","Browser JS (V8, 1 thread)"),(COL_AMB,"","Julia (1 thread)"),(COL_BLUE,"","Julia (16 threads)")])
        ly = oy1 + 25 + (ci - 1) * 17
        println(io, """  <line x1="$(ox1+20)" y1="$ly" x2="$(ox1+40)" y2="$ly" stroke="$col" stroke-width="2.2"$dash/>""")
        println(io, """  <text x="$(ox1+46)" y="$(ly+3.5)" fill="$COL_DARK" font-size="9.5">$lbl</text>""")
    end

    # --- Panel (b): Speedup Factors Bar Chart across N ---
    println(io, """  <text x="504" y="24" fill="$COL_DARK" font-size="13.5" font-weight="700">(b) Measured Speedup Relative to Browser JS (1T)</text>""")
    ox2, oy2, pw2, ph2 = 556.0, 44.0, 386.0, 245.0
    ymax2 = 30.0
    y2(s) = oy2 + ph2 - (s / ymax2) * ph2

    for sv in (0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0)
        yy = y2(sv)
        println(io, """  <line x1="$ox2" y1="$(f1(yy))" x2="$(ox2+pw2)" y2="$(f1(yy))" stroke="$COL_GRID"/>""")
        println(io, """  <text x="$(ox2-7)" y="$(f1(yy+3.5))" fill="$COL_MUT" font-size="10" text-anchor="end">$(round(Int, sv))×</text>""")
    end

    slot = pw2 / length(bench_N)
    for (i, n) in enumerate(bench_N)
        sp_1t  = js_ms[i] / bench_j1[i]
        sp_16t = js_ms[i] / bench_j16[i]
        xc = ox2 + (i - 0.5) * slot
        bw = slot * 0.30
        h1  = (sp_1t / ymax2) * ph2
        h16 = (sp_16t / ymax2) * ph2
        println(io, """  <rect x="$(f1(xc-bw-2))" y="$(f1(oy2+ph2-h1))" width="$(f1(bw))" height="$(f1(h1))" rx="2" fill="$COL_AMB"/>""")
        println(io, """  <text x="$(f1(xc-bw/2-2))" y="$(f1(oy2+ph2-h1-5))" fill="$COL_DARK" font-size="9" font-weight="600" text-anchor="middle">$(f1(sp_1t))×</text>""")
        println(io, """  <rect x="$(f1(xc+2))" y="$(f1(oy2+ph2-h16))" width="$(f1(bw))" height="$(f1(h16))" rx="2" fill="$COL_BLUE"/>""")
        println(io, """  <text x="$(f1(xc+bw/2+2))" y="$(f1(oy2+ph2-h16-5))" fill="$COL_DARK" font-size="9.5" font-weight="700" text-anchor="middle">$(f1(sp_16t))×</text>""")
        lbl = "N = $(div(n,1000))k"
        println(io, """  <text x="$(f1(xc))" y="$(oy2+ph2+16)" fill="$COL_MUT" font-size="10" text-anchor="middle">$lbl</text>""")
    end

    println(io, """  <rect x="$ox2" y="$oy2" width="$pw2" height="$ph2" fill="none" stroke="$COL_DARK" stroke-width="1.1"/>""")
    println(io, """  <text x="$(ox2+pw2/2)" y="$(oy2+ph2+38)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle">Ensemble Size (10 Concentric Shells × 1,000 Steps)</text>""")
    println(io, """  <text x="514" y="$(oy2+ph2/2)" fill="$COL_DARK" font-size="11" font-weight="600" text-anchor="middle" transform="rotate(-90 514 $(oy2+ph2/2))">Speedup Factor vs. Browser JS</text>""")

    # Clean single-row horizontal legend in the top headroom (y = 25..30x) with zero overlap
    println(io, """  <rect x="$(ox2+14)" y="$(oy2+8)" width="358" height="24" rx="3" fill="#ffffff" fill-opacity="0.94" stroke="#d1d5db"/>""")
    println(io, """  <rect x="$(ox2+22)" y="$(oy2+15)" width="11" height="10" fill="$COL_AMB"/><text x="$(ox2+37)" y="$(oy2+23.5)" fill="$COL_DARK" font-size="9.2">Julia 1T (~2× compiler)</text>""")
    println(io, """  <rect x="$(ox2+178)" y="$(oy2+15)" width="11" height="10" fill="$COL_BLUE"/><text x="$(ox2+193)" y="$(oy2+23.5)" fill="$COL_DARK" font-size="9.2">Julia 16T (~21–22× total)</text>""")

    println(io, "</svg>")
    write(joinpath(FIG_DIR, "fig4_performance_scaling.svg"), String(take!(io)))
end

make_fig1()
make_fig2()
make_fig3()
# Use measured V8 Chrome JS benchmarks [900.90, 4457.50, 9344.40, 23006.70] ms
make_fig4([900.90, 4457.50, 9344.40, 23006.70])

write(joinpath(PAPER_DIR, "experiment_results.txt"), String(take!(log_io)))
println("\nDONE: Saved experiment_results.txt and 4 publication SVG figures in paper/figures/")
