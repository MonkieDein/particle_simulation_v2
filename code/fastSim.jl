module ParticleSimEngine

using LinearAlgebra
using Random
using Statistics

export Vec3, LayerSpec, SimConfig, SimResult,
       log10D_monomer, radical_diffusion_nm2s, fox_tg_celsius,
       propagation_interval_sec, wp_piecewise_linear, min_time_for_stepsize,
       run_simulation, generate_julia_script

# ============================================================================
# 1. Allocation-free 3D Geometry Primitives (Immutable stack-allocated Vec3)
# ============================================================================

struct Vec3
    x::Float64
    y::Float64
    z::Float64
end

@inline Base.:+(a::Vec3, b::Vec3) = Vec3(a.x + b.x, a.y + b.y, a.z + b.z)
@inline Base.:-(a::Vec3, b::Vec3) = Vec3(a.x - b.x, a.y - b.y, a.z - b.z)
@inline Base.:*(s::Real, a::Vec3) = Vec3(s * a.x, s * a.y, s * a.z)
@inline Base.:*(a::Vec3, s::Real) = Vec3(a.x * s, a.y * s, a.z * s)
@inline Base.:/(a::Vec3, s::Real) = Vec3(a.x / s, a.y / s, a.z / s)
@inline dot3(a::Vec3, b::Vec3) = muladd(a.x, b.x, muladd(a.y, b.y, a.z * b.z))
@inline norm2(a::Vec3) = dot3(a, a)
@inline norm3(a::Vec3) = sqrt(norm2(a))

@inline function normalize3(a::Vec3)
    n = norm3(a)
    return n > 0.0 ? (a / n) : Vec3(1.0, 0.0, 0.0)
end

@inline function random_unit_sphere(rng::AbstractRNG)
    ϕ = 2π * rand(rng)
    cosθ = 2.0 * rand(rng) - 1.0
    sinθ = sqrt(max(0.0, 1.0 - cosθ * cosθ))
    return Vec3(sinθ * cos(ϕ), sinθ * sin(ϕ), cosθ)
end

@inline function random_gaussian_vec3(rng::AbstractRNG, σ::Float64)
    return Vec3(σ * randn(rng), σ * randn(rng), σ * randn(rng))
end

"""
Closest Euclidean distance from the origin `(0,0,0)` to line segment `A -> B`.
"""
@inline function closest_dist_to_origin(A::Vec3, B::Vec3)
    AB = B - A
    len2 = norm2(AB)
    if len2 <= 0.0
        return norm3(A)
    end
    # Project origin onto A + t*(B - A): t = -dot(A, AB) / |AB|^2
    t = clamp(-dot3(A, AB) / len2, 0.0, 1.0)
    C = A + t * AB
    return norm3(C)
end

"""
Ray-sphere intersection for segment `p -> p + v*Δt` against sphere centered at origin
with effective radius `R_eff`. Returns `(t1, t2)` in `[0, 1]`, where `1.0` means no hit.
Matches `intersections` in `3Dbasics.jl` without heap allocations.
"""
@inline function sphere_intersections(p::Vec3, v::Vec3, Δt::Float64, R_eff::Float64)
    dp = v * Δt
    a = norm2(dp)
    t1 = 1.0
    t2 = 1.0
    if a <= 0.0
        return (t1, t2)
    end
    # Note: Center = 0, so (Center - p) .* (p - ball1) = (-p) .* (-dp) = p .* dp
    b = 2.0 * dot3(p, dp)
    c = norm2(p) - R_eff * R_eff
    disc = b * b - 4.0 * a * c
    if disc > 0.0
        s = sqrt(disc)
        inv2a = 0.5 / a
        r1 = (-b + s) * inv2a
        if 0.0 <= r1 < t1
            t1 = r1
        end
        r2 = (-b - s) * inv2a
        if 0.0 <= r2 < t2
            t2 = r2
        end
    end
    return (t1, t2)
end

# ============================================================================
# 2. Polymer Diffusion & Reaction Kinetics Physics
# ============================================================================

const REGION_C1 = (-4.428, 26.0, 159.0, -13.7)
const REGION_C2 = (1.842, 37.0, 170.0, 0.500)
const REGION_C3 = (0.0, 0.0797, 0.3664, 0.0)
const REGION_C4 = (8.12e-3, 0.0, 0.0, 0.0)

"""
    log10D_monomer(wp, ΔT; unit_shift=14.0)

4-regime piecewise-linear free-volume model for log10(D_monomer).
`unit_shift = 14.0` converts cm²/s to nm²/s (`0.0` for cm²/s, `-4.0` for m²/s).
"""
@inline function log10D_monomer(wp::Float64, ΔT::Float64; unit_shift::Float64 = 14.0)
    a1 = REGION_C1[1] + ΔT * REGION_C3[1]
    a2 = REGION_C1[2] + ΔT * REGION_C3[2]
    a3 = REGION_C1[3] + ΔT * REGION_C3[3]
    a4 = REGION_C1[4] + ΔT * REGION_C3[4]

    b1 = REGION_C2[1] - ΔT * REGION_C4[1]
    b2 = REGION_C2[2] - ΔT * REGION_C4[2]
    b3 = REGION_C2[3] - ΔT * REGION_C4[3]
    b4 = REGION_C2[4] - ΔT * REGION_C4[4]

    r2 = (a1 - a2) / (b1 - b2)
    r3 = (a2 - a3) / (b2 - b3)
    r4 = (a3 - a4) / (b3 - b4)

    # Identical to searchsortedlast([0.0, r2, r3, r4], wp)
    if wp >= r4
        return (a4 - b4 * wp) + unit_shift
    elseif wp >= r3
        return (a3 - b3 * wp) + unit_shift
    elseif wp >= r2
        return (a2 - b2 * wp) + unit_shift
    else
        return (a1 - b1 * wp) + unit_shift
    end
end

@inline celsius_to_kelvin(T::Float64) = T + 273.15
@inline kelvin_to_celsius(T::Float64) = T - 273.15

"""
Fox equation for monomer-plasticized glass transition temperature (°C).
"""
@inline function fox_tg_celsius(wp::Float64, tg_polymer_c::Float64, tg_monomer_c::Float64)
    w = clamp(wp, 0.0, 1.0)
    inv_tg = (w / celsius_to_kelvin(tg_polymer_c)) + ((1.0 - w) / celsius_to_kelvin(tg_monomer_c))
    return kelvin_to_celsius(1.0 / inv_tg)
end

"""
Oligomer radical diffusion coefficient (nm²/s) for chain length `zmer`.
"""
@inline function radical_diffusion_nm2s(wp::Float64, ΔT::Float64, zmer::Int)
    d_mon = 10.0 ^ log10D_monomer(wp, ΔT; unit_shift = 14.0)
    return d_mon / (Float64(zmer) ^ (0.5 + 1.75 * wp))
end

"""
Monomer propagation time interval (seconds) at polymer weight fraction `wp` and temperature `temp_c`.
"""
@inline function propagation_interval_sec(
    wp::Float64,
    temp_c::Float64;
    mw::Float64 = 142.2,
    kp_A::Float64 = 2.673e6,
    kp_Ea::Float64 = 22.36e3
)
    if wp >= 1.0 - 1e-12
        return Inf
    end
    R_gas = 8.314
    M = ((1.0 - wp) / mw) * 1000.0
    kp = kp_A * exp(-kp_Ea / (R_gas * celsius_to_kelvin(temp_c)))
    return 1.0 / (kp * M)
end

@inline function wp_piecewise_linear(
    wp_init::Float64,
    wp_end::Float64,
    start_time::Float64,
    end_time::Float64,
    cur_time::Float64
)
    if cur_time <= start_time || end_time <= start_time
        return wp_init
    elseif cur_time >= end_time
        return wp_end
    else
        return wp_init + (wp_end - wp_init) * ((cur_time - start_time) / (end_time - start_time))
    end
end

"""
Adaptive time step `τ` so a 3D random walk step stays within `max_step_nm` at confidence `confidence`
(without needing `Distributions.jl` via `erfinv`/rational normal quantile).
"""
function normal_quantile_upper(confidence::Float64)
    # Acklam rational approximation for standard normal inverse CDF at p = (1 + confidence) / 2
    c = clamp(confidence, 1e-6, 1.0 - 1e-6)
    p = 0.5 * (1.0 + c)
    # Rational approximation accurate to < 1.15e-9
    a = (-3.969683028665376e+01,  2.209460984245205e+02, -2.759285104469687e+02,
          1.383577518672690e+02, -3.066479806614716e+01,  2.506628277459239e+00)
    b = (-5.447609879822406e+01,  1.615858368580409e+02, -1.556989798598866e+02,
          6.680131188771972e+01, -1.328068155288572e+01)
    cc = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
          -2.549732539343734e+00,  4.374664141464968e+00,  2.938163982698783e+00)
    d = ( 7.784695709041462e-03,  3.224671290700398e-01,  2.445134137142996e+00,
          3.754408661907416e+00)
    p_low = 0.02425
    p_high = 1.0 - p_low
    if p < p_high
        q = p - 0.5
        r = q * q
        return (((((a[1]*r + a[2])*r + a[3])*r + a[4])*r + a[5])*r + a[6]) * q /
               (((((b[1]*r + b[2])*r + b[3])*r + b[4])*r + b[5])*r + 1.0)
    else
        q = sqrt(-2.0 * log(1.0 - p))
        return -(((((cc[1]*q + cc[2])*q + cc[3])*q + cc[4])*q + cc[5])*q + cc[6]) /
                 ((((d[1]*q + d[2])*q + d[3])*q + d[4])*q + 1.0)
    end
end

function min_time_for_stepsize(max_step_nm::Float64, d_rad_max::Float64; confidence::Float64 = 0.90)
    z_q = normal_quantile_upper(confidence)
    l2_std_tau1 = sqrt(6.0 * max(d_rad_max, 1e-30))
    denom = z_q * l2_std_tau1
    return (max_step_nm / denom) ^ 2
end

# ============================================================================
# 3. Configuration & Result Structures
# ============================================================================

struct LayerSpec
    r_inner::Float64
    r_outer::Float64
    tg::Float64
    wp_init::Float64
    wp_end::Float64
    name::String
end

Base.@kwdef struct SimConfig
    layers::Vector{LayerSpec}
    reaction_temp_c::Float64 = 70.0
    t_monomer_c::Float64 = -106.0
    use_fox_tg::Bool = false
    start_wp_time::Float64 = 0.0
    end_wp_time::Float64 = 1800.0
    mw::Float64 = 142.2
    kp_A::Float64 = 2.673e6
    kp_Ea::Float64 = 22.36e3

    n_radicals::Int = 500
    radical_radius_nm::Float64 = 0.75
    zmer_init::Int = 4
    n_prop_steps::Int = 20
    prop_mode::Symbol = :local        # :local (per-layer Wp) or :global (outer-layer Wp schedule)

    tau_mode::Symbol = :fixed_steps   # :fixed_steps or :adaptive_step
    n_time_steps::Int = 1000
    max_step_nm::Float64 = 30.0
    step_confidence::Float64 = 0.90
    allow_step_override::Bool = false # When false, steps > DEFAULT_STEP_CAP (50,000) are clamped with a warning

    init_mode::Symbol = :surface_random  # :surface_random, :surface_point, :uniform_volume, :custom_radius
    custom_init_radius_nm::Float64 = 0.0
    wall_collide::Symbol = :random       # :random, :rand_dir, :reflect
    each_step::Symbol = :random          # :random, :rand_dir, :ballistic

    max_recorded_trajectories::Int = 60
    max_recorded_frames::Int = 150
    seed::Int = 0                        # <= 0 means random seed
    use_multithreading::Bool = true
end

struct SimResult
    elapsed_ms::Float64
    threads_used::Int
    particle_radius_nm::Float64
    total_time_sec::Float64
    tau_sec::Float64
    n_steps::Int
    requested_n_steps::Int
    steps_were_clamped::Bool
    rms_step_init_nm::Float64

    layer_r_inner::Vector{Float64}
    layer_r_outer::Vector{Float64}
    layer_tg::Vector{Float64}
    layer_wp_init::Vector{Float64}
    layer_wp_end::Vector{Float64}
    layer_d_mon_init::Vector{Float64}
    layer_d_rad_init::Vector{Float64}

    final_min_depth::Vector{Float64}
    final_radius::Vector{Float64}
    final_min_layer::Vector{Int}
    final_zmer::Vector{Int}

    layer_dwell_sec::Vector{Float64}     # Mean dwell duration (s) per radical in each layer
    radial_bin_centers::Vector{Float64}  # 1 nm radial bins
    radial_dwell_sec::Vector{Float64}    # Mean dwell duration (s) per radical in each radial bin

    frame_times::Vector{Float64}
    frame_zmer_mean::Vector{Float64}
    frame_depth_quantiles::Matrix{Float64} # (5, n_frames) for [5%, 25%, 50%, 75%, 95%] of minDepth
    frame_layer_reach_frac::Matrix{Float64} # (n_layers, n_frames) fraction having reached <= layer l

    layer_rms_vel_sim::Vector{Float64}
    layer_rms_vel_theo::Vector{Float64}

    # Sampled 3D trajectories: (4, n_frames, n_sample) => [x, y, z, zmer]
    traj_coords::Array{Float64, 3}
end

# ============================================================================
# 4. Inner-Loop Multi-Layer Step Engine (Zero Heap Allocations!)
# ============================================================================

@inline function locate_layer(r_inner::Vector{Float64}, r::Float64)
    # searchsortedlast on small ascending r_inner
    L = length(r_inner)
    idx = 1
    @inbounds for k in 2:L
        if r >= r_inner[k]
            idx = k
        else
            break
        end
    end
    return idx
end

@inline function compute_layer_D_rad(
    layer_idx::Int,
    t::Float64,
    zmer::Int,
    cfg::SimConfig
)
    @inbounds lyr = cfg.layers[layer_idx]
    wp = wp_piecewise_linear(lyr.wp_init, lyr.wp_end, cfg.start_wp_time, cfg.end_wp_time, t)
    eff_tg = cfg.use_fox_tg ? fox_tg_celsius(wp, lyr.tg, cfg.t_monomer_c) : lyr.tg
    ΔT = cfg.reaction_temp_c - eff_tg
    return (wp, radical_diffusion_nm2s(wp, ΔT, zmer))
end

"""
Advance a single radical by `Δt` through concentric spherical shells and outer reflecting wall.
Updates `p`, `v`, `layer_idx`, `σx`, accumulates `dwell_layers` & `dwell_bins`, and returns
`(p, v, layer_idx, σx, min_depth_during_dt)`.
"""
function advance_radical_multilayer!(
    p::Vec3,
    v::Vec3,
    layer_idx::Int,
    σx::Float64,
    zmer::Int,
    t_cur::Float64,
    Δt::Float64,
    tau_ref::Float64,
    r_inner::Vector{Float64},
    R_particle::Float64,
    r_rad::Float64,
    cfg::SimConfig,
    dwell_layers::Vector{Float64},
    dwell_bins::Vector{Float64},
    rng::AbstractRNG
)
    tempΔt = Δt
    min_depth = norm3(p)
    L = length(r_inner)
    n_bins = length(dwell_bins)
    R_wall = max(1e-9, R_particle - r_rad)
    post_transition = false
    guard_iters = 0

    while tempΔt > 1e-18 && guard_iters < 256
        guard_iters += 1

        # Find earliest (or second earliest if post_transition) intersection across inner boundaries 2..L
        best_t = 1.0
        best_l = 0
        second_t = 1.0
        second_l = 0

        @inbounds for m in 2:L
            Rm = r_inner[m]
            t1, t2 = sphere_intersections(p, v, tempΔt, Rm)
            if t1 < best_t
                second_t = best_t; second_l = best_l
                best_t = t1; best_l = m
            elseif t1 < second_t
                second_t = t1; second_l = m
            end
            if t2 < best_t
                second_t = best_t; second_l = best_l
                best_t = t2; best_l = m
            elseif t2 < second_t
                second_t = t2; second_l = m
            end
        end

        trans_t = post_transition ? second_t : best_t
        hit_boundary = post_transition ? second_l : best_l

        if trans_t == 0.0 && hit_boundary > 0 && !post_transition
            # Immediate boundary transition
            inward = dot3(Vec3(0.0, 0.0, 0.0) - p, v) > 0.0
            new_layer = max(1, hit_boundary - (inward ? 1 : 0))
            if new_layer != layer_idx
                layer_idx = new_layer
                _, d_new = compute_layer_D_rad(layer_idx, t_cur, zmer, cfg)
                new_σx = sqrt(2.0 * d_new / tau_ref)
                if σx > 0.0
                    v = v * (new_σx / σx)
                end
                σx = new_σx
            end
            post_transition = true
            continue
        elseif trans_t < 1.0 && hit_boundary > 0
            # Check whether outer wall collision happens BEFORE layer intersection!
            p_end_try = p + v * (trans_t * tempΔt)
            if norm3(p_end_try) > R_wall + 1e-9
                # Wall hit occurs earlier
                trans_t = 1.0
            end
        end

        if trans_t < 1.0 && hit_boundary > 0
            dt_seg = trans_t * tempΔt
            p_next = p + v * dt_seg
            # Guard floating-point stagnation at grazing boundary
            if norm2(p_next - p) == 0.0 && trans_t < 1e-10
                v_norm = norm3(v)
                jump_dt = min(v_norm > 0.0 ? 1.0 / (v_norm * 1e8) : tempΔt * 1e-10, tempΔt * 1e-10)
                dt_seg = jump_dt
                p_next = p + v * dt_seg
            end
            min_depth = min(min_depth, closest_dist_to_origin(p, p_next))
            @inbounds dwell_layers[layer_idx] += dt_seg
            r_mid = 0.5 * (norm3(p) + norm3(p_next))
            b_idx = clamp(Int(floor(r_mid)) + 1, 1, n_bins)
            @inbounds dwell_bins[b_idx] += dt_seg

            p = p_next
            tempΔt -= dt_seg
            t_cur += dt_seg

            inward = dot3(Vec3(0.0, 0.0, 0.0) - p, v) > 0.0
            new_layer = max(1, hit_boundary - (inward ? 1 : 0))
            if new_layer != layer_idx
                layer_idx = new_layer
                _, d_new = compute_layer_D_rad(layer_idx, t_cur, zmer, cfg)
                new_σx = sqrt(2.0 * d_new / tau_ref)
                if σx > 0.0
                    v = v * (new_σx / σx)
                end
                σx = new_σx
            end
            post_transition = false
        else
            # Check outer particle wall collision
            p_try = p + v * tempΔt
            t_wall = 1.0
            if norm3(p_try) >= R_wall
                t1_w, _ = sphere_intersections(p, v, tempΔt, R_wall)
                t_wall = t1_w
            end
            dt_seg = t_wall * tempΔt
            p_next = p + v * dt_seg
            # Clamp strictly inside R_wall against floating point drift
            r_next = norm3(p_next)
            if r_next > R_wall
                p_next = p_next * ((R_wall * (1.0 - 1e-12)) / r_next)
            end

            min_depth = min(min_depth, closest_dist_to_origin(p, p_next))
            @inbounds dwell_layers[layer_idx] += dt_seg
            r_mid = 0.5 * (norm3(p) + norm3(p_next))
            b_idx = clamp(Int(floor(r_mid)) + 1, 1, n_bins)
            @inbounds dwell_bins[b_idx] += dt_seg

            p = p_next
            tempΔt -= dt_seg
            t_cur += dt_seg

            if t_wall < 1.0
                # Wall reflection / resampling
                n_inward = normalize3(Vec3(0.0, 0.0, 0.0) - p)
                if cfg.wall_collide == :reflect
                    v = v - (2.0 * dot3(n_inward, v)) * n_inward
                elseif cfg.wall_collide == :rand_dir
                    for _ in 1:32
                        v_cand = σx * sqrt(3.0) * random_unit_sphere(rng)
                        if dot3(v_cand, n_inward) > 0.0
                            v = v_cand
                            break
                        end
                    end
                    if dot3(v, n_inward) <= 0.0
                        v = v - (2.0 * dot3(n_inward, v)) * n_inward
                    end
                else # :random (3D Gaussian pointing inward)
                    for _ in 1:64
                        v_cand = random_gaussian_vec3(rng, σx)
                        if dot3(v_cand, n_inward) > 0.0
                            v = v_cand
                            break
                        end
                    end
                    if dot3(v, n_inward) <= 0.0
                        v = v - (2.0 * dot3(n_inward, v)) * n_inward
                    end
                end
            end
            post_transition = false
            if dt_seg <= 0.0 && t_wall == 0.0
                # Nudge inward slightly if stuck exactly on R_wall
                p = p * (1.0 - 1e-11)
            end
        end
    end

    return (p, v, layer_idx, σx, min_depth)
end

# ============================================================================
# 5. Top-Level Multi-Threaded Simulation Driver
# ============================================================================

function compute_reference_schedule(cfg::SimConfig)
    # Reference propagation schedule from outermost layer (used for total time T and :global mode)
    outer = cfg.layers[end]
    t = 0.0
    prop_times = Vector{Float64}(undef, cfg.n_prop_steps)
    for k in 1:cfg.n_prop_steps
        wp = wp_piecewise_linear(outer.wp_init, outer.wp_end, cfg.start_wp_time, cfg.end_wp_time, t)
        dt_p = propagation_interval_sec(wp, cfg.reaction_temp_c; mw = cfg.mw, kp_A = cfg.kp_A, kp_Ea = cfg.kp_Ea)
        if !isfinite(dt_p) || dt_p > 1e9
            resize!(prop_times, k - 1)
            break
        end
        t += dt_p
        prop_times[k] = t
    end
    # If outer layer had wp >= 1, fall back to minimum wp_init across layers so T > 0
    if t <= 0.0
        min_wp = minimum(l.wp_init for l in cfg.layers)
        dt_p = propagation_interval_sec(min(min_wp, 0.999), cfg.reaction_temp_c; mw = cfg.mw, kp_A = cfg.kp_A, kp_Ea = cfg.kp_Ea)
        t = dt_p * max(1, cfg.n_prop_steps)
        prop_times = collect(range(dt_p, t; length = max(1, cfg.n_prop_steps)))
    end
    return (t, prop_times)
end

function _simulate_chunk!(
    j_range::UnitRange{Int},
    cfg::SimConfig,
    r_inner::Vector{Float64},
    R_particle::Float64,
    r_rad::Float64,
    R_init_surface::Float64,
    tau::Float64,
    n_steps::Int,
    global_prop_schedule::Vector{Float64},
    frame_step_indices::Vector{Int},
    n_frames::Int,
    n_sample::Int,
    base_seed::UInt64,
    dwell_l::Vector{Float64},
    dwell_b::Vector{Float64},
    vel_sq::Vector{Float64},
    vel_cnt::Vector{Int},
    rad_frame_mindepth::Matrix{Float64},
    rad_frame_zmer::Matrix{Int},
    traj_coords::Array{Float64, 3},
    final_min_depth::Vector{Float64},
    final_radius::Vector{Float64},
    final_min_layer::Vector{Int},
    final_zmer::Vector{Int}
)
    L = length(r_inner)
    n_bins = length(dwell_b)
    local_dwell_l = zeros(Float64, L)
    local_dwell_b = zeros(Float64, n_bins)

    for j in j_range
        rng = MersenneTwister(base_seed + UInt64(j) * 0x9e3779b97f4a7c15)
        fill!(local_dwell_l, 0.0)
        fill!(local_dwell_b, 0.0)

        p = if cfg.init_mode == :surface_point
            Vec3(-R_init_surface, 0.0, 0.0)
        elseif cfg.init_mode == :uniform_volume
            r0 = R_init_surface * cbrt(rand(rng))
            r0 * random_unit_sphere(rng)
        elseif cfg.init_mode == :custom_radius
            r0 = clamp(cfg.custom_init_radius_nm, 0.0, R_init_surface)
            r0 * random_unit_sphere(rng)
        else
            R_init_surface * random_unit_sphere(rng)
        end

        r_init = norm3(p)
        layer_idx = locate_layer(r_inner, r_init)
        zmer = cfg.zmer_init
        _, d_cur = compute_layer_D_rad(layer_idx, 0.0, zmer, cfg)
        σx = sqrt(2.0 * d_cur / tau)
        v = random_gaussian_vec3(rng, σx)
        min_depth = r_init

        next_prop_idx = 1
        prop_hazard = 0.0

        frame_ptr = 1
        if frame_step_indices[1] == 0
            rad_frame_mindepth[1, j] = min_depth
            rad_frame_zmer[1, j] = zmer
            if j <= n_sample
                traj_coords[1, 1, j] = p.x
                traj_coords[2, 1, j] = p.y
                traj_coords[3, 1, j] = p.z
                traj_coords[4, 1, j] = Float64(zmer)
            end
            frame_ptr = 2
        end

        for step in 1:n_steps
            t_step_start = (step - 1) * tau

            _, d_cur = compute_layer_D_rad(layer_idx, t_step_start, zmer, cfg)
            σx = sqrt(2.0 * d_cur / tau)
            if cfg.each_step == :random
                v = random_gaussian_vec3(rng, σx)
            elseif cfg.each_step == :rand_dir
                v = (σx * sqrt(3.0)) * random_unit_sphere(rng)
            else
                vn = norm3(v)
                v = vn > 0.0 ? (v * (σx * sqrt(3.0) / vn)) : ((σx * sqrt(3.0)) * random_unit_sphere(rng))
            end

            if zmer == cfg.zmer_init
                vel_sq[layer_idx] += norm2(v)
                vel_cnt[layer_idx] += 1
            end

            if cfg.prop_mode == :global
                t_cur = t_step_start
                rem_tau = tau
                while next_prop_idx <= length(global_prop_schedule) &&
                      global_prop_schedule[next_prop_idx] <= t_cur + rem_tau + 1e-11 * tau
                    dt_pre = max(0.0, global_prop_schedule[next_prop_idx] - t_cur)
                    if dt_pre > 0.0
                        p, v, layer_idx, σx, seg_min = advance_radical_multilayer!(
                            p, v, layer_idx, σx, zmer, t_cur, dt_pre, tau,
                            r_inner, R_particle, r_rad, cfg, local_dwell_l, local_dwell_b, rng
                        )
                        min_depth = min(min_depth, seg_min)
                        t_cur += dt_pre
                        rem_tau -= dt_pre
                    end
                    zmer += 1
                    next_prop_idx += 1
                    _, d_new = compute_layer_D_rad(layer_idx, t_cur, zmer, cfg)
                    new_σx = sqrt(2.0 * d_new / tau)
                    if σx > 0.0
                        v = v * (new_σx / σx)
                    end
                    σx = new_σx
                end
                if rem_tau > 0.0
                    p, v, layer_idx, σx, seg_min = advance_radical_multilayer!(
                        p, v, layer_idx, σx, zmer, t_cur, rem_tau, tau,
                        r_inner, R_particle, r_rad, cfg, local_dwell_l, local_dwell_b, rng
                    )
                    min_depth = min(min_depth, seg_min)
                end
            else
                t_cur = t_step_start
                rem_tau = tau
                while rem_tau > 1e-18
                    wp_loc, _ = compute_layer_D_rad(layer_idx, t_cur, zmer, cfg)
                    dt_prop_loc = propagation_interval_sec(
                        wp_loc, cfg.reaction_temp_c;
                        mw = cfg.mw, kp_A = cfg.kp_A, kp_Ea = cfg.kp_Ea
                    )
                    dt_to_prop = isfinite(dt_prop_loc) ? ((1.0 - prop_hazard) * dt_prop_loc) : Inf
                    if dt_to_prop <= rem_tau + 1e-11 * tau && (zmer - cfg.zmer_init) < cfg.n_prop_steps
                        dt_pre = min(rem_tau, max(0.0, dt_to_prop))
                        if dt_pre > 0.0
                            p, v, layer_idx, σx, seg_min = advance_radical_multilayer!(
                                p, v, layer_idx, σx, zmer, t_cur, dt_pre, tau,
                                r_inner, R_particle, r_rad, cfg, local_dwell_l, local_dwell_b, rng
                            )
                            min_depth = min(min_depth, seg_min)
                            t_cur += dt_pre
                            rem_tau -= dt_pre
                        end
                        zmer += 1
                        prop_hazard = 0.0
                        _, d_new = compute_layer_D_rad(layer_idx, t_cur, zmer, cfg)
                        new_σx = sqrt(2.0 * d_new / tau)
                        if σx > 0.0
                            v = v * (new_σx / σx)
                        end
                        σx = new_σx
                    else
                        if isfinite(dt_prop_loc) && dt_prop_loc > 0.0
                            prop_hazard += rem_tau / dt_prop_loc
                        end
                        p, v, layer_idx, σx, seg_min = advance_radical_multilayer!(
                            p, v, layer_idx, σx, zmer, t_cur, rem_tau, tau,
                            r_inner, R_particle, r_rad, cfg, local_dwell_l, local_dwell_b, rng
                        )
                        min_depth = min(min_depth, seg_min)
                        rem_tau = 0.0
                    end
                end
            end

            if frame_ptr <= n_frames && step == frame_step_indices[frame_ptr]
                rad_frame_mindepth[frame_ptr, j] = min_depth
                rad_frame_zmer[frame_ptr, j] = zmer
                if j <= n_sample
                    traj_coords[1, frame_ptr, j] = p.x
                    traj_coords[2, frame_ptr, j] = p.y
                    traj_coords[3, frame_ptr, j] = p.z
                    traj_coords[4, frame_ptr, j] = Float64(zmer)
                end
                frame_ptr += 1
            end
        end

        final_min_depth[j] = min_depth
        final_radius[j] = norm3(p)
        final_min_layer[j] = locate_layer(r_inner, min_depth)
        final_zmer[j] = zmer

        @inbounds for l in 1:L
            dwell_l[l] += local_dwell_l[l]
        end
        @inbounds for b in 1:n_bins
            dwell_b[b] += local_dwell_b[b]
        end
    end
    return nothing
end

function run_simulation(cfg::SimConfig)
    t_start_ns = time_ns()
    @assert !isempty(cfg.layers) "At least one particle layer is required."

    L = length(cfg.layers)
    r_inner = [l.r_inner for l in cfg.layers]
    r_outer = [l.r_outer for l in cfg.layers]
    layer_tg = [l.tg for l in cfg.layers]
    layer_wp_init = [l.wp_init for l in cfg.layers]
    layer_wp_end = [l.wp_end for l in cfg.layers]
    R_particle = r_outer[end]

    layer_d_mon_init = Vector{Float64}(undef, L)
    layer_d_rad_init = Vector{Float64}(undef, L)
    for k in 1:L
        eff_tg = cfg.use_fox_tg ? fox_tg_celsius(layer_wp_init[k], layer_tg[k], cfg.t_monomer_c) : layer_tg[k]
        ΔT = cfg.reaction_temp_c - eff_tg
        layer_d_mon_init[k] = 10.0 ^ log10D_monomer(layer_wp_init[k], ΔT; unit_shift = 14.0)
        layer_d_rad_init[k] = radical_diffusion_nm2s(layer_wp_init[k], ΔT, cfg.zmer_init)
    end

    T_total, global_prop_schedule = compute_reference_schedule(cfg)

    default_step_cap = 50_000
    hard_step_ceiling = 10_000_000
    d_rad_max = maximum(layer_d_rad_init)
    if cfg.tau_mode == :adaptive_step
        tau_est = min_time_for_stepsize(cfg.max_step_nm, d_rad_max; confidence = cfg.step_confidence)
        raw_req = isfinite(tau_est) && tau_est > 0.0 ? ceil(T_total / tau_est) : Float64(default_step_cap)
        requested_steps = Int(clamp(raw_req, 10.0, Float64(hard_step_ceiling)))
    else
        requested_steps = clamp(cfg.n_time_steps, 10, hard_step_ceiling)
    end

    steps_were_clamped = false
    if !cfg.allow_step_override && requested_steps > default_step_cap
        steps_were_clamped = true
        n_steps_val = default_step_cap
        @warn "Requested $(requested_steps) time steps exceeds default safety cap ($(default_step_cap)); clamped to $(default_step_cap). Pass allow_step_override = true in SimConfig to run all $(requested_steps) steps."
    else
        n_steps_val = requested_steps
    end
    n_steps::Int = n_steps_val
    tau::Float64 = T_total / n_steps
    rms_step_init_nm::Float64 = sqrt(6.0 * d_rad_max * tau)

    # Downsampled frame indices for time-series charts and 3D trajectories
    n_frames_init = min(n_steps + 1, max(2, cfg.max_recorded_frames))
    frame_step_indices = unique!(round.(Int, range(0, n_steps; length = n_frames_init)))
    n_frames::Int = length(frame_step_indices)
    frame_times = [idx * tau for idx in frame_step_indices]

    N = cfg.n_radicals
    n_sample = min(N, max(0, cfg.max_recorded_trajectories))
    traj_coords = zeros(Float64, 4, n_frames, n_sample)

    final_min_depth = Vector{Float64}(undef, N)
    final_radius = Vector{Float64}(undef, N)
    final_min_layer = Vector{Int}(undef, N)
    final_zmer = Vector{Int}(undef, N)

    # Per-radical frame minDepth so we can compute exact quantiles & layer reach vs time cleanly across threads
    rad_frame_mindepth = Matrix{Float64}(undef, n_frames, N)
    rad_frame_zmer = Matrix{Int}(undef, n_frames, N)

    n_bins = max(1, Int(ceil(R_particle)))
    radial_bin_centers = [(b - 0.5) for b in 1:n_bins]

    n_Avail_Threads = cfg.use_multithreading ? Threads.nthreads() : 1
    n_chunks = min(N, max(1, n_Avail_Threads * 2))
    chunk_dwell_layers = [zeros(Float64, L) for _ in 1:n_chunks]
    chunk_dwell_bins = [zeros(Float64, n_bins) for _ in 1:n_chunks]
    chunk_vel_sq_sum = [zeros(Float64, L) for _ in 1:n_chunks]
    chunk_vel_count = [zeros(Int, L) for _ in 1:n_chunks]

    base_seed = cfg.seed > 0 ? UInt64(cfg.seed) : rand(RandomDevice(), UInt64)
    r_rad = min(cfg.radical_radius_nm, 0.45 * R_particle)
    R_init_surface = max(0.0, R_particle - r_rad * (1.0 + 1e-9))

    # Partition radicals across chunks
    chunk_size = cld(N, n_chunks)
    if cfg.use_multithreading && Threads.nthreads() > 1 && n_chunks > 1
        Threads.@threads for c in 1:n_chunks
            j_start = (c - 1) * chunk_size + 1
            j_end = min(N, c * chunk_size)
            if j_start <= j_end
                _simulate_chunk!(
                    j_start:j_end, cfg, r_inner, R_particle, r_rad, R_init_surface,
                    tau, n_steps, global_prop_schedule, frame_step_indices, n_frames, n_sample, base_seed,
                    chunk_dwell_layers[c], chunk_dwell_bins[c], chunk_vel_sq_sum[c], chunk_vel_count[c],
                    rad_frame_mindepth, rad_frame_zmer, traj_coords,
                    final_min_depth, final_radius, final_min_layer, final_zmer
                )
            end
        end
    else
        for c in 1:n_chunks
            j_start = (c - 1) * chunk_size + 1
            j_end = min(N, c * chunk_size)
            if j_start <= j_end
                _simulate_chunk!(
                    j_start:j_end, cfg, r_inner, R_particle, r_rad, R_init_surface,
                    tau, n_steps, global_prop_schedule, frame_step_indices, n_frames, n_sample, base_seed,
                    chunk_dwell_layers[c], chunk_dwell_bins[c], chunk_vel_sq_sum[c], chunk_vel_count[c],
                    rad_frame_mindepth, rad_frame_zmer, traj_coords,
                    final_min_depth, final_radius, final_min_layer, final_zmer
                )
            end
        end
    end

    # Aggregate statistics
    total_dwell_l = zeros(Float64, L)
    total_dwell_b = zeros(Float64, n_bins)
    total_vel_sq = zeros(Float64, L)
    total_vel_cnt = zeros(Int, L)
    for c in 1:n_chunks
        total_dwell_l .+= chunk_dwell_layers[c]
        total_dwell_b .+= chunk_dwell_bins[c]
        total_vel_sq .+= chunk_vel_sq_sum[c]
        total_vel_cnt .+= chunk_vel_count[c]
    end
    mean_dwell_l = total_dwell_l ./ N
    mean_dwell_b = total_dwell_b ./ N

    layer_rms_sim = [total_vel_cnt[l] > 0 ? sqrt(total_vel_sq[l] / total_vel_cnt[l]) : 0.0 for l in 1:L]
    layer_rms_theo = [sqrt(6.0 * layer_d_rad_init[l] / tau) for l in 1:L]

    qs = (0.05, 0.25, 0.50, 0.75, 0.95)
    frame_depth_quantiles = zeros(Float64, 5, n_frames)
    frame_layer_reach_frac = zeros(Float64, L, n_frames)
    frame_zmer_mean = zeros(Float64, n_frames)
    row_buf = Vector{Float64}(undef, N)

    for f in 1:n_frames
        @inbounds for j in 1:N
            row_buf[j] = rad_frame_mindepth[f, j]
        end
        sort!(row_buf)
        for (qi, q) in enumerate(qs)
            frame_depth_quantiles[qi, f] = quantile(row_buf, q; sorted = true)
        end
        for l in 1:L
            r_lim = r_outer[l]
            # Fraction of radicals whose deepest distance <= r_outer[l]
            cnt = searchsortedlast(row_buf, r_lim)
            frame_layer_reach_frac[l, f] = cnt / N
        end
        s_z = 0
        @inbounds for j in 1:N
            s_z += rad_frame_zmer[f, j]
        end
        frame_zmer_mean[f] = s_z / N
    end

    elapsed_ms = (time_ns() - t_start_ns) / 1e6

    return SimResult(
        elapsed_ms,
        cfg.use_multithreading ? Threads.nthreads() : 1,
        R_particle,
        T_total,
        tau,
        n_steps,
        requested_steps,
        steps_were_clamped,
        rms_step_init_nm,
        r_inner,
        r_outer,
        layer_tg,
        layer_wp_init,
        layer_wp_end,
        layer_d_mon_init,
        layer_d_rad_init,
        final_min_depth,
        final_radius,
        final_min_layer,
        final_zmer,
        mean_dwell_l,
        radial_bin_centers,
        mean_dwell_b,
        frame_times,
        frame_zmer_mean,
        frame_depth_quantiles,
        frame_layer_reach_frac,
        layer_rms_sim,
        layer_rms_theo,
        traj_coords
    )
end

"""
Generate a clean, reproducible standalone Julia script for any `SimConfig`.
"""
function generate_julia_script(cfg::SimConfig)
    lines = String[
        "# Auto-generated Multi-Layer Particle Radical Diffusion Script",
        "# Run with: julia --threads=auto custom_simulation.jl",
        "",
        "include(joinpath(@__DIR__, \"code\", \"fastSim.jl\"))",
        "using .ParticleSimEngine",
        "using DelimitedFiles",
        "",
        "layers = LayerSpec["
    ]
    for l in cfg.layers
        push!(lines, "    LayerSpec($(l.r_inner), $(l.r_outer), $(l.tg), $(l.wp_init), $(l.wp_end), $(repr(l.name))),")
    end
    push!(lines, "]")
    push!(lines, "")
    push!(lines, "cfg = SimConfig(")
    push!(lines, "    layers = layers,")
    push!(lines, "    reaction_temp_c = $(cfg.reaction_temp_c),")
    push!(lines, "    t_monomer_c = $(cfg.t_monomer_c),")
    push!(lines, "    use_fox_tg = $(cfg.use_fox_tg),")
    push!(lines, "    start_wp_time = $(cfg.start_wp_time),")
    push!(lines, "    end_wp_time = $(cfg.end_wp_time),")
    push!(lines, "    mw = $(cfg.mw),")
    push!(lines, "    n_radicals = $(cfg.n_radicals),")
    push!(lines, "    radical_radius_nm = $(cfg.radical_radius_nm),")
    push!(lines, "    zmer_init = $(cfg.zmer_init),")
    push!(lines, "    n_prop_steps = $(cfg.n_prop_steps),")
    push!(lines, "    prop_mode = $(repr(cfg.prop_mode)),")
    push!(lines, "    tau_mode = $(repr(cfg.tau_mode)),")
    push!(lines, "    n_time_steps = $(cfg.n_time_steps),")
    push!(lines, "    max_step_nm = $(cfg.max_step_nm),")
    if cfg.allow_step_override || cfg.n_time_steps > 50_000 || cfg.tau_mode == :adaptive_step
        push!(lines, "    allow_step_override = true,")
    end
    push!(lines, "    init_mode = $(repr(cfg.init_mode)),")
    push!(lines, "    wall_collide = $(repr(cfg.wall_collide)),")
    push!(lines, "    each_step = $(repr(cfg.each_step)),")
    push!(lines, ")")
    push!(lines, "")
    push!(lines, "result = run_simulation(cfg)")
    push!(lines, "println(\"Completed in \", round(result.elapsed_ms, digits=2), \" ms across \", result.threads_used, \" thread(s).\")")
    push!(lines, "println(\"Median deepest radius reached: \", round(result.frame_depth_quantiles[3, end], digits=2), \" nm\")")
    push!(lines, "writedlm(\"simulation_min_depths.csv\", result.final_min_depth, ',')")
    return join(lines, "\n")
end

end # module ParticleSimEngine
