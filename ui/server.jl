# ============================================================================
# Particle Radical Diffusion Simulation — Zero-Dependency Julia Local UI Server
# Launch with: julia --threads=auto ui/server.jl
# ============================================================================

using Sockets
using Dates
using Printf
using DelimitedFiles

const UI_DIR = @__DIR__
const ROOT_DIR = dirname(UI_DIR)

include(joinpath(ROOT_DIR, "code", "fastSim.jl"))
include(joinpath(UI_DIR, "json_utils.jl"))

using .ParticleSimEngine
using .MiniJSON

num_val(d::AbstractDict, key::String, default::Float64) = haskey(d, key) && d[key] !== nothing ? Float64(d[key]) : default
int_val(d::AbstractDict, key::String, default::Int) = haskey(d, key) && d[key] !== nothing ? Int(round(Float64(d[key]))) : default
bool_val(d::AbstractDict, key::String, default::Bool) = haskey(d, key) && d[key] !== nothing ? Bool(d[key]) : default
str_val(d::AbstractDict, key::String, default::String) = haskey(d, key) && d[key] !== nothing ? string(d[key]) : default

function dict_to_sim_config(payload::Dict{String, Any})
    raw_layers = get(payload, "layers", Any[])
    isempty(raw_layers) && error("Configuration must specify at least 1 particle layer.")

    layers = LayerSpec[]
    prev_r = 0.0
    for (idx, item) in enumerate(raw_layers)
        r_out = num_val(item, "r_outer", prev_r + 10.0)
        r_out <= prev_r && error("Layer $idx outer radius ($r_out nm) must exceed inner radius ($prev_r nm).")
        tg = num_val(item, "tg", 45.1)
        wp_init = clamp(num_val(item, "wp_init", 0.80), 0.0, 0.999999)
        wp_end = clamp(num_val(item, "wp_end", 1.0), 0.0, 1.0)
        lname = str_val(item, "name", idx == 1 ? "Core" : "Shell $(idx - 1)")
        push!(layers, LayerSpec(prev_r, r_out, tg, wp_init, wp_end, lname))
        prev_r = r_out
    end

    return SimConfig(
        layers = layers,
        reaction_temp_c = num_val(payload, "reaction_temp_c", 70.0),
        t_monomer_c = num_val(payload, "t_monomer_c", -106.0),
        use_fox_tg = bool_val(payload, "use_fox_tg", false),
        start_wp_time = max(0.0, num_val(payload, "start_wp_time", 0.0)),
        end_wp_time = max(1e-6, num_val(payload, "end_wp_time", 1800.0)),
        mw = max(1.0, num_val(payload, "mw", 142.2)),
        kp_A = max(1.0, num_val(payload, "kp_A", 2.673e6)),
        kp_Ea = max(0.0, num_val(payload, "kp_Ea", 22.36e3)),
        n_radicals = clamp(int_val(payload, "n_radicals", 500), 1, 100_000),
        radical_radius_nm = max(0.0, num_val(payload, "radical_radius_nm", 0.75)),
        zmer_init = max(1, int_val(payload, "zmer_init", 4)),
        n_prop_steps = clamp(int_val(payload, "n_prop_steps", 20), 1, 10_000),
        prop_mode = Symbol(str_val(payload, "prop_mode", "local")),
        tau_mode = Symbol(str_val(payload, "tau_mode", "fixed_steps")),
        n_time_steps = clamp(int_val(payload, "n_time_steps", 1000), 10, 10_000_000),
        max_step_nm = max(0.1, num_val(payload, "max_step_nm", 30.0)),
        step_confidence = clamp(num_val(payload, "step_confidence", 0.90), 0.1, 0.9999),
        allow_step_override = bool_val(payload, "allow_step_override", false),
        init_mode = Symbol(str_val(payload, "init_mode", "surface_random")),
        custom_init_radius_nm = max(0.0, num_val(payload, "custom_init_radius_nm", 0.0)),
        wall_collide = Symbol(str_val(payload, "wall_collide", "random")),
        each_step = Symbol(str_val(payload, "each_step", "random")),
        max_recorded_trajectories = clamp(int_val(payload, "max_recorded_trajectories", 60), 0, 300),
        max_recorded_frames = clamp(int_val(payload, "max_recorded_frames", 150), 10, 500),
        seed = int_val(payload, "seed", 0),
        use_multithreading = bool_val(payload, "use_multithreading", true)
    )
end

function sim_result_to_dict(res::SimResult)
    n_frames = length(res.frame_times)
    n_layers = length(res.layer_r_inner)
    n_sample = size(res.traj_coords, 3)

    # Convert matrices to nested vectors for clean JSON consumption
    quantiles_by_q = [collect(res.frame_depth_quantiles[q, :]) for q in 1:5]
    layer_reach = [collect(res.frame_layer_reach_frac[l, :]) for l in 1:n_layers]

    # Flatten trajectories per radical: each trajectory is [[x, y, z, zmer], ...] across frames
    trajectories = Vector{Vector{Vector{Float64}}}(undef, n_sample)
    for j in 1:n_sample
        frames_j = Vector{Vector{Float64}}(undef, n_frames)
        for f in 1:n_frames
            frames_j[f] = [
                round(res.traj_coords[1, f, j], digits = 3),
                round(res.traj_coords[2, f, j], digits = 3),
                round(res.traj_coords[3, f, j], digits = 3),
                res.traj_coords[4, f, j]
            ]
        end
        trajectories[j] = frames_j
    end

    # Layer reach counts (exact deepest layer reached)
    deepest_layer_counts = zeros(Int, n_layers)
    for ml in res.final_min_layer
        if 1 <= ml <= n_layers
            deepest_layer_counts[ml] += 1
        end
    end

    return Dict{String, Any}(
        "engine" => "julia",
        "julia_version" => string(VERSION),
        "elapsed_ms" => round(res.elapsed_ms, digits = 2),
        "threads_used" => res.threads_used,
        "particle_radius_nm" => res.particle_radius_nm,
        "total_time_sec" => res.total_time_sec,
        "tau_sec" => res.tau_sec,
        "n_steps" => res.n_steps,
        "requested_n_steps" => res.requested_n_steps,
        "steps_were_clamped" => res.steps_were_clamped,
        "step_cap" => 50_000,
        "rms_step_init_nm" => round(res.rms_step_init_nm, digits = 4),
        "layer_r_inner" => res.layer_r_inner,
        "layer_r_outer" => res.layer_r_outer,
        "layer_tg" => res.layer_tg,
        "layer_wp_init" => res.layer_wp_init,
        "layer_wp_end" => res.layer_wp_end,
        "layer_d_mon_init" => res.layer_d_mon_init,
        "layer_d_rad_init" => res.layer_d_rad_init,
        "final_min_depth" => [round(x, digits = 4) for x in res.final_min_depth],
        "final_radius" => [round(x, digits = 4) for x in res.final_radius],
        "final_min_layer" => res.final_min_layer,
        "final_zmer" => res.final_zmer,
        "deepest_layer_counts" => deepest_layer_counts,
        "layer_dwell_sec" => res.layer_dwell_sec,
        "radial_bin_centers" => res.radial_bin_centers,
        "radial_dwell_sec" => res.radial_dwell_sec,
        "frame_times" => res.frame_times,
        "frame_zmer_mean" => res.frame_zmer_mean,
        "frame_depth_quantiles" => quantiles_by_q,
        "frame_layer_reach_frac" => layer_reach,
        "layer_rms_vel_sim" => res.layer_rms_vel_sim,
        "layer_rms_vel_theo" => res.layer_rms_vel_theo,
        "trajectories" => trajectories
    )
end

function send_http_response(sock::TCPSocket, status_code::Int, status_text::String, content_type::String, body::Vector{UInt8})
    header = string(
        "HTTP/1.1 ", status_code, " ", status_text, "\r\n",
        "Content-Type: ", content_type, "\r\n",
        "Content-Length: ", length(body), "\r\n",
        "Access-Control-Allow-Origin: *\r\n",
        "Access-Control-Allow-Methods: GET, POST, OPTIONS\r\n",
        "Access-Control-Allow-Headers: Content-Type\r\n",
        "Cache-Control: no-store\r\n",
        "Connection: close\r\n\r\n"
    )
    write(sock, header)
    !isempty(body) && write(sock, body)
    flush(sock)
end

send_json(sock::TCPSocket, status_code::Int, obj) =
    send_http_response(sock, status_code, status_code == 200 ? "OK" : "Error", "application/json; charset=utf-8", Vector{UInt8}(codeunits(to_json(obj))))

function mime_for_path(p::String)
    endswith(p, ".html") && return "text/html; charset=utf-8"
    endswith(p, ".css")  && return "text/css; charset=utf-8"
    endswith(p, ".js")   && return "application/javascript; charset=utf-8"
    endswith(p, ".svg")  && return "image/svg+xml"
    endswith(p, ".json") && return "application/json; charset=utf-8"
    return "application/octet-stream"
end

function read_http_request(sock::TCPSocket)
    req_line = readline(sock; keep = false)
    isempty(req_line) && return nothing
    parts = split(req_line)
    length(parts) < 2 && return nothing
    method = uppercase(String(parts[1]))
    raw_target = String(parts[2])
    path = split(raw_target, '?')[1]

    content_length = 0
    while !eof(sock)
        hline = readline(sock; keep = false)
        isempty(hline) && break
        kv = split(hline, ':'; limit = 2)
        if length(kv) == 2 && lowercase(strip(kv[1])) == "content-length"
            content_length = something(tryparse(Int, strip(kv[2])), 0)
        end
    end

    body_bytes = content_length > 0 ? read(sock, content_length) : UInt8[]
    return (method = method, path = path, body = String(body_bytes))
end

const SAVED_PRESETS_FILE = joinpath(UI_DIR, "saved_presets.json")

function load_saved_presets()
    if isfile(SAVED_PRESETS_FILE)
        try
            raw = read(SAVED_PRESETS_FILE, String)
            parsed = parse_json(raw)
            return parsed isa AbstractVector ? parsed : Any[]
        catch
            return Any[]
        end
    end
    return Any[]
end

function write_saved_presets(presets)
    open(SAVED_PRESETS_FILE, "w") do io
        write(io, to_json(presets))
    end
end

function handle_client(sock::TCPSocket)
    try
        req = read_http_request(sock)
        req === nothing && return

        if req.method == "OPTIONS"
            send_http_response(sock, 204, "No Content", "text/plain", UInt8[])
            return
        end

        if req.method == "GET" && req.path == "/api/status"
            send_json(sock, 200, Dict(
                "ok" => true,
                "engine" => "julia",
                "julia_version" => string(VERSION),
                "threads" => Threads.nthreads(),
                "cpu_threads" => Sys.CPU_THREADS
            ))
            return
        elseif req.method == "GET" && req.path == "/api/presets"
            send_json(sock, 200, Dict("ok" => true, "presets" => load_saved_presets()))
            return
        elseif req.method == "POST" && req.path == "/api/presets"
            payload = parse_json(req.body)
            presets = get(payload, "presets", Any[])
            presets isa AbstractVector || error("Expected 'presets' array")
            write_saved_presets(presets)
            send_json(sock, 200, Dict("ok" => true, "count" => length(presets)))
            return
        elseif req.method == "POST" && req.path == "/api/simulate"
            payload = parse_json(req.body)
            cfg = dict_to_sim_config(payload)
            res = run_simulation(cfg)
            send_json(sock, 200, Dict("ok" => true, "result" => sim_result_to_dict(res)))
            return
        elseif req.method == "POST" && req.path == "/api/export_script"
            payload = parse_json(req.body)
            cfg = dict_to_sim_config(payload)
            code_str = generate_julia_script(cfg)
            send_json(sock, 200, Dict("ok" => true, "script" => code_str))
            return
        elseif req.method == "POST" && req.path == "/api/save_csv"
            payload = parse_json(req.body)
            cfg = dict_to_sim_config(payload)
            res = run_simulation(cfg)
            out_dir = joinpath(ROOT_DIR, "data", "ui_exports")
            mkpath(out_dir)
            fname = "sim_" * Dates.format(now(), "yyyymmdd_HHMMSS") * ".csv"
            fpath = joinpath(out_dir, fname)
            open(fpath, "w") do io
                println(io, "radical_id,deepest_radius_nm,final_radius_nm,deepest_layer,final_zmer")
                for j in eachindex(res.final_min_depth)
                    println(io, j, ",", res.final_min_depth[j], ",", res.final_radius[j], ",", res.final_min_layer[j], ",", res.final_zmer[j])
                end
            end
            send_json(sock, 200, Dict("ok" => true, "saved_path" => fpath, "result" => sim_result_to_dict(res)))
            return
        elseif req.method == "GET"
            rel = req.path == "/" ? "index.html" : lstrip(req.path, '/')
            # Prevent directory traversal
            occursin("..", rel) && (send_json(sock, 403, Dict("ok" => false, "error" => "Forbidden")); return)
            file_path = joinpath(UI_DIR, rel)
            if isfile(file_path)
                send_http_response(sock, 200, "OK", mime_for_path(file_path), read(file_path))
                return
            end
            send_json(sock, 404, Dict("ok" => false, "error" => "Not found: $(req.path)"))
            return
        end

        send_json(sock, 405, Dict("ok" => false, "error" => "Method not allowed"))
    catch err
        try
            send_json(sock, 400, Dict("ok" => false, "error" => sprint(showerror, err)))
        catch
        end
    finally
        try close(sock) catch end
    end
end

function start_server(; port::Int = 8088, open_browser::Bool = false)
    print("Warming up Julia JIT simulation kernel... ")
    warmup_cfg = SimConfig(
        layers = [LayerSpec(0.0, 51.0, 25.4, 0.8, 1.0, "Core"), LayerSpec(51.0, 62.0, 102.1, 0.85, 1.0, "Shell")],
        n_radicals = 4,
        n_time_steps = 12,
        n_prop_steps = 3,
        max_recorded_trajectories = 2,
        max_recorded_frames = 6
    )
    run_simulation(warmup_cfg)
    println("ready!")

    server = nothing
    bound_port = port
    for candidate_port in port:(port + 15)
        try
            server = listen(IPv4("127.0.0.1"), candidate_port)
            bound_port = candidate_port
            break
        catch err
            if candidate_port == port + 15
                rethrow(err)
            end
        end
    end
    url = "http://127.0.0.1:$bound_port"
    println("==================================================================")
    println(" Particle Radical Diffusion Simulator UI")
    println(" Julia $(VERSION) | Active Threads: $(Threads.nthreads()) / $(Sys.CPU_THREADS)")
    println(" Open in browser: $url")
    println(" Press Ctrl+C to stop.")
    println("==================================================================")
    flush(stdout)

    if open_browser && Sys.iswindows()
        try
            run(`cmd /c start "" $url`; wait = false)
        catch
        end
    end

    while isopen(server)
        sock = accept(server)
        @async handle_client(sock)
    end
end

function cli_main(args::Vector{String})
    port = 8088
    open_b = false
    for arg in args
        if startswith(arg, "--port=")
            port = parse(Int, split(arg, '=')[2])
        elseif arg == "--open"
            open_b = true
        end
    end
    start_server(port = port, open_browser = open_b)
end

if abspath(PROGRAM_FILE) == @__FILE__
    cli_main(ARGS)
end
