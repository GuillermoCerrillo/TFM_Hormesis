#!/usr/bin/julia

### HORMESIS MODEL: ODE-TESTS
## Guillermo Cerrillo Sánchez
## December 2025

cd(@__DIR__)

using DelimitedFiles, DifferentialEquations, Printf, Dates
using Base.Threads

# ========== FUNCTIONS ========== #

function network_ode!(dX, X, p, t)
    I, k, K, k_stim, X1_max, Ka, drug, enzymes = p
    n_nodes = length(X)
    n_enzymes = size(I, 1)

    fill!(dX, 0.0)
    X2_inh = X[2] / (1 + Ka * drug)

    for j in 1:n_nodes
        for i in 1:n_enzymes
            sus = I[i, j] == 1 ? (1 - X[j]) : X[j]
            sus_inh = if i == 2
                X2_inh
            elseif i <= n_nodes
                X[i]
            else
                enzymes[i]
            end
            dX[j] += I[i, j] * sus * sus_inh * k[i, j] / (K[i, j] + sus)
        end
    end

    dX[1] += (X1_max - X[1]) * k_stim
    return nothing
end

function terminate_steady_discrete(du_norm_threshold, min_time=500.0)
    affect!(integrator) = terminate!(integrator)
    condition(u, t, integrator) = begin
        t < min_time && return false
        du = similar(u)
        integrator.f(du, u, integrator.p, t)
        maximum(abs.(du)) < du_norm_threshold
    end
    DiscreteCallback(condition, affect!)
end

function check_rise_fall(y; rel_threshold=0.05, abs_threshold=0.01,
                        bistability_sharpness=0.3, curvature_threshold=0.5)

    n = length(y)
    n < 3 && return "Neither"

    peak, well = maximum(y), minimum(y)
    y_start, y_end = y[1], y[end]
    peak_idx, well_idx = argmax(y), argmin(y)

    eps = 1e-12
    base_rise = max(y_start, y_end, eps)
    base_fall = max(min(y_start, y_end), eps)

    rel_rise = (peak - max(y_start, y_end)) / base_rise
    rel_fall = (min(y_start, y_end) - well) / base_fall

    abs_rise = abs(peak - max(y_start, y_end))
    abs_fall = abs(min(y_start, y_end) - well)

    rise_fall = (1 < peak_idx < n) && rel_rise > rel_threshold && abs_rise > abs_threshold
    fall_rise = (1 < well_idx < n) && rel_fall > rel_threshold && abs_fall > abs_threshold

    max_jump = 0.0
    jump_sign = 0
    for i in 1:(n-1)
        diff = y[i+1] - y[i]
        if abs(diff) > abs(max_jump)
            max_jump = diff
            jump_sign = sign(diff)
        end
    end

    y_range = peak - well
    y_range < eps && return "Neither"

    rel_jump = abs(max_jump) / y_range

    max_curv = 0.0
    for i in 2:(n-1)
        sd = y[i-1] - 2y[i] + y[i+1]
        abs(sd) > abs(max_curv) && (max_curv = sd)
    end
    rel_curv = abs(max_curv) / y_range

    bistable = (rel_jump > bistability_sharpness) || (rel_curv > curvature_threshold)
    hormetic = rise_fall || fall_rise

    if bistable && hormetic
        return jump_sign < 0 ? "Bistability-Fall" :
               jump_sign > 0 ? "Bistability-Rise" : "Bistability-Both"
    end

    rise_fall && fall_rise && return "Both"
    rise_fall && return "Rise-Fall"
    fall_rise && return "Fall-Rise"
    return "Neither"
end

# ========== CORE PROCESSING ========== #

function process_topology(topo, sets, inhs, topo_data, kinetic_data, michaelis_data,
                          enzymes, X0, tspan, k_stim, X1_max, Ka, callback, my_date)

    I = permutedims(reshape(Int8.(topo_data[topo, 1:27]), 3, 9))

    topo_counts = Dict(
        "Rise-Fall" => 0, "Fall-Rise" => 0, "Both" => 0, "Neither" => 0,
        "Bistability-Rise" => 0, "Bistability-Fall" => 0, "Bistability-Both" => 0
    )

    no_stdystt_count = 0
    interesting_sets = String[]

    min_valid_points = 20
    min_log_span = 1.0

    n_inhs = length(inhs)
    du_final = similar(X0)
    node3_vals = zeros(n_inhs)
    valid = falses(n_inhs)

    for (set_idx, set) in enumerate(sets)

        fill!(valid, false)

        k = permutedims(reshape(Float64.(kinetic_data[set, :]), 3, 9))
        K = permutedims(reshape(Float64.(michaelis_data[set, :]), 3, 9))

        for (i, drug) in enumerate(inhs)
            p = (I, k, K, k_stim, X1_max, Ka, drug, enzymes)
            prob = ODEProblem(network_ode!, X0, tspan, p)

            sol = solve(prob, AutoTsit5(Rosenbrock23()),
                        reltol=1e-8, abstol=1e-10,
                        callback=callback, save_everystep=false)

            network_ode!(du_final, sol.u[end], p, sol.t[end])

            if maximum(abs.(du_final)) <= std_th
                node3_vals[i] = sol.u[end][3]
                valid[i] = true
            end
        end

        idx = findall(valid)
        length(idx) < min_valid_points && (no_stdystt_count += 1; continue)

        inhs_valid = inhs[idx]
        log_span = log10(maximum(inhs_valid)) - log10(minimum(inhs_valid))
        log_span < min_log_span && (no_stdystt_count += 1; continue)

        behavior = check_rise_fall(node3_vals[idx])
        topo_counts[behavior] += 1
        behavior != "Neither" && push!(interesting_sets, "Set $set: $behavior\n")

        set_idx % 500 == 0 && println("T$(threadid()): Topo $topo – $set_idx/$(length(sets))")
    end

    report = "Rise/Fall Report for Topology $topo\n\n"
    report *= join(interesting_sets, "")
    report *= "\nSummary for Topology $topo:\n"
    for (k, v) in sort(collect(topo_counts))
        report *= "$k: $v cases\n"
    end
    report *= "\nDiscarded sets: $no_stdystt_count\n"

    write("topo_$(topo)_HormesisReport_$my_date.txt", report)
    println("T$(threadid()): ✓ Topo $topo DONE")
end

function generate_report_parallel(topologies, sets, args...)
    Threads.@threads for topo in topologies
        process_topology(topo, sets, args...)
    end
end

# ========== DATA & PARAMETERS ========== #

enzymes = readdlm("inisteady.txt")
topo_data = readdlm("topologies_new.txt")
kinetic_data = readdlm("kinetic.txt")
michaelis_data = readdlm("michaelis.txt")

kinetic_data[:, 10:27] .= 0.1
michaelis_data[:, 10:27] .= 0.5
kinetic_data[:, 5] .= 0.0
michaelis_data[:, 5] .= 0.0

X0 = enzymes[1:3]
k_stim = 0.1
X1_max = 0.5
Ka = 1.0
tspan = (0.0, 2000.0)
std_th = 1e-5

callback = terminate_steady_discrete(std_th, 500.0)
inhs = 10 .^ range(log10(0.05), log10(1000), length=30)

sets = 1:5000
topologies = 2576:2576#1:12#5346
my_date = Dates.format(Dates.today(), "yyyy-mm-dd")

# ========== MAIN ========== #

@time begin
    println("Starting Optimized Parallel Script")
    println("Threads: $(nthreads())\n")
    generate_report_parallel(topologies, sets, inhs,
        topo_data, kinetic_data, michaelis_data,
        enzymes, X0, tspan, k_stim, X1_max, Ka, callback, my_date)
    println("\n✓ Script Finished.")
end
