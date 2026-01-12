#!/usr/bin/julia

### HORMESIS MODEL: ODE-TESTS
## Guillermo Cerrillo Sánchez
## December 2025

# Change Current Working Directory to the sript's dir.
cd(@__DIR__)

import Pkg

packages = [
    "DelimitedFiles",
    "DifferentialEquations",
    "StaticArrays",
    "Plots",
    "Plots.Measures",
    "Printf",
    "Dates",
    "Random",
    "Statistics"
]

for pkg in packages
    try
        @eval using $(Symbol(pkg))
    catch e
        @info "Package $pkg not found. Installing..."
        Pkg.add(pkg)
        @eval using $(Symbol(pkg))
    end
end

using DelimitedFiles, DifferentialEquations, StaticArrays,
    Plots, Plots.PlotMeasures, Printf, Dates, Random, Statistics

# ========== FUNCTIONS ========== #

# OrdinaryDifferentialEquation (ODE)
function network_ode!(dX, X, p, t)
    I, k, K, k_stim, X1_max, Ka, drug, enzymes = p
    n_nodes = length(X)
    n_enzymes = size(I, 1)

    fill!(dX, 0.0)
    X2_inh = X[2] / (1 + Ka * drug)

    for j in 1:n_nodes
        for i in 1:n_enzymes
            sus = I[i, j] == 1 ? (1 - X[j]) : X[j]
            # If enzyme i exceeds number of nodes, use its constant activity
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


# Shorten sims if stdstt
#=function terminate_steady_discrete(du_norm_threshold=1e-4)
    affect!(integrator) = terminate!(integrator)
    condition(u, t, integrator) = begin
        du = similar(u)
        integrator.f(du, u, integrator.p, t)
        maximum(abs.(du)) < du_norm_threshold
    end
    DiscreteCallback(condition, affect!)
end=#

function terminate_steady_discrete(du_norm_threshold=std_th, min_time=500.0)
    affect!(integrator) = terminate!(integrator)
    condition(u, t, integrator) = begin
        if t < min_time
            return false
        end
        du = similar(u)
        integrator.f(du, u, integrator.p, t)
        maximum(abs.(du)) < du_norm_threshold
    end
    DiscreteCallback(condition, affect!)
end

# Check for Hormesis
function check_rise_fall(y; threshold=0.05)
    n = length(y)
    if n < 3
        return "Neither"
    end

    # Identify key extrema
    peak = maximum(y)
    well = minimum(y)
    y_start, y_end = y[1], y[end]

    # Compare internal peak/well to both endpoints
    # Make sure the extreme is *internal* (not at start or end)
    peak_idx = argmax(y)
    well_idx = argmin(y)

    rise_fall = (1 < peak_idx < n) && (peak - max(y_start, y_end) > threshold)
    fall_rise = (1 < well_idx < n) && (min(y_start, y_end) - well > threshold)

    #=println("Peak: ",peak)
    println("(REF+peak)/REF = ",(max(y_start, y_end)+peak)/max(y_start, y_end))
    println("peak-REF = ",peak - max(y_start, y_end))
    println("Well :",well)
    println("(REF-well)/REF = ",(min(y_start, y_end)-well)/min(y_start, y_end))
    println("REF-well = ",min(y_start, y_end)-well)
    println("\n")=#


    if rise_fall && fall_rise
        return "Both"
    elseif rise_fall
        return "Rise-Fall"
    elseif fall_rise
        return "Fall-Rise"
    else
        return "Neither"
    end
end

# Check for Hormesis (RELATIVE)
function check_rise_fall(y; threshold=0.05)
    n = length(y)
    if n < 3
        return "Neither"
    end

    peak = maximum(y)
    well = minimum(y)
    y_start, y_end = y[1], y[end]
    peak_idx = argmax(y)
    well_idx = argmin(y)

    #println("y_start :",y_start)
    #println("y_end   :",y_end)
    #println("Peak: ",peak)
    #println("rel_rise_start = ",(peak - y_start) / max(y_start, 1e-12))
    #println("rel_rise_end   = ",(peak - y_end)   / max(y_end, 1e-12))
    #println("Well :",well)
    #println("rel_fall_start = ",(y_start - well) / max(y_start, 1e-12))
    #println("rel_fall_end   = ",(y_end - well)   / max(y_end, 1e-12))
    #println("\n")

    eps_base = 1e-12

    # --- Rise-Fall ---
    rel_rise_start = (peak - y_start) / max(y_start, eps_base)
    rel_rise_end   = (peak - y_end)   / max(y_end, eps_base)
    rise_fall = (1 < peak_idx < n) && (rel_rise_start > threshold) && (rel_rise_end > threshold)

    # --- Fall-Rise ---
    rel_fall_start = (y_start - well) / max(y_start, eps_base)
    rel_fall_end   = (y_end - well)   / max(y_end, eps_base)
    fall_rise = (1 < well_idx < n) && (rel_fall_start > threshold) && (rel_fall_end > threshold)

    if rise_fall && fall_rise
        return "Both"
    elseif rise_fall
        return "Rise-Fall"
    elseif fall_rise
        return "Fall-Rise"
    else
        return "Neither"
    end
end

# Last iteration
function check_rise_fall(y; rel_threshold=0.05, abs_threshold=0.01)
    n = length(y)
    if n < 3
        return "Neither"
    end

    peak, well = maximum(y), minimum(y)
    y_start, y_end = y[1], y[end]
    peak_idx, well_idx = argmax(y), argmin(y)

    eps_base = 1e-12
    base_rise = max(y_start, y_end, eps_base)
    base_fall = max(min(y_start, y_end), eps_base)

    rel_rise = (peak - max(y_start, y_end)) / base_rise
    rel_fall = (min(y_start, y_end) - well) / base_fall

    abs_rise = abs(peak - max(y_start, y_end))
    abs_fall = abs(min(y_start, y_end) - well)

    rise_fall = (1 < peak_idx < n) && 
                (rel_rise > rel_threshold) && 
                (abs_rise > abs_threshold)

    fall_rise = (1 < well_idx < n) && 
                (rel_fall > rel_threshold) && 
                (abs_fall > abs_threshold)

    #println("Peak: ", peak, "  rel_rise=", rel_rise, "  abs_rise=", abs_rise)
    #println("Well: ", well, "  rel_fall=", rel_fall, "  abs_fall=", abs_fall, "\n")

    if rise_fall && fall_rise
        return "Both"
    elseif rise_fall
        return "Rise-Fall"
    elseif fall_rise
        return "Fall-Rise"
    else
        return "Neither"
    end
end

# MORE BEHAVIOURS
# Check for Hormesis and Bistability
function check_rise_fall(y; rel_threshold=0.05, abs_threshold=0.01, 
                        bistability_sharpness=0.3, curvature_threshold=0.5)
    n = length(y)
    if n < 3
        return "Neither"
    end

    peak, well = maximum(y), minimum(y)
    y_start, y_end = y[1], y[end]
    peak_idx, well_idx = argmax(y), argmin(y)

    eps_base = 1e-12
    base_rise = max(y_start, y_end, eps_base)
    base_fall = max(min(y_start, y_end), eps_base)

    rel_rise = (peak - max(y_start, y_end)) / base_rise
    rel_fall = (min(y_start, y_end) - well) / base_fall

    abs_rise = abs(peak - max(y_start, y_end))
    abs_fall = abs(min(y_start, y_end) - well)

    rise_fall = (1 < peak_idx < n) && 
                (rel_rise > rel_threshold) && 
                (abs_rise > abs_threshold)

    fall_rise = (1 < well_idx < n) && 
                (rel_fall > rel_threshold) && 
                (abs_fall > abs_threshold)

    # === BISTABILITY DETECTION ===
    
    # 1. Calculate maximum consecutive jump (first derivative)
    max_jump_up = 0.0
    max_jump_down = 0.0
    jump_up_idx = 0
    jump_down_idx = 0
    
    for i in 1:(n-1)
        diff = y[i+1] - y[i]
        if diff > max_jump_up
            max_jump_up = diff
            jump_up_idx = i
        end
        if diff < max_jump_down
            max_jump_down = diff
            jump_down_idx = i
        end
    end
    
    # Calculate the relative magnitude of the jump compared to total range
    y_range = maximum(y) - minimum(y)
    if y_range < eps_base
        return "Neither"
    end
    
    rel_jump_up = abs(max_jump_up) / y_range
    rel_jump_down = abs(max_jump_down) / y_range
    
    # 2. Calculate second derivative (curvature) for smoothness check
    high_curvature_up = false
    high_curvature_down = false
    
    if n > 3
        second_derivs = zeros(n-2)
        for i in 2:(n-1)
            second_derivs[i-1] = y[i-1] - 2*y[i] + y[i+1]
        end
        
        max_curvature_up = maximum(second_derivs)
        max_curvature_down = minimum(second_derivs)
        
        rel_curvature_up = abs(max_curvature_up) / y_range
        rel_curvature_down = abs(max_curvature_down) / y_range
        
        high_curvature_up = rel_curvature_up > curvature_threshold
        high_curvature_down = rel_curvature_down > curvature_threshold
    end
    
    # 3. Combine criteria: sharp jump OR high curvature indicates bistability
    # Only flag as bistability if it would have passed hormesis filters
    bistable_rise = (rel_jump_up > bistability_sharpness || high_curvature_up) && rise_fall
    bistable_fall = (rel_jump_down > bistability_sharpness || high_curvature_down) && fall_rise
    
    # === PRIORITY SYSTEM ===
    # Bistability > Hormesis > Neither
    
    if bistable_rise && bistable_fall
        return "Bistability-Both"
    elseif bistable_rise
        return "Bistability-Rise"
    elseif bistable_fall
        return "Bistability-Fall"
    elseif rise_fall && fall_rise
        return "Both"
    elseif rise_fall
        return "Rise-Fall"
    elseif fall_rise
        return "Fall-Rise"
    else
        return "Neither"
    end
end


# NEW BEHAVIOURS V2
function check_rise_fall(y; rel_threshold=0.05, abs_threshold=0.01, bistability_sharpness=0.3, curvature_threshold=0.5)
    n = length(y)
    if n < 3
        return "Neither"
    end

    peak, well = maximum(y), minimum(y)
    y_start, y_end = y[1], y[end]
    peak_idx, well_idx = argmax(y), argmin(y)

    eps_base = 1e-12
    base_rise = max(y_start, y_end, eps_base)
    base_fall = max(min(y_start, y_end), eps_base)

    rel_rise = (peak - max(y_start, y_end)) / base_rise
    rel_fall = (min(y_start, y_end) - well) / base_fall

    abs_rise = abs(peak - max(y_start, y_end))
    abs_fall = abs(min(y_start, y_end) - well)

    rise_fall = (1 < peak_idx < n) && 
                (rel_rise > rel_threshold) && 
                (abs_rise > abs_threshold)

    fall_rise = (1 < well_idx < n) && 
                (rel_fall > rel_threshold) && 
                (abs_fall > abs_threshold)

    # === BISTABILITY DETECTION ===

    # 1. Sharpest jump (first derivative)
    max_jump = 0.0
    max_jump_idx = 0
    jump_sign = 0

    for i in 1:(n-1)
        diff = y[i+1] - y[i]
        if abs(diff) > abs(max_jump)
            max_jump = diff
            max_jump_idx = i
            jump_sign = sign(diff)
        end
    end

    y_range = maximum(y) - minimum(y)
    if y_range < eps_base
        return "Neither"
    end
    rel_max_jump = abs(max_jump) / y_range

    # 2. Curvature (second derivative)
    max_curvature = 0.0
    curvature_sign = 0
    if n > 3
        for i in 2:(n-1)
            sd = y[i-1] - 2*y[i] + y[i+1]
            if abs(sd) > abs(max_curvature)
                max_curvature = sd
                curvature_sign = sign(sd)
            end
        end
    end
    rel_curvature = abs(max_curvature) / y_range

    # Use max of either jump or curvature
    bistability_detected = (rel_max_jump > bistability_sharpness) || (rel_curvature > curvature_threshold)
    # Only flag if meets hormesis filters
    hormesis_detected = rise_fall || fall_rise
    
    # Bistability direction *by actual strongest change*
    if bistability_detected && hormesis_detected
        if jump_sign < 0  # sharp DOWN
            return "Bistability-Fall"
        elseif jump_sign > 0  # sharp UP
            return "Bistability-Rise"
        else
            return "Bistability-Both"
        end
    end

    # Hormetic only
    if rise_fall && fall_rise
        return "Both"
    elseif rise_fall
        return "Rise-Fall"
    elseif fall_rise
        return "Fall-Rise"
    else
        return "Neither"
    end
end





function check_rise_fall(y; rel_threshold=0.05, abs_threshold=0.01, 
                        bistability_sharpness=0.3, curvature_threshold=0.5)
    n = length(y)
    if n < 3
        return "Neither"
    end

    peak, well = maximum(y), minimum(y)
    y_start, y_end = y[1], y[end]
    peak_idx, well_idx = argmax(y), argmin(y)

    eps_base = 1e-12
    base_rise = max(y_start, y_end, eps_base)
    base_fall = max(min(y_start, y_end), eps_base)

    rel_rise = (peak - max(y_start, y_end)) / base_rise
    rel_fall = (min(y_start, y_end) - well) / base_fall

    abs_rise = abs(peak - max(y_start, y_end))
    abs_fall = abs(min(y_start, y_end) - well)

    rise_fall = (1 < peak_idx < n) && 
                (rel_rise > rel_threshold) && 
                (abs_rise > abs_threshold)

    fall_rise = (1 < well_idx < n) && 
                (rel_fall > rel_threshold) && 
                (abs_fall > abs_threshold)

    max_jump = 0.0
    jump_sign = 0

    for i in 1:(n-1)
        diff = y[i+1] - y[i]
        if abs(diff) > abs(max_jump)
            max_jump = diff
            jump_sign = sign(diff)
        end
    end

    y_range = maximum(y) - minimum(y)
    if y_range < eps_base
        return "Neither"
    end
    rel_max_jump = abs(max_jump) / y_range

    max_curvature = 0.0
    if n > 3
        for i in 2:(n-1)
            sd = y[i-1] - 2*y[i] + y[i+1]
            if abs(sd) > abs(max_curvature)
                max_curvature = sd
            end
        end
    end
    rel_curvature = abs(max_curvature) / y_range

    bistability_detected = (rel_max_jump > bistability_sharpness) || (rel_curvature > curvature_threshold)
    hormesis_detected = rise_fall || fall_rise
    
    if bistability_detected && hormesis_detected
        if jump_sign < 0
            return "Bistability-Fall"
        elseif jump_sign > 0
            return "Bistability-Rise"
        else
            return "Bistability-Both"
        end
    end

    if rise_fall && fall_rise
        return "Both"
    elseif rise_fall
        return "Rise-Fall"
    elseif fall_rise
        return "Fall-Rise"
    else
        return "Neither"
    end
end





#=function check_rise_fall(y)
    peak = maximum(y)
    y_max_ref = maximum([y[1], y[end]])
    well = minimum(y)
    y_min_ref = minimum([y[1], y[end]])

    threshold = 0.01  # ignore tiny noise

    if ((y_max_ref + peak)/y_max_ref > threshold) && ((y_min_ref - well)/y_min_ref > threshold)
        return "Both"
    elseif (y_max_ref + peak)/y_max_ref > threshold
        return "Rise-Fall" # Inverted-U-shape
    elseif (y_min_ref - well)/y_min_ref > threshold
        return "Fall-Rise" # U-shape
    else
        return "Neither"
    end
end=#

# Plotting the Matrix's Heatmap
function heatmap_nodes(I_mtrx, topology)
	I_mtrx = I_mtrx[1:3,1:3]
	plt = heatmap(
		I_mtrx,
		color=cgrad([:red, :white, :green], [-1, 0, 1]),
		title="Topology $topology",
		clim=(-1, 1),
		xticks=([1,2,3]),
		yticks=([1,2,3]),
		size=(500, 400),
		yflip=true,
		colorbar=false
	)
	m, n = size(I_mtrx)
	vline!(0.5:(n+0.5), c=:black)
	hline!(0.5:(m+0.5), c=:black)
	plot!(legend=false)
    display(plt)
end

# Plotting the Matrix's Heatmap
function heatmap_background(I_mtrx, topology)
	I_mtrx = I_mtrx[1:9,1:3]
	plt = heatmap(
		I_mtrx,
		color=cgrad([:red, :white, :green], [-1, 0, 1]),
		title="Topology $topology",
		clim=(-1, 1),
		xticks=([1,2,3]),
		yticks=([1,2,3,4,5,6,7,8,9]),
		size=(500, 400),
		yflip=true,
		colorbar=false
	)
	m, n = size(I_mtrx)
	vline!(0.5:(n+0.5), c=:black)
	hline!(0.5:(m+0.5), c=:black)
	plot!(legend=false)
    display(plt)
end

# Plotting the dose-response curve
function plot_dose_response(sols, inhs, topo, set)
    n_nodes = length(sols[1].u[1])
    n_inhs = length(sols)

    # Preallocate array for final node values
    final_vals = zeros(n_inhs, n_nodes)
    for (idx, sol) in enumerate(sols)
        final_vals[idx, :] = sol.u[end]  # last time point only
    end

    data_1 = final_vals[:, 1]
    data_2 = final_vals[:, 2]
    data_3 = final_vals[:, 3]

    colors = [:orange, :magenta, :blue]
    node_labels = ["Input", "Target", "Output"]

    plt = plot(xscale=:log10, xlabel="Inhibitor concentration", ylabel="Node activity",
               title="Dose-response curve\nTopology $topo - Set $set")

    # Line plots with legend
    plot!(plt, inhs, data_1, color=colors[1], lw=2, label=node_labels[1])
    plot!(plt, inhs, data_2, color=colors[2], lw=2, label=node_labels[2])
    plot!(plt, inhs, data_3, color=colors[3], lw=2, label=node_labels[3])

    # Scatter overlay per node (color matches line)
    scatter!(plt, inhs, data_1, color=colors[1], ms=3, label="")
    scatter!(plt, inhs, data_2, color=colors[2], ms=3, label="")
    scatter!(plt, inhs, data_3, color=colors[3], ms=3, label="")

    # Logarithmic ticks
    xticks!([0.1, 1, 10, 100, 1000],
            ["0.1", "1", "10", "100", "1000"])

    plot!(plt, legend=:outerbottom, legendcolumns=3)  # legend only for the 3 lines

    display(plt)
end

# Plotting only the output node
function plot_output_node(sols, inhs, topo, set)
    n_nodes = length(sols[1].u[1])
    n_inhs = length(sols)

    # Preallocate array for final node values
    final_vals = zeros(n_inhs, n_nodes)
    for (idx, sol) in enumerate(sols)
        final_vals[idx, :] = sol.u[end]  # last time point only
    end

    data_3 = final_vals[:, 3]

    colors = [:blue]
    node_labels = ["Output"]

    plt = plot(xscale=:log10, tickfontsize = 20,
        bottom_margin = 20px, size=(1200, 500),
        xlabel="Inhibitor concentration", ylabel="Node activity",
        title="Dose-response curve\nTopology $topo - Set $set",)

    # Line plots with legend
    plot!(plt, inhs, data_3, color=colors[1], lw=2, label=node_labels[1])

    # Scatter overlay per node (color matches line)
    scatter!(plt, inhs, data_3, color=colors[1], ms=3, label="")

    # Logarithmic ticks
    xticks!([0.1, 1, 10, 100, 1000],
            ["0.1", "1", "10", "100", "1000"])

    plot!(plt, legend=false)

    display(plt)
end

# Plotting Node's evolution through time
function plot_timecourses(sols, inhs, topo, set)
    colors = [:orange, :magenta, :blue]
    node_labels = ["Input", "Target", "Output"]

    for (idx, sol) in enumerate(sols)
        plt = plot()
        for j in 1:3
            node_vals = getindex.(sol.u, j)
            plot!(plt, sol.t, node_vals, color=colors[j],
            lw=2, label=node_labels[j], legend=false,
            tickfontsize = 15)
        end

        # Optional subsampled scatter for visual clarity
        idx_sub = 1:50:length(sol.t)
        for j in 1:3
            node_vals = getindex.(sol.u, j)
            scatter!(plt, sol.t[idx_sub], node_vals[idx_sub], color=colors[j], ms=2, label="")
        end

        xlabel!(plt, "Time")
        ylabel!(plt, "Node activity")
        xlims!(0, 105)
        ylims!(0, 1)
        title!(plt, "Topology: $topo - Set: $set\nInhibitor = $(round(inhs[idx], sigdigits=3))")
        plot!(plt, legend=:outerbottom, legendcolumns=3)  # legend only for the 3 lines

        display(plt)
        savefig(plt, "Topo_$(topo)_Set_$(set)_Inh_$(round(inhs[idx], sigdigits=3)).svg")
    end
end


function check_evolution(topologies, sets)

    min_valid_points = 20
    min_log_span = 1.0

    for topo in topologies
        I = permutedims(reshape(Int8.(topo_data[topo, 1:27]), 3, 9))
        heatmap_background(I, topo)

        for set in sets
            sols = Vector{ODESolution}()
            inhs_valid = Float64[]
            node3_vals = Float64[]

            k = permutedims(reshape(Float64.(kinetic_data[set, :]), 3, 9))
            K = permutedims(reshape(Float64.(michaelis_data[set, :]), 3, 9))

            for drug in inhs
                p = (I, k, K, k_stim, X1_max, Ka, drug, enzymes)
                prob = ODEProblem(network_ode!, X0, tspan, p)

                sol = solve(prob, AutoTsit5(Rosenbrock23()),
                            reltol=1e-8, abstol=1e-10,
                            callback=callback, saveat=1.0)

                du = similar(sol.u[end])
                network_ode!(du, sol.u[end], p, sol.t[end])

                if maximum(abs.(du)) ≤ std_th
                    push!(sols, sol)
                    push!(inhs_valid, drug)
                    push!(node3_vals, sol.u[end][3])
                end
            end

            length(node3_vals) < min_valid_points && continue

            log_span = log10(maximum(inhs_valid)) - log10(minimum(inhs_valid))
            log_span < min_log_span && continue

            behavior = check_rise_fall(node3_vals)
            @printf("Topo %d - Set %d: %s\n", topo, set, behavior)

            if behavior != "Neither"
                plot_dose_response(sols, inhs_valid, topo, set)
                plot_output_node(sols, inhs_valid, topo, set)
                plot_timecourses(sols, inhs_valid, topo, set)
            end
        end
    end
end


# Write report with hormesis-hitting sets
function generate_report(topologies, sets; file_name="HormesisReport.txt")

    min_valid_points = 20
    min_log_span = 1.0

    for topo in topologies
        I = permutedims(reshape(Int8.(topo_data[topo, 1:27]), 3, 9))

        open("topo_$(topo)_$file_name", "w") do file
            write(file, "Rise/Fall Report for Topology $topo\n\n")

            topo_counts = Dict(
                "Rise-Fall" => 0, "Fall-Rise" => 0, "Both" => 0, "Neither" => 0,
                "Bistability-Rise" => 0, "Bistability-Fall" => 0, "Bistability-Both" => 0
            )

            discarded = 0

            for set in sets
                node3_vals = Float64[]
                inhs_valid = Float64[]

                k = permutedims(reshape(Float64.(kinetic_data[set, :]), 3, 9))
                K = permutedims(reshape(Float64.(michaelis_data[set, :]), 3, 9))

                for drug in inhs
                    p = (I, k, K, k_stim, X1_max, Ka, drug, enzymes)
                    prob = ODEProblem(network_ode!, X0, tspan, p)

                    sol = solve(prob, AutoTsit5(Rosenbrock23()),
                                reltol=1e-8, abstol=1e-10,
                                callback=callback)

                    du = similar(sol.u[end])
                    network_ode!(du, sol.u[end], p, sol.t[end])

                    if maximum(abs.(du)) ≤ std_th
                        push!(node3_vals, sol.u[end][3])
                        push!(inhs_valid, drug)
                    end
                end

                if length(node3_vals) < min_valid_points
                    discarded += 1
                    continue
                end

                log_span = log10(maximum(inhs_valid)) - log10(minimum(inhs_valid))
                log_span < min_log_span && (discarded += 1; continue)

                behavior = check_rise_fall(node3_vals)
                topo_counts[behavior] += 1

                behavior != "Neither" && write(file, "Set $set: $behavior\n")
            end

            write(file, "\nSummary:\n")
            for (k, v) in topo_counts
                write(file, "$k: $v\n")
            end
            write(file, "\nDiscarded sets: $discarded\n")
        end
    end
end


# ========== READ FILES ========== #

enzymes = readdlm("inisteady.txt")
topo_data = readdlm("topologies_new.txt")
kinetic_data = readdlm("kinetic.txt")
michaelis_data = readdlm("michaelis.txt")
kinetic_data[:, 10:27] .= 0.1
michaelis_data[:, 10:27] .= 0.5
kinetic_data[:, 5] .= 0.0
michaelis_data[:, 5] .= 0.0
#michaelis_data[:, 4] .= 0.001 
#michaelis_data[:, 7] .= 0.001

# ========== PARAMETERS ========== #

my_date = Dates.format(Dates.today(), "yyyy-mm-dd")
X0 = enzymes[1:3]  # Initial Conditions
n_nodes = 3
n_enzymes = 9
k_stim = 0.1
X1_max = 0.5
Ka = 1.0
tspan = (0.0, 2000.0)
std_th = 1e-5 # Steady State Threshold
callback = terminate_steady_discrete(std_th)
inhs = 10 .^ range(log10(0.05), log10(1000), length=30)


sets = 1:5000
#sets = [888,2624,2681,3023,3580,4017,4559]
#sets = [64, 100, 408, 436]
sets = 4597:4597 #4970:4970 #242 #5000 #34597 #4833 #1535#(for topo 1133)
topo_start = 2576 #1326 #2453 #2576 #2651 #4359 #1133 #4359
topo_end = 2576 #1326 #2453 #2576 #2651 #4359 #1133 #4359
topologies = topo_start:topo_end

# ==================== MAIN ==================== # 

@time begin
    println("Starting Script\n")
    check_evolution(topologies, sets)
    #generate_report(topologies, sets; file_name = "HormesisReport_$my_date.txt")
    println("\nScript Finished.")
end

#==========================================================#
