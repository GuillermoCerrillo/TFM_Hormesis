#!/usr/bin/julia

# file: new_results_stepwise_v3.jl
cd(@__DIR__)

import Pkg

packages = [
    "DelimitedFiles",
    "CSV",
    "DataFrames",
    "Glob",
    "Statistics",
    "Plots",
    "StatsPlots",
    "StatsBase"
    # "CairoMakie"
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

# -------------------------
# Config
# -------------------------
REPORTS_DIR = "Reports_2025-12-19"
TOPO_FILE = "topologies_new.txt"
REPORT_TSV = "stepwise_filtered_report.tsv"
HEATMAP_DIR = "new_heatmaps_stepwise_5%"

kinetic_data = readdlm("kinetic.txt")
michaelis_data = readdlm("michaelis.txt")
kinetic_data[:, 5] .= 0.0
michaelis_data[:, 5] .= 0.0
#michaelis_data[:, 4] .= 0.001
kinetic_data[:, 10:27] .= 0.1
michaelis_data[:, 10:27] .= 0.5

tol = 1e-6
metric_choice = :combined_per_param     # used in redundancy pruning
prune_thresh = 0.05              # 5% threshold for redundancy pruning
hormesis_threshold = 0.001   # 0.1% threshold for filtering

# -------------------------
# Load topology definitions
# -------------------------
println("Loading topologies from: $TOPO_FILE")
topo_data = Array{Int64}(readdlm(TOPO_FILE, '\t'))
n_topos = size(topo_data, 1)
if size(topo_data,2) < 9
    error("topologies file must have at least 9 columns")
end

# for last plots
og_links_presence = vec(sum(abs.(topo_data[:, 1:9]) .> 0, dims=2))

# -------------------------
# Collect & parse report files (robust)
# -------------------------
files = glob("*.txt", REPORTS_DIR)
if isempty(files)
    error("No report files found in $REPORTS_DIR")
end

# safe extraction of topo id (will put non-matching at the end)
sort!(files, by = f -> begin
    m = match(r"topo_(\d+)", basename(f))
    m === nothing ? typemax(Int) : parse(Int, m.captures[1])
end)

println("Found $(length(files)) .txt files (example names):")
for f in files[1:min(end,20)]
    println("  ", basename(f))
end

n_sets = 5000
M = zeros(Int, n_topos, n_sets)

behavior_map = Dict(
    "Rise-Fall" => 1,
    "Fall-Rise" => 2,
    "Bistability-Fall" => 3,
    "Bistability-Rise" => 4,
    "Both" => 5,
    "Bistability-Both" => 6,
    "Neither" => 0    # optional if you want an explicit code for "Neither"
)

# CORRECT regex (case-insensitive) for lines like: "Set 18: Rise-Fall"
set_regex = r"(?i)^\s*Set\s+(\d+)\s*[:=-]\s*(.+)$"

records = DataFrame(topology=Int[], set=Int[], behavior_code=Int[])

matched_lines = 0
skipped_files = String[]

println("\nParsing reports and filling matrix...")
for filepath in files
    bname = basename(filepath)

    # safe filename match
    mfile = match(r"topo_(\d+)", bname)
    if mfile === nothing
        push!(skipped_files, bname)
        @warn "Skipping file with unexpected name (no topo_###): $bname"
        continue
    end
    topo_id = parse(Int, mfile.captures[1])

    # read file
    any_matched_in_file = false
    for line in eachline(filepath)
        mset = match(set_regex, line)
        if mset !== nothing
            any_matched_in_file = true
            matched_lines += 1
            set_id = parse(Int, mset.captures[1])
            behavior_str = strip(mset.captures[2])

            # Some files may use synonyms or slightly different capitalization;
            # normalize the behavior string to the canonical mapping keys:
            # e.g. "Rise-Fall", "rise-fall", "Rise/Fall Report..." etc.
            # We'll try to find an exact key first, otherwise fallback to some heuristics.
            behavior_code = get(behavior_map, behavior_str, nothing)
            if behavior_code === nothing
                # try a couple simple cleanups
                bnorm = replace(lowercase(behavior_str), r"[^a-z0-9\-]" => "")

                # detect presence of components (allow mixed/combined labels)
                has_risefall  = occursin("risefall", bnorm)
                has_fallrise  = occursin("fallrise", bnorm)
                has_bist_fall = occursin("bistabilityfall", bnorm) || occursin("bistablefall", bnorm)
                has_bist_rise = occursin("bistabilityrise", bnorm) || occursin("bistablerise", bnorm)

                # Prioritise combined labels where both patterns appear
                if has_risefall && has_fallrise
                    behavior_code = behavior_map["Both"]
                elseif has_bist_fall && has_bist_rise
                    behavior_code = behavior_map["Bistability-Both"]
                elseif has_risefall
                    behavior_code = behavior_map["Rise-Fall"]
                elseif has_fallrise
                    behavior_code = behavior_map["Fall-Rise"]
                elseif has_bist_fall
                    behavior_code = behavior_map["Bistability-Fall"]
                elseif has_bist_rise
                    behavior_code = behavior_map["Bistability-Rise"]
                elseif occursin("neither", bnorm)
                    behavior_code = get(behavior_map, "Neither", 0)
                else
                    # unknown behavior: map to 0 and warn once
                    @warn "Unknown behavior string; mapping to 0" file=bname line=behavior_str
                    behavior_code = 0
                end
            end

            if 1 <= set_id <= n_sets
                M[topo_id, set_id] = behavior_code
            else
                @warn "Set id outside range" file=bname set_id=set_id
            end

            push!(records, (topo_id, set_id, behavior_code))
        end
    end

    if !any_matched_in_file
        # optionally track files that had no Set lines (you told me earlier many do)
        push!(skipped_files, bname)
    end
end

println("Finished parsing. Matched lines: ", matched_lines)
println("Files with no Set lines or skipped: ", length(skipped_files))
if !isempty(skipped_files)
    println("  (example) skipped: ", skipped_files[1:min(end,10)])
end

valid_topos = sort(unique(records.topology))
println("Topologies with ≥1 record: ", length(valid_topos))

# -------------------------
# Compute metrics
# -------------------------
hormesis_count      = [count(x -> x == 1 || x == 2 || x == 5, M[i, :]) for i in 1:n_topos]
bistability_count   = [count(x -> x == 3 || x == 4 || x == 6, M[i, :]) for i in 1:n_topos]

active_params = vec(sum(abs.(topo_data[:,1:9]) .> 0, dims=2))
param_factor = active_params .* 2
param_factor[param_factor .== 0] .= 1

hormesis_per_param    = (hormesis_count .* (param_factor .* n_sets))
bistability_per_param = (bistability_count .* (param_factor .* n_sets))

combined_count        = hormesis_count .+ bistability_count
combined_per_param    = combined_count .* active_params .* 2

topology_stats = DataFrame(
    topology = 1:n_topos,
    hormesis = hormesis_count,
    bistability = bistability_count,
    active_params = active_params,
    param_factor = param_factor,
    hormesis_per_param = hormesis_per_param,
    bistability_per_param = bistability_per_param,
    combined = combined_count,
    combined_per_param = combined_per_param
)

# -------------------------
# Filter only valid topologies
# -------------------------
valid_stats = filter(row -> row.topology in valid_topos, topology_stats)
if nrow(valid_stats) == 0
    error("No valid topologies after filtering")
end

# -------------------------
# Helper function for sign-flip comparison
# -------------------------
function differ_by_one_signflip(p1::Union{Vector{Int}, Tuple}, p2::Union{Vector{Int}, Tuple})
    diffs = findall(i -> p1[i] != p2[i], 1:length(p1))
    # Must differ in exactly ONE position
    length(diffs) != 1 && return false
    i = diffs[1]
    # They must BOTH be nonzero (+1/-1), and opposite sign
    return (p1[i] != 0) && (p2[i] != 0) && (p1[i] == -p2[i])
end

# ============================================================
# ★ NEW STEP: FILTER BY RELATIVE HORMESIS EXPECTATION ★
# ============================================================

println("\nApplying hormesis threshold filter...")
println("Threshold = ", hormesis_threshold)

expected_counts = n_sets .* valid_stats.active_params .* 2
min_required = hormesis_threshold .* expected_counts

mask_hormesis = valid_stats.combined .>= min_required
filtered_initial = valid_stats[mask_hormesis, :]

println("Topologies before threshold filtering: ", nrow(valid_stats))
println("Topologies kept after threshold filtering: ", nrow(filtered_initial))

if nrow(filtered_initial) == 0
    error("All topologies removed by threshold filtering — adjust hormesis_threshold")
end

# Use filtered_initial for pruning
valid_stats = filtered_initial

# build patterns etc.
valid_patterns = [Tuple(topo_data[r.topology,1:9]) for r in eachrow(valid_stats)]
links_presence = [sum(abs.(p) .> 0) for p in valid_patterns]
metric_vec     = valid_stats[:, metric_choice]
m = length(valid_patterns)

function build_pattern_index(active_mask, patterns)
    d = Dict{NTuple{9,Int64}, Vector{Int}}()
    for i in 1:length(patterns)
        if active_mask[i]
            push!(get!(d, patterns[i], Int[]), i)
        end
    end
    return d
end

# -------------------------
# Stepwise redundancy pruning
# -------------------------
println("Starting stepwise pruning...")

max_presence = maximum(links_presence)
active = trues(m)
removed_per_level = Dict{Int, Int}()
survivors_per_level = Dict{Int, Int}()

for x_presence in reverse(1:max_presence)
    println("\n--- Presence level = $x_presence ---")
    pattern_to_inds = build_pattern_index(active, valid_patterns)
    idxs_x = [i for i in 1:m if active[i] && links_presence[i] == x_presence]
    removed_this_level = 0

    for i in idxs_x
        if !active[i]; continue; end
        pat = valid_patterns[i]
        metric_i = metric_vec[i]
        should_discard = false

        for pos in 1:9
            if pat[pos] == 0; continue; end
            nb = ntuple(k -> (k==pos ? 0 : pat[k]), 9)
            if haskey(pattern_to_inds, nb)
                for j in pattern_to_inds[nb]
                    if !active[j] || links_presence[j] != x_presence-1; continue; end
                    metric_j = metric_vec[j]

                    # prune n-link topology if it performs 5% lower than its simpler neighbor
                    if metric_i < (1 + prune_thresh) * metric_j
                        should_discard = true
                        break
                    end
                end
            end
            if should_discard; break; end
        end

        if should_discard
            active[i] = false
            removed_this_level += 1
        end
    end

    removed_per_level[x_presence]   = removed_this_level
    survivors_per_level[x_presence] = sum(active)
end

# final survivors
kept_idx = findall(active)
filtered_stats = valid_stats[kept_idx, :]

println("\n=== SIGN-FLIP PRUNING STEP ===")

# Extract info
survivors = filtered_stats.topology
patterns  = [topo_data[id, 1:9] for id in survivors]
presence  = filtered_stats.active_params
hormesis  = filtered_stats.combined

# list of indices to remove
to_remove = Set{Int}()

nsurv = length(survivors)

for i in 1:nsurv
    for j in (i+1):nsurv

        # must have equal number of active links
        presence[i] == presence[j] || continue

        # must differ only by sign flip
        if differ_by_one_signflip(patterns[i], patterns[j])

            # Compare hormesis results
            if hormesis[i] < hormesis[j]
                push!(to_remove, i)
            else
                push!(to_remove, j)
            end
        end
    end
end

println("Sign-flip pruning will remove ", length(to_remove), " topologies.")

# Build new filtered_stats without removed ones
keep_idx = setdiff(1:nsurv, collect(to_remove))
filtered_stats = filtered_stats[keep_idx, :]

println("Remaining topologies after sign-flip pruning = ", nrow(filtered_stats))

# -------------------------
# Combined report
# -------------------------
report = DataFrame(
    topology = filtered_stats.topology,
    link_pattern = [topo_data[id,1:9] for id in filtered_stats.topology],
    presence = filtered_stats.active_params,
    hormesis = filtered_stats.combined,
    hormesis_per_param = filtered_stats.combined_per_param
)

report_sorted = sort(report, :hormesis_per_param, rev=true)
CSV.write(REPORT_TSV, report_sorted; delim='\t')
println("Saved combined report TSV: $REPORT_TSV")








# -------------------------
# Heatmaps
# -------------------------
function heatmap_nodes(I_row::AbstractVector, topo_id::Int; savepath=nothing)
    I = reshape(Int8.(I_row[1:9]), 3, 3)'
    plt = Plots.heatmap(
        I,
        color=cgrad([:red,:white,:green], [-1,0,1]),
        title="Topology $topo_id",
        clim=(-1,1),
        xticks=(1:3, ["N1","N2","N3"]),
        yticks=(1:3, ["N1","N2","N3"]),
        yflip=true,
        colorbar=false,
        framestyle=:box,
        size=(400,350)
    )
    if savepath !== nothing
        savefig(plt, savepath)
    end
end

isdir(HEATMAP_DIR) || mkdir(HEATMAP_DIR)
for row in eachrow(filtered_stats)
    topo_id = row.topology
    outfile = joinpath(HEATMAP_DIR, "topology_$(topo_id).png")
    heatmap_nodes(topo_data[topo_id,:], topo_id; savepath=outfile)
end

println("Heatmaps saved to $HEATMAP_DIR")

#-----------------------------------------------------------------------


# -------------------------
# CORE TOPOS
# -------------------------

# Extract surviving patterns
survivor_patterns = [Tuple(topo_data[row.topology,1:9]) for row in eachrow(filtered_stats)]
survivor_presence = filtered_stats.active_params
n_survivors = length(survivor_patterns)

# Build dictionary from pattern → index list (quick lookup)
pattern_dict = Dict{NTuple{9,Int}, Vector{Int}}()
for i in 1:n_survivors
    push!(get!(pattern_dict, survivor_patterns[i], Int[]), i)
end

core = trues(n_survivors)

for i in 1:n_survivors
    pat = survivor_patterns[i]
    pres = survivor_presence[i]

#core = trues(n_survivors)

for i in 1:n_survivors
    pat = survivor_patterns[i]

    # Try removing one existing link in all 9 positions
    for pos in 1:9
        if pat[pos] == 0
            continue  # nothing to remove
        end

        # neighbor: same pattern but with this link removed
        nb = ntuple(k -> (k == pos ? 0 : pat[k]), 9)

        if haskey(pattern_dict, nb)
            # An (n-1)-link neighbor survives → NOT core
            core[i] = false
            break
        end
    end
end

core_idx      = findall(core)
core_filtered = filtered_stats[core_idx, :]
end

core_idx = findall(core)
core_filtered = filtered_stats[core_idx, :]

println("Core row indices in filtered_stats =", core_idx)

# Extract actual topology IDs
core_ids = core_filtered.topology
println("Core topology IDs =", core_ids)

println("\nCheck appearance in graph dataset:")
for topo_id in core_ids
    println("Topology $topo_id appears in df? ",
            any(filtered_stats.topology .== topo_id))
end

println("Number of CORE TOPOLOGIES = ", length(core_idx))

# Format core_stats to match report format
core_stats = DataFrame(
    topology = core_filtered.topology,
    link_pattern = [topo_data[id,1:9] for id in core_filtered.topology],
    presence = core_filtered.active_params,
    hormesis = core_filtered.combined,
    hormesis_per_param = core_filtered.combined_per_param
)

CSV.write("core_topologies.tsv", core_stats; delim='\t')

# -------------------------
# Generate heatmaps for CORE TOPOLOGIES
# -------------------------
CORE_HEATMAP_DIR = "core_heatmaps"

isdir(CORE_HEATMAP_DIR) || mkdir(CORE_HEATMAP_DIR)

println("\nSaving CORE topology heatmaps to: $CORE_HEATMAP_DIR")

for row in eachrow(core_stats)
    topo_id = row.topology
    outfile = joinpath(CORE_HEATMAP_DIR, "core_topology_$(topo_id).png")

    # reuse your existing heatmap function
    heatmap_nodes(topo_data[topo_id, :], topo_id; savepath=outfile)
end

println("Saved ", nrow(core_stats), " core heatmaps.")



















# -------------------------
# PLOTS
# -------------------------

"""
Return (param_levels, mean_combined) for a given dataframe df
which has columns: active_params, combined.
"""
function mean_combined_by_params(df)
    param_groups = Dict{Int, Vector{Float64}}()
    for row in eachrow(df)
        n_params = row.active_params
        push!(get!(param_groups, n_params, Float64[]), row.combined)
    end

    param_levels = sort(collect(keys(param_groups)))
    mean_combined = [mean(param_groups[n]) for n in param_levels]

    return param_levels, mean_combined
end

# df_threshold = topologies that passed the initial threshold, before pruning
df_threshold = filtered_initial   # adjust to your variable name

param_levels_thr, mean_combined_thr = mean_combined_by_params(df_threshold)

bar(
    param_levels_thr,
    mean_combined_thr;
    xlabel = "Number of Active Parameters",
    ylabel = "Mean hormesis cases (combined)",
    title  = "Mean hormesis (combined) vs parameter count (threshold only)",
    legend = false,
    tickfontsize = 20,
    xticks = param_levels_thr,
)
savefig("barplot_mean_combined_threshold_only.svg")

println("\nThreshold-only: mean combined hormesis by n_params")
println("n_params\tmean_combined")
for (i, n_params) in enumerate(param_levels_thr)
    println(n_params, '\t', mean_combined_thr[i])
end

#------------------------------
# Post-prunning
# df_survivors = topologies that survive stepwise pruning
df_survivors = filtered_stats   # adjust to your variable name

param_levels_surv, mean_combined_surv = mean_combined_by_params(df_survivors)

bar(
    param_levels_surv,
    mean_combined_surv;
    xlabel = "Number of Active Parameters",
    ylabel = "Mean hormesis cases (combined)",
    title  = "Mean hormesis (combined) vs parameter count (post-pruning)",
    legend = false,
    tickfontsize = 20,
    xticks = param_levels_surv,
)
savefig("barplot_mean_combined_post_pruning.svg")

println("\nPost-pruning: mean combined hormesis by n_params")
println("n_params\tmean_combined")
for (i, n_params) in enumerate(param_levels_surv)
    println(n_params, '\t', mean_combined_surv[i])
end

#--------------------------------------------------------

# Extract n_links (presence) only for surviving topologies
surv_presence = links_presence[kept_idx]

# Count by presence from 1..9 (even if zero)
presence_levels = 1:9
counts = [count(==(p), surv_presence) for p in presence_levels]
frac = [c / sum(counts) * 100 for c in counts]

# PIE PLOT
gr()
x = presence_levels
y = counts
total_pie = Plots.pie(x, y,
    color = [:white, :black, :red, :lime, :cyan, :yellow, :magenta, :orange, :grey],
    title = "Valid Topologies per Link Count")
savefig(total_pie, "pieplot_topos_per_link_after.svg")

for i in 1:length(counts)
    println(i," links = ",counts[i]," (", round(frac[i]; digits=2), " %)")
end


#-------------------------
# same but before prunning

presence_levels = 1:9

# link count for each pre-pruning valid topology
surv_presence_pre = [og_links_presence[row.topology] for row in eachrow(filtered_initial)]

# counts per link count among threshold-passing topologies
counts_pre = [count(==(p), surv_presence_pre) for p in presence_levels]
frac_pre = [c / sum(counts_pre) * 100 for c in counts_pre]

gr()
x_pre = presence_levels
y_pre = counts_pre

pie_pre = Plots.pie(
    x_pre,
    y_pre,
    color = [:white, :black, :red, :lime, :cyan, :yellow, :magenta, :orange, :grey],
    title = "Valid (threshold 0.001) Topologies per Link Count (pre-pruning)"
)
savefig(pie_pre, "pieplot_topos_per_link_before.svg")

for i in 1:length(counts_pre)
    println(i," links = ",counts_pre[i]," (", round(frac_pre[i]; digits=2), " %)")
end



#----------------------------------------------------------
# Probability plot

presence_levels = 1:9

# total topos per link count
total_per_level = [count(==(p), og_links_presence) for p in presence_levels]

# surviving (valid) topos per link count
surv_presence = links_presence[kept_idx]
valid_per_level = [count(==(p), surv_presence) for p in presence_levels]

# probability in %
prob_per_level = [total_per_level[p] == 0 ? 0.0 :
                  valid_per_level[p] / total_per_level[p] * 100
                  for p in presence_levels]

# Plot
prob_bar = bar(
    presence_levels,
    prob_per_level,
    xlabel = "Number of Links",
    ylabel = "Probability of Finding Hormesis (%)",
    title = "Hormesis Probability vs Link Count",
    ylim = (0, maximum(prob_per_level)*1.2),
    legend = false,
    tickfontsize = 20,
    xticks = 1:9,
)
savefig(prob_bar, "barplot_probability_normal_after_prunning.svg")

#------------------------------
# same but before prunning
# Probability plot (pre-pruning)

presence_levels = 1:9

# total topos per link count (same as before)
total_per_level = [count(==(p), og_links_presence) for p in presence_levels]

# valid (threshold-only) topos per link count: use filtered_initial
surv_presence_pre = [og_links_presence[row.topology] for row in eachrow(filtered_initial)]
valid_per_level_pre = [count(==(p), surv_presence_pre) for p in presence_levels]

# probability in %
prob_per_level_pre = [total_per_level[p] == 0 ? 0.0 :
                      valid_per_level_pre[p] / total_per_level[p] * 100
                      for p in presence_levels]

# Plot
prob_bar_pre = bar(
    presence_levels,
    prob_per_level_pre,
    xlabel = "Number of Links",
    ylabel = "Probability of Finding Hormesis (%)",
    title = "Hormesis Probability vs Link Count (pre-pruning)",
    ylim = (0, maximum(prob_per_level_pre) * 1.2),
    legend = false,
    xticks = 1:9,
    tickfontsize = 20,
)
savefig(prob_bar_pre, "barplot_probability_normal_before_prunning.svg")

presence_levels = 1:9

total_per_level = [count(==(p), og_links_presence) for p in presence_levels]

surv_presence_pre = [og_links_presence[row.topology] for row in eachrow(filtered_initial)]
valid_per_level_pre = [count(==(p), surv_presence_pre) for p in presence_levels]

println("\nPre-pruning counts by n_links:")
println("n_links\ttotal_topos\thormetic_topos\tpercent")
for (i, L) in enumerate(presence_levels)
    tot = total_per_level[i]
    val = valid_per_level_pre[i]
    perc = tot == 0 ? 0.0 : val / tot * 100
    println(L, '\t', tot, '\t', val, '\t', round(perc; digits=2), " %")
end

#----------------------------------------------------------
# BARPLOT: Mean hormesis_per_param as % of theoretical max

# Group filtered_stats (surviving topologies) by active_params
param_groups = Dict{Int, Vector{Float64}}()
for row in eachrow(filtered_stats)
    n_params = row.active_params
    push!(get!(param_groups, n_params, Float64[]), row.combined_per_param)
end

# Compute mean, theoretical max and std for each param count
param_levels = sort(collect(keys(param_groups)))
mean_hormesis = Float64[]
max_theoretical = Float64[]
percent_max = Float64[]
std_hormesis = Float64[]   # <-- for error bars

for n_params in param_levels
    values = param_groups[n_params]
    println(n_params, values)
    mean_val = mean(values)
    println(mean_val)
    max_val = 5000.0 * 8 * 2.0      # your current choice
    percent = (mean_val / max_val) * 100.0
    println(percent)
    err = std(values)               # or std(values) / sqrt(length(values))

    push!(mean_hormesis, mean_val)
    push!(max_theoretical, max_val)
    push!(percent_max, percent)
    push!(std_hormesis, err)
end

# Plot mean as bar height, std as error bar in same units (percent)
std_percent = (std_hormesis ./ max_theoretical) .* 100.0

hormesis_bar = bar(
    param_levels,
    percent_max,
    yerror = std_percent,               # or yerr = std_percent, depending on Plots version
    xlabel = "Number of Active Parameters",
    ylabel = "Mean Hormesis per Param (% of max)",
    title = "Mean Hormesis Efficiency vs Parameter Count",
    ylim = (0, maximum(percent_max .+ std_percent) * 1.2),
    legend = false,
    tickfontsize = 20,
    xticks = param_levels
)
savefig(hormesis_bar, "barplot_mean_hormesis_normal_after_prunning.svg")

println("\nMean hormesis_per_param summary by n_params:")
println("n_params\tmean_hormesis\tmax_theoretical\tpercent_of_max")

for (i, n_params) in enumerate(param_levels)
    println(
        n_params, '\t',
        mean_hormesis[i], '\t',
        max_theoretical[i], '\t',
        percent_max[i]
    )
end

#------------------------------
# Same barplot, but after prunning
# BARPLOT (pre-pruning): Mean hormesis_per_param as % of theoretical max

# Group filtered_initial (threshold-only topologies) by active_params
param_groups_pre = Dict{Int, Vector{Float64}}()
for row in eachrow(filtered_initial)
    n_params = row.active_params
    push!(get!(param_groups_pre, n_params, Float64[]), row.combined_per_param)
end

# Compute mean, theoretical max and std for each param count
param_levels_pre   = sort(collect(keys(param_groups_pre)))
mean_hormesis_pre  = Float64[]
max_theoretical_pre = Float64[]
percent_max_pre    = Float64[]
std_hormesis_pre   = Float64[]

for n_params in param_levels_pre
    values  = param_groups_pre[n_params]
    mean_val = mean(values)
    max_val  = 5000.0 * 8 * 2.0
    percent  = (mean_val / max_val) * 100.0
    err      = std(values)

    push!(mean_hormesis_pre, mean_val)
    push!(max_theoretical_pre, max_val)
    push!(percent_max_pre, percent)
    push!(std_hormesis_pre, err)
end

# Error bars in percent
std_percent_pre = (std_hormesis_pre ./ max_theoretical_pre) .* 100.0

hormesis_bar_pre = bar(
    param_levels_pre,
    percent_max_pre,
    yerror = std_percent_pre,
    xlabel = "Number of Active Parameters",
    ylabel = "Mean Hormesis per Param (% of max)",
    title = "Mean Hormesis Efficiency vs Parameter Count (pre-pruning)",
    ylim = (0, maximum(percent_max_pre .+ std_percent_pre) * 1.2),
    legend = false,
    xticks = param_levels_pre,
)
savefig(hormesis_bar_pre, "barplot_mean_hormesis_normal_before_prunning.svg")

println("\n[Pre-pruning] Mean hormesis_per_param summary by n_params:")
println("n_params\tmean_hormesis\tmax_theoretical\tpercent_of_max")
for (i, n_params) in enumerate(param_levels_pre)
    println(
        n_params, '\t',
        mean_hormesis_pre[i], '\t',
        max_theoretical_pre[i], '\t',
        percent_max_pre[i],
    )
end



#------------------------------------------------------------
# Violin Plot

# Number of links for all topologies (already computed earlier)
all_links = og_links_presence  # length == n_topos

# Align link count with filtered_initial (pre-pruning survivors)
n_links_vec = [all_links[row.topology] for row in eachrow(filtered_initial)]

# Hormesis count to use (you stored it as :combined = hormesis + bistability)
horm_vec = filtered_initial.combined   # or filtered_initial.hormesis if you ever rename

# Hormesis parameter: 2 · n_links · hormesis
h_param = 2 .* n_links_vec .* horm_vec

link_levels    = sort(unique(n_links_vec))
link_labels    = string.(link_levels)
mean_per_link  = [mean(h_param[n_links_vec .== L]) for L in link_levels]

link_levels = sort(unique(n_links_vec))
link_labels = string.(link_levels)

println("\nPre-pruning violin stats by link count:")
for L in link_levels
    vals = h_param[n_links_vec .== L]
    println("Links = ", L,
            "  n = ", length(vals),
            "  mean = ", mean(vals),
            "  median = ", median(vals),
            "  std = ", std(vals))
end

mean_per_link = [mean(h_param[n_links_vec .== L]) for L in link_levels]

gr()
violin_plot = violin(
    link_labels,
    h_param,
    xlabel = "Number of Links",
    ylabel = "2 · n_links · hormesis",
    title = "Hormesis parameter per link count (pre-pruning)",
    legend = false,
    linewidth = 0,
    tickfont = 15,
    titlefont = font(15, "Verdana")          # optional: only the violins' fill
)

# Overlay boxplots on the same axes
boxplot!(
    link_labels,
    h_param,
    fillalpha = 0.7,
    linewidth = 2,
)

# Overlay mean markers
scatter!(
    link_labels,
    mean_per_link,
    marker = (:white, stroke(2, :black)),  # white circle with black edge
    label = "Mean"
)

savefig(violin_plot, "violin_hormesis_per_link_normal_before_prunning.svg")

#------------------------------
# SAME PLOT, but after prunning
# Number of links per topology from original topo_data
all_links = og_links_presence  # length == n_topos

# Align link count with filtered_stats (post-pruning survivors)
n_links_vec_post = [all_links[row.topology] for row in eachrow(filtered_stats)]

# Hormesis count to use (same definition as before: combined = hormesis + bistability)
horm_vec_post = filtered_stats.combined

# Hormesis parameter: 2 · n_links · hormesis
h_param_post = 2 .* n_links_vec_post .* horm_vec_post

# Quick summary by link count
link_levels_post = sort(unique(n_links_vec_post))
println("Post-pruning hormesis param stats by link count:")
for L in link_levels_post
    vals = h_param_post[n_links_vec_post .== L]
    println("Links = ", L,
            "  n = ", length(vals),
            "  mean = ", mean(vals),
            "  std = ", std(vals))
end

link_labels_post = string.(n_links_vec_post)

violin_post = violin(
    link_labels_post,
    h_param_post,
    xlabel = "Number of Links",
    ylabel = "2 · n_links · hormesis",
    title = "Hormesis parameter per link count (post-pruning)",
    legend = false,
    linewidth = 0,
)

boxplot!(
    link_labels_post,
    h_param_post,
    fillalpha = 0.7,
    linewidth = 2,
)

savefig(violin_post, "violin_hormesis_per_link_normal_after_prunning.svg")

#----------------------------------------------
# Single topology percentage plot

# Choose the topology to inspect (e.g. the best one in report_sorted)
topo_id = 2576
#topo_id = 3305 

# Total sets
total_sets = n_sets

# Hormesis cases for this topology (from original matrix M)
horm_cases     = count(x -> x == 1 || x == 2, M[topo_id, :])
non_horm_cases = total_sets - horm_cases

p_horm     = horm_cases     / total_sets * 100
p_nonhorm  = non_horm_cases / total_sets * 100

println("\nHormesis summary for topology $topo_id:")
println("  Total sets          = ", total_sets)
println("  Hormesis cases      = ", horm_cases,
        " (", round(p_horm; digits=2), " %)")
println("  Non-hormesis cases  = ", non_horm_cases,
        " (", round(p_nonhorm; digits=2), " %)")

# Pie plot with percentages in labels
labels = [
    "Hormesis ($(round(p_horm;    digits=1)) %)",
    "No hormesis ($(round(p_nonhorm; digits=1)) %)",
]
values = [horm_cases, non_horm_cases]

hormesis_pie = pie(
    labels,
    values,
    legend = true,
    title = "Hormesis vs No hormesis (topology $topo_id)"
)
savefig(hormesis_pie, "pieplot_hormesis_topology_$(topo_id).svg")

#-------------------------------------------

# Totals pie plot

println("\nComputing global hormesis-topology pie (pre-pruning)...")

total_topos = n_topos
valid_horm_topos = nrow(filtered_initial)
invalid_horm_topos = total_topos - valid_horm_topos

p_valid   = valid_horm_topos   / total_topos * 100
p_invalid = invalid_horm_topos / total_topos * 100

println("Total topologies           = ", total_topos)
println("With valid hormesis cases  = ", valid_horm_topos,
        " (", round(p_valid; digits=2),   " %)")
println("Without valid hormesis     = ", invalid_horm_topos,
        " (", round(p_invalid; digits=2), " %)")

labels_global = [
    "With hormesis ($(round(p_valid; digits=1)) %)",
    "Without hormesis ($(round(p_invalid; digits=1)) %)",
]
values_global = [valid_horm_topos, invalid_horm_topos]

global_hormesis_pie = pie(
    labels_global,
    values_global,
    title = "Topologies with hormesis (threshold 0.001)",
    legend = true
)
savefig(global_hormesis_pie, "pie_hormesis_all_topos.svg")

#----------------------------------------------------
# Counts balance

# pre-pruning valid topologies
valid_ids = filtered_initial.topology

# number of links for these topologies
valid_links = [og_links_presence[id] for id in valid_ids]  # 1..9

# net sign of the first 9 entries for each topology
net_sign = [sum(topo_data[id, 1:9]) for id in valid_ids]

presence_levels = 1:9
mean_balance_per_level = Float64[]

println("n_links\tn\ttotal_sum\tmean_sum")
for L in presence_levels
    idx = findall(valid_links .== L)
    if isempty(idx)
        push!(mean_balance_per_level, 0.0)
        println(L, '\t', 0, '\t', 0, '\t', 0.0)
        continue
    end
    sums_L = net_sign[idx]
    total_sum = sum(sums_L)
    mean_sum  = mean(sums_L)

    push!(mean_balance_per_level, mean_sum)

    println(L, '\t', length(idx), '\t', total_sum, '\t', mean_sum)
end

# Colors by sign of the mean
bar_colors = [b > 0 ? :blue : (b < 0 ? :red : :gray) for b in mean_balance_per_level]

sign_bar_mean = bar(
    presence_levels,
    mean_balance_per_level,
    xlabel = "Number of Links",
    ylabel = "Mean net sign of topology vector",
    title = "Mean net sign per link count (pre-pruning)",
    legend = false,
    xticks = 1:9,
    tickfontsize = 20,
    color = bar_colors,
)

savefig(sign_bar_mean, "barplot_sign_balance_normal_before_prunning.svg")

#-----------------------------------------
# Same after prunning
# Counts balance (post-pruning)

# post-pruning valid topologies
valid_ids_post = filtered_stats.topology

# number of links for these topologies
valid_links_post = [og_links_presence[id] for id in valid_ids_post]  # 1..9

# net sign of the first 9 entries for each topology
net_sign_post = [sum(topo_data[id, 1:9]) for id in valid_ids_post]

presence_levels = 1:9
mean_balance_per_level_post = Float64[]

println("n_links\tn\ttotal_sum\tmean_sum  (post-pruning)")
for L in presence_levels
    idx = findall(valid_links_post .== L)
    if isempty(idx)
        push!(mean_balance_per_level_post, 0.0)
        println(L, '\t', 0, '\t', 0, '\t', 0.0)
        continue
    end
    sums_L = net_sign_post[idx]
    total_sum = sum(sums_L)
    mean_sum  = mean(sums_L)

    push!(mean_balance_per_level_post, mean_sum)

    println(L, '\t', length(idx), '\t', total_sum, '\t', mean_sum)
end

# Colors by sign of the mean
bar_colors_post = [b > 0 ? :blue : (b < 0 ? :red : :gray) for b in mean_balance_per_level_post]

sign_bar_mean_post = bar(
    presence_levels,
    mean_balance_per_level_post,
    xlabel = "Number of Links",
    ylabel = "Mean net sign of topology vector",
    title = "Mean net sign per link count (post-pruning)",
    legend = false,
    xticks = 1:9,
    tickfontsize = 20,
    color = bar_colors_post,
)

savefig(sign_bar_mean_post, "barplot_sign_balance_normal_after_prunning.svg")


#---------------------------------------------------------
# EVOLUTION OF PARAMETER
my_sets = [2714, 2715, 2517, 2514]
my_params = Float64[]

topo_to_hpp = Dict(row.topology => row.hormesis_per_param for row in eachrow(report_sorted))
my_params = [topo_to_hpp[id] for id in my_sets]

plt = Plots.bar(
    1:length(my_sets),
    my_params,
    legend = false,
    xticks = false,
    tickfontsize = 15
)
savefig(plt, "parameter_evolution_2714_2175_2517_2514.svg")

#----------------------------------------
# Parameter Relevance
#----------------------------------------


# Final surviving topologies
final_ids = filtered_stats.topology
n_final   = length(final_ids)

# Count activations per node position (1..9)
active_counts = zeros(Int, 9)

for id in final_ids
    v = topo_data[id, 1:9]
    for k in 1:9
        if v[k] != 0       # active: +1 or -1
            active_counts[k] += 1
        end
    end
end

# Convert to percentages
active_percent = active_counts ./ n_final .* 100

println("Node\t[n,m]\tactive\tpercent")
for k in 1:9
    i = div(k-1, 3) + 1   # row index 1..3
    j = mod(k-1, 3) + 1   # col index 1..3
    println(k, '\t', "[$i,$j]", '\t',
            active_counts[k], '\t',
            round(active_percent[k]; digits=2), " %")
end

# Labels as [n,m] strings for x-axis
link_levels = [1,2,3,4,6,7,8,9]
node_labels = ["[$(div(k-1,3)+1),$(mod(k-1,3)+1)]" for k in link_levels]

# Barplot
node_bar = bar(
    1:9,
    active_percent,
    xlabel = "Node [row,col]",
    ylabel = "Activation probability (%)",
    title  = "Node activation in final topologies",
    legend = false,
    xticks = (1:9, node_labels),
)

savefig(node_bar, "barplot_node_activation_final.svg")

#-----------
# separated signs

using StatsPlots  # re-exports Plots

println("\nComputing node activation breakdown (post-pruning)...")

final_ids = filtered_stats.topology
n_final   = length(final_ids)

pos_counts = zeros(Int, 9)
neg_counts = zeros(Int, 9)

for id in final_ids
    v = topo_data[id, 1:9]
    for k in 1:9
        v[k] == 1  && (pos_counts[k] += 1)
        v[k] == -1 && (neg_counts[k] += 1)
    end
end

pos_percent = pos_counts ./ n_final .* 100
neg_percent = neg_counts ./ n_final .* 100

link_levels = [1,2,3,4,6,7,8,9]
node_labels = ["[$(div(k-1,3)+1),$(mod(k-1,3)+1)]" for k in link_levels]

# 9×2: col 1 = +1 %, col 2 = -1 %
Y = hcat(pos_percent, neg_percent)   # size (9, 2)

println("Node\t[n,m]\t+1\t-1\t%+1\t%-1\t%total")
for k in 1:9
    i = div(k-1, 3) + 1
    j = mod(k-1, 3) + 1
    tot = pos_percent[k] + neg_percent[k]
    println(k, '\t', "[$i,$j]", '\t',
            pos_counts[k], '\t', neg_counts[k], '\t',
            round(pos_percent[k]; digits=2), " %\t",
            round(neg_percent[k]; digits=2), " %\t",
            round(tot; digits=2), " %")
end

node_bar = groupedbar(
    node_labels,
    Y;
    bar_position = :stack,
    xlabel = "Node [row,col]",
    ylabel = "Fraction of topologies (%)",
    title  = "Node activation sign in final topologies",
    label  = ("+1", "-1"),   # tuple, not vector
    color  = [:green :red],
    legend = :topright,
    tickfontsize = 12
)

savefig(node_bar, "barplot_node_activation_sign_final.svg")


#-----------------------------------------------------
# COUNTING MOTIFS

println("\nMotif frequencies in final topologies...")

# final topology IDs
final_ids = filtered_stats.topology

# motif definitions: positions [1,3], [2,1], [2,3] → indices 3, 4, 6
# full 9-length patterns for clarity (only 3,4,6 matter)
motif_patterns = Dict(
    "AAI" => [0, 0,  1,  1, 0, -1, 0, 0, 0],
    "IAA" => [0, 0, -1,  1, 0,  1, 0, 0, 0],
    "AIA" => [0, 0,  1, -1, 0,  1, 0, 0, 0],
    "III" => [0, 0, -1, -1, 0, -1, 0, 0, 0],
)

# reduce to the 3-node signatures (indices 3,4,6)
idxs = (3, 4, 6)
motif_signatures = Dict(
    name => Tuple(p[i] for i in idxs) for (name, p) in motif_patterns
)

# reverse lookup: signature -> motif name
signature_to_name = Dict(sig => name for (name, sig) in motif_signatures)

# counts and ID lists
motif_counts = Dict(name => 0 for name in keys(motif_patterns))
motif_ids    = Dict(name => Int[] for name in keys(motif_patterns))
unknown_ids  = Int[]

# count occurrences and collect IDs
for id in final_ids
    v = topo_data[id, 1:9]
    sig = (v[3], v[4], v[6])
    if haskey(signature_to_name, sig)
        motif_name = signature_to_name[sig]
        motif_counts[motif_name] += 1
        push!(motif_ids[motif_name], id)
    else
        push!(unknown_ids, id)
    end
end

println("Total final topologies: ", length(final_ids))
println("Unknown motifs (not in the 4 specified): ", length(unknown_ids))

motif_order = ["AAI", "IAA", "AIA", "III"]
for name in motif_order
    println("\nMotif $name:")
    println("  count = ", motif_counts[name])
    println("  IDs   = ", motif_ids[name])
end

if !isempty(unknown_ids)
    println("\nTopologies with other motifs:")
    println("  count = ", length(unknown_ids))
    println("  IDs   = ", unknown_ids)
end

# prepare data for barplot
counts_vec = [motif_counts[m] for m in motif_order]
perc_vec   = counts_vec ./ length(final_ids) .* 100

println("\nMotif frequencies (% of final topologies):")
for (m, c, p) in zip(motif_order, counts_vec, perc_vec)
    println(m, ": ", c, " (", round(p; digits=2), " %)")
end

using Plots
gr()

motif_bar = bar(
    motif_order,
    perc_vec,
    xlabel = "Motif",
    ylabel = "Fraction of final topologies (%)",
    title  = "Motif usage in final topologies",
    legend = false,
)

motif_pie = pie(
    motif_order, perc_vec,
)

savefig(motif_bar, "barplot_motif_usage_final.svg")
savefig(motif_pie, "pieplot_motif_usage_final.svg")

#-----------------------------------------------------
# MICHAELIIIIIIIIIIIIIIIIIIIS

using StatsPlots, Statistics

set_regex = r"(?i)^\s*Set\s+(\d+)\s*[:=-]\s*(.+)$"
hormetic_behaviors = Set(["Rise-Fall", "Fall-Rise", "Bistability-Fall", "Bistability-Rise"])
selected_cores = [4532, 869, 2579, 2714]

for topo_id in selected_cores
    # 1. Collect hormetic set IDs
    report_file = joinpath(REPORTS_DIR, "topo_$(topo_id)_HormesisReport_2025-12-19.txt")
    if !isfile(report_file)
        @warn "Report file not found for core topology" topo_id report_file
        continue
    end

    hormetic_sets = Int[]
    for line in eachline(report_file)
        m = match(set_regex, line)
        m === nothing && continue
        set_id = parse(Int, m.captures[1])
        behavior_str = strip(m.captures[2])
        if behavior_str in hormetic_behaviors
            push!(hormetic_sets, set_id)
        end
    end

    if isempty(hormetic_sets)
        @warn "No hormetic sets found for core topology" topo_id
        continue
    end

    # 2. Gather K values (first 9 positions) and their node indices, skipping [2,2] (k = 5)
    K_values  = Float64[]
    positions = Int[]  # compressed x positions 1..8

    link_levels = [1,2,3,4,6,7,8,9]  # logical node indices, skipping 5
    node_labels = ["[$(div(k-1,3)+1),$(mod(k-1,3)+1)]" for k in link_levels]
    k_to_x = Dict(k => i for (i, k) in enumerate(link_levels))  # map 1,2,3,4,6,7,8,9 -> 1..8

    for set_id in hormetic_sets
        if 1 <= set_id <= size(michaelis_data, 1)
            row = michaelis_data[set_id, 1:9]
            for k in 1:9
                k == 5 && continue               # skip [2,2]
                push!(K_values, row[k])
                push!(positions, k_to_x[k])      # store compressed position 1..8
            end
        else
            @warn "Set id out of range in michaelis_data" topo_id set_id
        end
    end

    if isempty(K_values)
        @warn "No K values gathered for core topology" topo_id
        continue
    end

    # 3. Stats per node
    mean_per_node   = Float64[]
    median_per_node = Float64[]
    std_per_node    = Float64[]
    n_per_node      = Int[]

    println("\nCore topology $topo_id: Michaelis K stats by node")
    println("node\tlabel\tn\tmean\tmedian\tstd")

    for (idx_level, k) in enumerate(link_levels)
        xk   = k_to_x[k]
        vals = [K_values[i] for i in eachindex(K_values) if positions[i] == xk]
        push!(n_per_node, length(vals))
        if isempty(vals)
            push!(mean_per_node, NaN)
            push!(median_per_node, NaN)
            push!(std_per_node, NaN)
            println(k, '\t', node_labels[idx_level], '\t', 0, "\tNA\tNA\tNA")
        else
            m  = mean(vals)
            md = median(vals)
            s  = std(vals)
            push!(mean_per_node, m)
            push!(median_per_node, md)
            push!(std_per_node, s)
            println(k, '\t', node_labels[idx_level], '\t', length(vals), '\t', m, '\t', md, '\t', s)
        end
    end

    # 4. Violin + boxplot + mean, aligned at x = 1:8 (no gap)
    xpos = positions                     # 1..8
    xt   = (1:length(link_levels), node_labels)

    plt = violin(
        xpos,
        K_values;
        xlabel = "Node [row,col]",
        ylabel = "Michaelis K",
        title  = "Michaelis K per node for core topology $topo_id",
        legend = false,
        xticks = xt,
        linewidth = 0,
        tickfontsize = 13,
    )

    boxplot!(
        xpos,
        K_values;
        xticks    = xt,
        fillalpha = 0.7,
        linewidth = 2,
    )

    scatter!(
        1:length(link_levels),
        mean_per_node;
        xticks = xt,
        marker = (:white, stroke(2, :black)),
        label  = "Mean",
    )

    display(plt)
    savefig(plt, "violin_box_mean_michaelis_core_topology_$(topo_id).png")
end



#---------------------------------------------------------
# Averaging the topologies

using StatsPlots, Statistics

set_regex = r"(?i)^\s*Set\s+(\d+)\s*[:=-]\s*(.+)$"
hormetic_behaviors = Set(["Rise-Fall", "Fall-Rise", "Both", "Bistability-Fall", "Bistability-Rise", "Bistability-Both"])

# logical node indices, skipping [2,2] (k = 5)
link_levels = [1,2,3,4,6,7,8,9]
node_labels = ["[$(div(k-1,3)+1),$(mod(k-1,3)+1)]" for k in link_levels]
k_to_x      = Dict(k => i for (i, k) in enumerate(link_levels))  # 1,2,3,4,6,7,8,9 -> 1..8

# choose which cores to average
selected_cores = [4532, 869, 2579, 2714]   # or use core_ids if you want all cores
surviving_ids = collect(filtered_stats.topology)

# Global accumulators across selected core topologies
all_K_values  = Float64[]
all_positions = Int[]   # compressed x positions 1..8

for topo_id in surviving_ids #selected_cores
    report_file = joinpath(REPORTS_DIR, "topo_$(topo_id)_HormesisReport_2025-12-19.txt")
    if !isfile(report_file)
        @warn "Report file not found for core topology" topo_id report_file
        continue
    end

    hormetic_sets = Int[]
    for line in eachline(report_file)
        m = match(set_regex, line)
        m === nothing && continue
        set_id = parse(Int, m.captures[1])
        behavior_str = strip(m.captures[2])
        if behavior_str in hormetic_behaviors
            push!(hormetic_sets, set_id)
        end
    end

    if isempty(hormetic_sets)
        @warn "No hormetic sets found for core topology" topo_id
        continue
    end

    # Gather K for this topology and append to global vectors, skipping k = 5
    for set_id in hormetic_sets
        if 1 <= set_id <= size(michaelis_data, 1)
            row = michaelis_data[set_id, 1:9]
            for k in 1:9
                k == 5 && continue
                push!(all_K_values, row[k])
                push!(all_positions, k_to_x[k])  # compressed x position 1..8
            end
        else
            @warn "Set id out of range in michaelis_data" topo_id set_id
        end
    end
end

if isempty(all_K_values)
    @warn "No K values gathered across selected core topologies"
end

mean_per_node   = Float64[]
median_per_node = Float64[]
std_per_node    = Float64[]
n_per_node      = Int[]

println("\nSelected core topologies combined: Michaelis K stats by node")
println("node\tlabel\tn\tmean\tmedian\tstd")

for (idx_level, k) in enumerate(link_levels)
    xk = k_to_x[k]
    vals = [all_K_values[i] for i in eachindex(all_K_values) if all_positions[i] == xk]
    push!(n_per_node, length(vals))
    if isempty(vals)
        push!(mean_per_node, NaN)
        push!(median_per_node, NaN)
        push!(std_per_node, NaN)
        println(k, '\t', node_labels[idx_level], '\t', 0, "\tNA\tNA\tNA")
    else
        m  = mean(vals)
        md = median(vals)
        s  = std(vals)
        push!(mean_per_node, m)
        push!(median_per_node, md)
        push!(std_per_node, s)
        println(k, '\t', node_labels[idx_level], '\t', length(vals), '\t', m, '\t', md, '\t', s)
    end
end

xpos = all_positions                      # 1..8
xt   = (1:length(link_levels), node_labels)

plt = violin(
    xpos,
    all_K_values;
    xlabel = "Node [row,col]",
    ylabel = "Michaelis K",
    title  = "Michaelis K per node (selected core topologies, hormetic sets)",
    legend = false,
    xticks = xt,
    linewidth = 0,
    tickfontsize = 13,
)

boxplot!(
    xpos,
    all_K_values;
    xticks    = xt,
    fillalpha = 0.7,
    linewidth = 2,
)

scatter!(
    1:length(link_levels),
    mean_per_node;
    xticks = xt,
    marker = (:white, stroke(2, :black)),
    label  = "Mean",
)

display(plt)
savefig(plt, "violin_box_mean_michaelis_all_core_topologies.svg")


#---------------------------------------------------------------
# KINEEEEEEEEEEEEETIIIIIIIIIIIIIIIIC

using StatsPlots, Statistics

set_regex = r"(?i)^\s*Set\s+(\d+)\s*[:=-]\s*(.+)$"
hormetic_behaviors = Set(["Rise-Fall", "Fall-Rise", "Bistability-Fall", "Bistability-Rise"])
node_labels = ["[$(div(k-1,3)+1),$(mod(k-1,3)+1)]" for k in link_levels]

for topo_id in core_ids
    # 1. Collect hormetic set IDs
    report_file = joinpath(REPORTS_DIR, "topo_$(topo_id)_HormesisReport_2025-12-19.txt")
    if !isfile(report_file)
        @warn "Report file not found for core topology" topo_id report_file
        continue
    end

    hormetic_sets = Int[]
    for line in eachline(report_file)
        m = match(set_regex, line)
        m === nothing && continue
        set_id = parse(Int, m.captures[1])
        behavior_str = strip(m.captures[2])
        if behavior_str in hormetic_behaviors
            push!(hormetic_sets, set_id)
        end
    end

    if isempty(hormetic_sets)
        @warn "No hormetic sets found for core topology" topo_id
        continue
    end

    # 2. Gather k values (first 9 positions) and their node indices
    k_values = Float64[]
    positions = Int[]
    for set_id in hormetic_sets
        if 1 <= set_id <= size(kinetic_data, 1)
            row = kinetic_data[set_id, 1:9]
            for k in 1:9
                push!(k_values, row[k])
                push!(positions, k)
            end
        else
            @warn "Set id out of range in kinetic_data" topo_id set_id
        end
    end
    if isempty(k_values)
        @warn "No k values gathered for core topology" topo_id
        continue
    end

    # 3. Stats per node
    link_levels = 1:9
    mean_per_node   = Float64[]
    median_per_node = Float64[]
    std_per_node    = Float64[]
    n_per_node      = Int[]

    println("\nCore topology $topo_id: kinetic k stats by node")
    println("node\tlabel\tn\tmean\tmedian\tstd")

    for k in link_levels
        vals = [k_values[i] for i in eachindex(k_values) if positions[i] == k]
        push!(n_per_node, length(vals))
        if isempty(vals)
            push!(mean_per_node, NaN)
            push!(median_per_node, NaN)
            push!(std_per_node, NaN)
            println(k, '\t', node_labels[k], '\t', 0, "\tNA\tNA\tNA")
        else
            m  = mean(vals)
            md = median(vals)
            s  = std(vals)
            push!(mean_per_node, m)
            push!(median_per_node, md)
            push!(std_per_node, s)
            println(k, '\t', node_labels[k], '\t', length(vals), '\t', m, '\t', md, '\t', s)
        end
    end

    # 4. Violin + boxplot + mean, aligned at x = 1:9
    xpos = positions            # integer positions 1..9
    xt   = (link_levels, node_labels)

    plt = violin(
        xpos,
        k_values;
        xlabel = "Node [row,col]",
        ylabel = "kinetic k",
        title  = "kinetic k per node for core topology $topo_id",
        legend = false,
        xticks = xt,
        linewidth = 0,
        tickfontsize = 13,
    )

    boxplot!(
        xpos,
        k_values;
        xticks    = xt,
        fillalpha = 0.7,
        linewidth = 2,
    )

    scatter!(
        link_levels,
        mean_per_node;
        xticks = xt,
        marker = (:white, stroke(2, :black)),
        label  = "Mean",
    )

    # Show in VS Code plot pane and save
    display(plt)
    savefig(plt, "violin_box_mean_kinetic_core_topology_$(topo_id).png")
end

#---------------------------------------------------------------------------
# Average Kinetics

using StatsPlots, Statistics

set_regex = r"(?i)^\s*Set\s+(\d+)\s*[:=-]\s*(.+)$"
hormetic_behaviors = Set(["Rise-Fall", "Fall-Rise", "Both", "Bistability-Fall", "Bistability-Rise", "Bistability-Both"])

# logical node indices, skipping [2,2] (k = 5)
link_levels = [1,2,3,4,6,7,8,9]
node_labels = ["[$(div(k-1,3)+1),$(mod(k-1,3)+1)]" for k in link_levels]
k_to_x      = Dict(k => i for (i, k) in enumerate(link_levels))  # 1,2,3,4,6,7,8,9 -> 1..8

# choose which cores to average
selected_cores = [4532, 869, 2579, 2714]   # or use core_ids if you want all cores
surviving_ids = collect(filtered_stats.topology)

# Global accumulators across selected core topologies
all_k_values  = Float64[]
all_positions = Int[]   # compressed x positions 1..8

for topo_id in surviving_ids #selected_cores
    report_file = joinpath(REPORTS_DIR, "topo_$(topo_id)_HormesisReport_2025-12-19.txt")
    if !isfile(report_file)
        @warn "Report file not found for core topology" topo_id report_file
        continue
    end

    hormetic_sets = Int[]
    for line in eachline(report_file)
        m = match(set_regex, line)
        m === nothing && continue
        set_id = parse(Int, m.captures[1])
        behavior_str = strip(m.captures[2])
        if behavior_str in hormetic_behaviors
            push!(hormetic_sets, set_id)
        end
    end

    if isempty(hormetic_sets)
        @warn "No hormetic sets found for core topology" topo_id
        continue
    end

    # Gather K for this topology and append to global vectors, skipping k = 5
    for set_id in hormetic_sets
        if 1 <= set_id <= size(kinetic_data, 1)
            row = kinetic_data[set_id, 1:9]
            for k in 1:9
                k == 5 && continue
                push!(all_k_values, row[k])
                push!(all_positions, k_to_x[k])  # compressed x position 1..8
            end
        else
            @warn "Set id out of range in kinetic_data" topo_id set_id
        end
    end
end

if isempty(all_k_values)
    @warn "No k values gathered across selected core topologies"
end

mean_per_node   = Float64[]
median_per_node = Float64[]
std_per_node    = Float64[]
n_per_node      = Int[]

println("\nSelected core topologies combined: Kinetic k stats by node")
println("node\tlabel\tn\tmean\tmedian\tstd")

for (idx_level, k) in enumerate(link_levels)
    xk = k_to_x[k]
    vals = [all_k_values[i] for i in eachindex(all_k_values) if all_positions[i] == xk]
    push!(n_per_node, length(vals))
    if isempty(vals)
        push!(mean_per_node, NaN)
        push!(median_per_node, NaN)
        push!(std_per_node, NaN)
        println(k, '\t', node_labels[idx_level], '\t', 0, "\tNA\tNA\tNA")
    else
        m  = mean(vals)
        md = median(vals)
        s  = std(vals)
        push!(mean_per_node, m)
        push!(median_per_node, md)
        push!(std_per_node, s)
        println(k, '\t', node_labels[idx_level], '\t', length(vals), '\t', m, '\t', md, '\t', s)
    end
end

xpos = all_positions                      # 1..8
xt   = (1:length(link_levels), node_labels)

plt = violin(
    xpos,
    all_k_values;
    xlabel = "Node [row,col]",
    ylabel = "Kinetic k",
    title  = "Kinetic k per node (relevant) topologies, hormetic sets)",
    legend = false,
    xticks = xt,
    linewidth = 0,
    tickfontsize = 13,
)

boxplot!(
    xpos,
    all_k_values;
    xticks    = xt,
    fillalpha = 0.7,
    linewidth = 2,
)

scatter!(
    1:length(link_levels),
    mean_per_node;
    xticks = xt,
    marker = (:white, stroke(2, :black)),
    label  = "Mean",
)

display(plt)
savefig(plt, "violin_box_mean_kinetic_all_core_topologies.svg")
















#------------------------------------------------------------------------------
# JUST CHECKING

println("\n--- Manual check for 3-link topologies ---")

# 1. All topologies with 3 links (presence = 3)
all_idx_3 = findall(og_links_presence .== 3)
println("Total 3-link topologies in full list: ", length(all_idx_3))

# 2. Surviving topologies with 3 links (after pruning)
surv_idx_3 = intersect(kept_idx, all_idx_3)
println("Surviving 3-link topologies: ", length(surv_idx_3))

# 3. Compare sets
missing_3 = setdiff(all_idx_3, surv_idx_3)

if isempty(missing_3)
    println("RESULT: ✔ All 3-link topologies survived pruning.")
else
    println("RESULT: ✘ Some 3-link topologies did NOT survive.")
    println("Missing (pruned) 3-link topologies: ", missing_3)
end

# -------------------------
println("\n--- Sanity check: links_presence length ---")
println("n_topos = ", n_topos)
println("length(links_presence) = ", length(og_links_presence))

if length(og_links_presence) == n_topos
    println(" links_presence accounts for ALL topologies.")
else
    println(" links_presence length mismatch — something is wrong!")
end
#-----------------------------------

















#-----------------------------------------
#-----------------------------------------
# CORRELATION (Michaelis K vs Kinetic k)
#-----------------------------------------
#-----------------------------------------

set_regex = r"(?i)^\s*Set\s+(\d+)\s*[:=-]\s*(.+)$"
hormetic_behaviors = Set(["Rise-Fall", "Fall-Rise", "Both",
    "Bistability-Fall", "Bistability-Rise", "Bistability-Both"])  # or whatever codes you use

# Map: topo_id => Vector{Int} of hormetic set IDs
core_hormetic_sets = Dict{Int, Vector{Int}}()

exclude_id = 2453
core_ids_filtered = [id for id in core_ids if id != exclude_id]

core_id = 2579#2714

for topo_id in core_id#core_ids_filtered
    report_file = joinpath(REPORTS_DIR, "topo_$(topo_id)_HormesisReport_2025-12-19.txt")
    if !isfile(report_file)
        @warn "Report file not found for core topology" topo_id report_file
        continue
    end

    sets = Int[]
    for line in eachline(report_file)
        m = match(set_regex, line)
        m === nothing && continue
        set_id = parse(Int, m.captures[1])
        behavior_str = strip(m.captures[2])
        if behavior_str in hormetic_behaviors
            push!(sets, set_id)
        end
    end

    if isempty(sets)
        @warn "No hormetic sets for core topology" topo_id
    else
        core_hormetic_sets[topo_id] = unique(sets)
        println("Core topo $topo_id has ", length(core_hormetic_sets[topo_id]),
                " hormetic sets.")
    end
end



# Take only topologies that actually have hormetic sets
valid_core_ids = collect(keys(core_hormetic_sets))
if isempty(valid_core_ids)
    error("No core topology has hormetic sets; cannot build intersection.")
end

# Start with the sets of the first core topology, then intersect
common_sets = copy(core_hormetic_sets[valid_core_ids[1]])
for topo_id in valid_core_ids[2:end]
    common_sets = intersect(common_sets, core_hormetic_sets[topo_id])
end

println("\nCommon hormetic sets across all core topologies = ",
        length(common_sets))
println("Set IDs: ", sort(common_sets))




# Assuming set IDs index rows in kinetic_data and michaelis_data
using Statistics

rows = sort(common_sets)
kin_common = kinetic_data[rows, 1:9]     # or whatever columns you need
mic_common = michaelis_data[rows, 1:9]

# Example: flatten and compute Pearson correlation between all Kinetic and Michaelis values
x = vec(kin_common)
y = vec(mic_common)

μx, μy = mean(x), mean(y)
σx, σy = std(x), std(y)
ρ = sum((x .- μx) .* (y .- μy)) / ((length(x)-1) * σx * σy)

println("\nCorrelation over common hormetic sets:")
println("Pearson r = ", ρ)
