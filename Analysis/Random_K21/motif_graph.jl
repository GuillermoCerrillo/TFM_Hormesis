#!/usr/bin/env julia

cd(@__DIR__)

import Pkg
packages = [
    "DelimitedFiles",
    "DataFrames",
    "CSV",
    "Graphs",
    "CairoMakie",
    "ColorTypes",
    "Statistics",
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

# ----------------------------------------------------------
# FILES
# ----------------------------------------------------------
STEPWISE_TSV = "stepwise_filtered_report.tsv"
CORES_TSV    = "core_topologies.tsv"
OUTPUT_FIG   = "motif_columns_graph.svg"

# ----------------------------------------------------------
# 1. Load stepwise report and parse 9-length patterns
# ----------------------------------------------------------
df = CSV.read(STEPWISE_TSV, DataFrame; delim = '\t')

function parsepattern(s::AbstractString)
    s = strip(s)
    if !isempty(s) && first(s) == '['
        s = s[2:end]
    end
    if !isempty(s) && last(s) == ']'
        s = s[1:end-1]
    end
    s = strip(s)
    parts = split(s, ',')
    return parse.(Int, strip.(parts))
end

if !("patternvec" in names(df))
    df.patternvec = [parsepattern(row.link_pattern) for row in eachrow(df)]
end

# presence = number of active parameters
if !("presence" in names(df))
    df.presence = [sum(abs.(df.patternvec[i]) .> 0) for i in 1:nrow(df)]
end

sort!(df, :presence)  # low to high AP

println("Loaded $(nrow(df)) topologies from $(STEPWISE_TSV).")

# ----------------------------------------------------------
# 2. Load core topologies and identify 4 representatives
# ----------------------------------------------------------
coredf = CSV.read(CORES_TSV, DataFrame; delim = '\t')

if !("patternvec" in names(coredf))
    coredf.patternvec = [parsepattern(row.link_pattern) for row in eachrow(coredf)]
end

motif_patterns = Dict(
    "AAI" => [0, 0,  1,  1, 0, -1, 0, 0, 0],
    "IAA" => [0, 0, -1,  1, 0,  1, 0, 0, 0],
    "AIA" => [0, 0,  1, -1, 0,  1, 0, 0, 0],
    "III" => [0, 0, -1, -1, 0, -1, 0, 0, 0],
)

motif_names = collect(keys(motif_patterns))

function hamming9(a::AbstractVector{<:Integer}, b::AbstractVector{<:Integer})
    @assert length(a) ≥ 9 && length(b) ≥ 9
    d = 0
    @inbounds for i in 1:9
        if a[i] != b[i]
            d += 1
        end
    end
    return d
end

core3 = filter(row -> row.presence == 3, coredf)
core4 = filter(row -> row.presence == 4, coredf)

struct MotifRep
    motif::String
    topo_id::Int
    presence::Int
    pattern9::Vector{Int}
end

# explicit core IDs you provided
core_ids_by_motif = Dict(
    "IAA" => 4532,
    "AAI" => 869,
    "III" => 2579,
    "AIA" => 2714,
)

reps_final = MotifRep[]

for (motif, tid) in core_ids_by_motif
    row_idx = findfirst(i -> coredf.topology[i] == tid, 1:nrow(coredf))
    if row_idx === nothing
        @warn "Core topology $tid for motif $motif not found in coretopologies.tsv"
        continue
    end
    row = coredf[row_idx, :]

    push!(reps_final,
          MotifRep(motif,
                   row.topology,
                   row.presence,
                   Int.(row.patternvec[1:9])))
end

println("Using explicit motif representatives:")
for r in reps_final
    println("  motif=$(r.motif), topo=$(r.topo_id), presence=$(r.presence)")
end

# column order
col_motifs = ["AIA", "III", "IAA", "AAI"]

println("Selected $(length(reps_final)) motif representatives:")
for r in reps_final
    println("  motif=$(r.motif), topo=$(r.topo_id), presence=$(r.presence)")
end

if length(reps_final) != 4
    @warn "Number of representatives is $(length(reps_final)) instead of 4; adjust selection logic as desired."
end

# ----------------------------------------------------------
# 3. Assign each topology to the closest motif representative
# ----------------------------------------------------------
λ_ap = 0.3

function assign_motif(pattern::AbstractVector{<:Integer}, presence::Int, reps::Vector{MotifRep})
    best_motif = nothing
    best_rep_idx = 0
    best_score = typemax(Float64)
    @inbounds for (idx, r) in enumerate(reps)
        d_h = hamming9(pattern, r.pattern9)
        d_ap = abs(presence - r.presence)
        score = d_h + λ_ap * d_ap
        if score < best_score
            best_score = score
            best_motif = r.motif
            best_rep_idx = idx
        end
    end
    return best_motif, best_rep_idx, best_score
end

df.motif = Vector{Union{String, Missing}}(missing, nrow(df))
df.rep_index = Vector{Union{Int, Missing}}(missing, nrow(df))
df.assign_score = Vector{Union{Float64, Missing}}(missing, nrow(df))

for (i, row) in enumerate(eachrow(df))
    p = Int.(row.patternvec[1:9])
    presence = row.presence
    motif, idx, score = assign_motif(p, presence, reps_final)
    df.motif[i] = motif
    df.rep_index[i] = idx
    df.assign_score[i] = score
end

println("Assigned all topologies to motif groups.")

# ----------------------------------------------------------
# 4. Build layout: 4 columns (motifs), rows by AP within motif
# ----------------------------------------------------------
motif_to_rows = Dict{String, Vector{Int}}()
for motif in col_motifs
    motif_to_rows[motif] = Int[]
end

for (i, row) in enumerate(eachrow(df))
    motif = row.motif
    if motif === missing || !(motif in col_motifs)
        continue
    end
    push!(motif_to_rows[motif], i)
end

# sort each group: core first, then by presence ascending
for motif in col_motifs
    idxs = motif_to_rows[motif]

    core_topos = [r.topo_id for r in reps_final if r.motif == motif]
    core_row_idx = nothing
    if !isempty(core_topos)
        tid = core_topos[1]
        core_row_idx = findfirst(i -> df.topology[i] == tid, idxs)
    end

    motif_to_rows[motif] = sort(idxs; by = i -> (
        (core_row_idx !== nothing && df.topology[i] == core_topos[1]) ? 0 : 1,
        df.presence[i],
        df.topology[i],
    ))
end

locsx = Float64[]
locsy = Float64[]
topoids = Int[]

for (col_idx, motif) in enumerate(col_motifs)
    rows = motif_to_rows[motif]
    for (row_idx, i) in enumerate(rows)
        push!(locsx, float(col_idx))
        push!(locsy, float(row_idx))
        push!(topoids, df.topology[i])
    end
end

# invert y so that row_idx = 1 is at the top
if !isempty(locsy)
    maxy_val = maximum(locsy)
    for k in 1:length(locsy)
        locsy[k] = maxy_val - locsy[k] + 1
    end
end

# ----------------------------------------------------------
# 5. Plot 3×3 patterns as blocks with 4 columns
# ----------------------------------------------------------
CairoMakie.activate!()

x = locsx
y = locsy
ntopos = length(x)

println("Preparing figure with $ntopos nodes.")

fig = Figure(size = (900, 1400))
ax = Axis(fig[1, 1];
    title = "Topology Columns by Motif",
    aspect = DataAspect()
)

ax.yticksvisible = false
ax.yticklabelsvisible = false
ax.yminorticksvisible = false
ax.ygridvisible = false
ax.yminorgridvisible = false

try
    ax.titlefontsize = 14
catch
end

imgw, imgh = 0.8, 0.8
vgap = 0.25
hgap = 1.0

# apply gaps
for k in 1:length(y)
    y[k] = y[k] * (imgh + vgap)
end
for k in 1:length(x)
    x[k] = x[k] * (imgw + hgap)
end

# draw each 3x3 pattern
for (idx, xi) in enumerate(x)
    yi = y[idx]
    topo_id = topoids[idx]

    row_idx = findfirst(i -> df.topology[i] == topo_id, 1:nrow(df))
    vals = df.patternvec[row_idx][1:9]

    # logical matrix with your intended indexing
    M = reshape(Int8.(vals), 3, 3)

    colors = Array{RGB{Float32}}(undef, 3, 3)

    # keep rows, reverse columns: j -> 4 - j
    for i in 1:3, j in 1:3
        v = M[i, j]
        col_makie = 4 - j          # 1↔3, 2↔2
        colors[i, col_makie] =
            v == 1  ? RGB{Float32}(0, 1, 0) :
            v == -1 ? RGB{Float32}(1, 0, 0) :
                    RGB{Float32}(1, 1, 1)
    end

    colormat = colors

    xcoords = (xi - imgw/2, xi + imgw/2)
    ycoords = (yi - imgh/2, yi + imgh/2)
    image!(ax, xcoords, ycoords, colormat; interpolate = false)

    xmin, xmax = xcoords
    ymin, ymax = ycoords

    lines!(ax, [xmin, xmax, xmax, xmin, xmin],
              [ymin, ymin, ymax, ymax, ymin];
              color = :black, linewidth = 1.0)

    dx = (xmax - xmin) / 3
    dy = (ymax - ymin) / 3
    for k in 1:2
        xline = xmin + k*dx
        lines!(ax, [xline, xline], [ymin, ymax]; color = :black, linewidth = 0.6)
        yline = ymin + k*dy
        lines!(ax, [xmin, xmax], [yline, yline]; color = :black, linewidth = 0.6)
    end
end

# column labels (motif names) at top
col_positions = Dict{String, Float64}()
for (col_idx, motif) in enumerate(col_motifs)
    idxs = motif_to_rows[motif]
    if !isempty(idxs)
        xs = [x[findfirst(==(df.topology[i]), topoids)] for i in idxs]
        col_positions[motif] = mean(xs)
    else
        col_positions[motif] = (col_idx * (imgw + hgap))
    end
end

ymax = isempty(y) ? 1.0 : maximum(y) + imgh
for motif in col_motifs
    xpos = col_positions[motif]
    text!(ax, xpos, ymax + imgh;
        text = motif,
        align = (:center, :bottom),
        fontsize = 16,
        color = :black
    )
end

if !isempty(x)
    minx = minimum(x) - imgw
    maxx = maximum(x) + imgw
    miny = minimum(y) - imgh
    maxy = ymax + 2imgh
    ax.limits = (minx, maxx, miny, maxy)
end

display(fig)
save(OUTPUT_FIG, fig)
println("Saved motif column graph to $(OUTPUT_FIG).")
