# ============================================================================
# AMReX / Castro plotfile reader: 1D, 2D and 3D, any number of AMR levels
# ============================================================================

const A_RAD = 7.5657e-15   # radiation constant [erg cm^-3 K^-4]

"""
    FabInfo{N}

One FAB (box of cells) of a level: its data file, the byte offset of its
`FAB ...` header line in that file, and its 0-based cell index bounds in that
level's index space.
"""
struct FabInfo{N}
    file::String
    offset::Int
    lo::NTuple{N,Int}
    hi::NTuple{N,Int}
end

"""
    LevelInfo{N}

One AMR level: its index-space domain, cell size `dx`, the refinement `ratio`
(per direction) to the next finer level (all 1 on the finest level), its step
number, its boxes (`fabs`) and the per-box extrema stored in `Cell_H`
(`nfabs x ncomp`, empty if absent).
"""
struct LevelInfo{N}
    level::Int
    domain_lo::NTuple{N,Int}
    domain_hi::NTuple{N,Int}
    dx::NTuple{N,Float64}
    ratio::NTuple{N,Int}
    step::Int
    fabs::Vector{FabInfo{N}}
    fab_min::Matrix{Float64}
    fab_max::Matrix{Float64}
end

"""
    PlotfileHeader{N}

Everything CasPost needs to know about an `N`-dimensional plotfile, parsed once
by [`read_header`](@ref).

Fields: `path`, `var_names`, `ndim`, `time` [s], `finest_level`, `prob_lo`,
`prob_hi` (physical domain corners), `coord_sys` (0 Cartesian, 1 cylindrical,
2 spherical), `ncomp`, and `levels` (one [`LevelInfo`](@ref) per level).
For convenience, `step`, `domain_lo`, `domain_hi`, `dx`, `fabs`, `fab_min` and
`fab_max` hold Level 0's values.
"""
struct PlotfileHeader{N}
    path::String
    var_names::Vector{String}
    ndim::Int
    time::Float64
    step::Int
    finest_level::Int
    prob_lo::NTuple{N,Float64}
    prob_hi::NTuple{N,Float64}
    domain_lo::NTuple{N,Int}
    domain_hi::NTuple{N,Int}
    dx::NTuple{N,Float64}
    coord_sys::Int
    ncomp::Int
    fabs::Vector{FabInfo{N}}
    fab_min::Matrix{Float64}
    fab_max::Matrix{Float64}
    levels::Vector{LevelInfo{N}}
end

function Base.show(io::IO, h::PlotfileHeader)
    n = grid_size(h)
    print(io, "PlotfileHeader(\"", basename(h.path), "\", ", h.ndim, "D ", join(n, "x"),
          h.finest_level > 0 ? ", $(h.finest_level + 1) levels" : "",
          ", ", length(h.var_names), " vars, t = ", h.time, " s, coord_sys = ", h.coord_sys, ")")
end

_level(h::PlotfileHeader, level::Integer) =
    0 <= level <= h.finest_level ? h.levels[level+1] :
    throw(ArgumentError("level $level does not exist; \"$(basename(h.path))\" has levels 0:$(h.finest_level)"))

"Number of cells in each direction of the whole domain at `level` (default 0)."
grid_size(h::PlotfileHeader; level::Integer = 0) =
    (L = _level(h, level); ntuple(d -> L.domain_hi[d] - L.domain_lo[d] + 1, h.ndim))

"Physical limits `((lo, hi), …)` of the domain, one pair per dimension."
domain_limits(h::PlotfileHeader) = ntuple(d -> (h.prob_lo[d], h.prob_hi[d]), h.ndim)

"Product of the refinement ratios from `coarse` up to `fine` (per direction)."
function refinement_factor(h::PlotfileHeader, coarse::Integer, fine::Integer)
    R = ntuple(_ -> 1, h.ndim)
    for l in coarse:fine-1
        R = R .* h.levels[l+1].ratio
    end
    return R
end

# ----------------------------------------------------------------------------
# Header parsing
# ----------------------------------------------------------------------------

const _BOX_RE = r"\(\(\s*([-\d,\s]+)\)\s*\(\s*([-\d,\s]+)\)\s*\(\s*([\d,\s]+)\)\s*\)"

_ints(s) = parse.(Int, filter(!isempty, strip.(split(s, ','))))

function _parse_box(m::RegexMatch, N::Integer, where_)
    lo, hi, typ = _ints(m.captures[1]), _ints(m.captures[2]), _ints(m.captures[3])
    (length(lo) == N && length(hi) == N) ||
        error("Box \"$(m.match)\" in $where_ is not $(N)-dimensional")
    all(==(0), typ) ||
        error("Box \"$(m.match)\" in $where_ is not cell-centred; only cell-centred plotfile data is supported")
    return Tuple(lo), Tuple(hi)
end

_parse_boxes(s, N, where_) = [_parse_box(m, N, where_) for m in eachmatch(_BOX_RE, s)]

_parse_floats(s) = parse.(Float64, split(strip(s)))

"""
    read_header(path) -> PlotfileHeader

Parse the global `Header` and every level's `Cell_H` of a plotfile directory.
Errors with a clear message for checkpoints, unsupported dimensions, missing
level data or inconsistent metadata.
"""
function read_header(path::AbstractString)
    path = String(path)
    hfile = joinpath(path, "Header")
    isfile(hfile) || error("No plotfile Header found in \"$path\"")
    L = readlines(hfile)
    if !startswith(strip(L[1]), "HyperCLaw")
        startswith(strip(L[1]), "CheckPoint") &&
            error("\"$path\" is a checkpoint, not a plotfile; CasPost reads plotfiles (amr.plot_file)")
        error("\"$path\" does not look like an AMReX plotfile (first Header line: \"$(L[1])\")")
    end

    n_vars = parse(Int, strip(L[2]))
    var_names = String.(strip.(L[3:2+n_vars]))
    k = 2 + n_vars

    N = parse(Int, strip(L[k+1]))
    1 <= N <= 3 || error("\"$path\" has spacedim = $N; expected 1, 2 or 3")
    time         = parse(Float64, strip(L[k+2]))
    finest_level = parse(Int, strip(L[k+3]))
    prob_lo      = NTuple{N,Float64}(_parse_floats(L[k+4])[1:N])
    prob_hi      = NTuple{N,Float64}(_parse_floats(L[k+5])[1:N])
    domains      = _parse_boxes(L[k+7], N, "Header")
    length(domains) >= finest_level + 1 ||
        error("Header of \"$path\" lists $(length(domains)) level domains for finest_level = $finest_level")
    steps        = parse.(Int, split(strip(L[k+8])))
    dxs          = [NTuple{N,Float64}(_parse_floats(L[k+9+l])[1:N]) for l in 0:finest_level]
    coord_sys    = parse(Int, strip(L[k+10+finest_level]))
    coord_sys in (0, 1, 2) || error("\"$path\": unknown coord_sys $coord_sys")
    (coord_sys == 0 || N <= 2) || error("\"$path\": $(N)D plotfiles must be Cartesian, got coord_sys = $coord_sys")

    # Refinement ratio per direction, from the domain sizes (the Header's single
    # integer per level is only the x ratio)
    sizes = [ntuple(d -> domains[l+1][2][d] - domains[l+1][1][d] + 1, N) for l in 0:finest_level]
    ratios = NTuple{N,Int}[]
    for l in 0:finest_level
        if l == finest_level
            push!(ratios, ntuple(_ -> 1, N))
        else
            r = sizes[l+2] .÷ sizes[l+1]
            all(sizes[l+2] .== r .* sizes[l+1]) ||
                error("\"$path\": level $(l+1) domain $(sizes[l+2]) is not an integer refinement of level $l $(sizes[l+1])")
            push!(ratios, r)
        end
    end

    levels = LevelInfo{N}[]
    for l in 0:finest_level
        i_pref = findfirst(s -> startswith(strip(s), "Level_$l/"), L)
        prefix = isnothing(i_pref) ? "Level_$l/Cell" : String(strip(L[i_pref]))
        cell_h = joinpath(path, prefix * "_H")
        isfile(cell_h) || error(l == 0 ? "Missing \"$cell_h\"" :
            "\"$path\" declares finest_level = $finest_level but \"$cell_h\" is missing " *
            "(partial copy?). Read the levels that exist with level = $(l - 1).")
        ncomp, fabs, fmin, fmax = _read_cell_h(cell_h, joinpath(path, dirname(prefix)), N)
        ncomp == n_vars ||
            error("Level $l Cell_H lists $ncomp components but Header lists $n_vars variables in \"$path\"")
        dlo, dhi = domains[l+1]
        for f in fabs
            (all(f.lo .>= dlo) && all(f.hi .<= dhi)) ||
                error("\"$path\" level $l: box $(f.lo)-$(f.hi) lies outside the domain $dlo-$dhi")
        end
        if l == 0
            ncells = sum(f -> prod(f.hi .- f.lo .+ 1), fabs)
            ncells == prod(sizes[1]) ||
                error("Level-0 boxes cover $ncells cells but the domain has $(prod(sizes[1])) in \"$path\"")
            # with the right cell count, no overlaps means the boxes tile the domain exactly
            _check_disjoint(fabs, path)
        else
            r = ratios[l]
            if any(f -> any((f.lo .% r) .!= 0) || any(((f.hi .+ 1) .% r) .!= 0), fabs)
                @warn "\"$(basename(path))\": some level-$l boxes are not aligned to level-$(l-1) cells" maxlog = 1
            end
        end
        step = length(steps) > l ? steps[l+1] : steps[end]
        push!(levels, LevelInfo{N}(l, dlo, dhi, dxs[l+1], ratios[l+1], step, fabs, fmin, fmax))
    end

    L0 = levels[1]
    return PlotfileHeader{N}(path, var_names, N, time, L0.step, finest_level, prob_lo, prob_hi,
                             L0.domain_lo, L0.domain_hi, L0.dx, coord_sys, n_vars,
                             L0.fabs, L0.fab_min, L0.fab_max, levels)
end

read_header(h::PlotfileHeader) = h

# Sort-and-sweep along x: error if any two boxes overlap
function _check_disjoint(fabs::Vector{FabInfo{N}}, path) where {N}
    order = sortperm(fabs; by = f -> f.lo[1])
    for (a, ia) in enumerate(order)
        fa = fabs[ia]
        for ib in @view order[a+1:end]
            fb = fabs[ib]
            fb.lo[1] > fa.hi[1] && break
            if all(max.(fa.lo, fb.lo) .<= min.(fa.hi, fb.hi))
                error("\"$path\": level-0 boxes $(fa.lo)-$(fa.hi) and $(fb.lo)-$(fb.hi) overlap")
            end
        end
    end
end

function _read_cell_h(cell_h::AbstractString, level_dir::AbstractString, N::Integer)
    L = readlines(cell_h)
    ncomp = parse(Int, strip(L[3]))

    boxes = Tuple{NTuple{N,Int},NTuple{N,Int}}[]
    files = Tuple{String,Int}[]
    for line in L
        s = strip(line)
        if startswith(s, "((")
            m = match(_BOX_RE, s)
            isnothing(m) || push!(boxes, _parse_box(m, N, cell_h))
        elseif startswith(s, "FabOnDisk:")
            parts = split(s)
            push!(files, (joinpath(level_dir, String(parts[2])), parse(Int, parts[3])))
        end
    end
    length(boxes) == length(files) ||
        error("\"$cell_h\": $(length(boxes)) boxes but $(length(files)) FabOnDisk entries")
    fabs = [FabInfo{N}(files[i][1], files[i][2], boxes[i][1], boxes[i][2]) for i in eachindex(boxes)]

    # Per-FAB min/max blocks: "nfabs,ncomp" followed by nfabs comma-separated lines
    nf = length(fabs)
    fab_min = Matrix{Float64}(undef, 0, 0)
    fab_max = Matrix{Float64}(undef, 0, 0)
    marks = findall(l -> occursin(r"^\s*\d+\s*,\s*\d+\s*$", l), L)
    if length(marks) >= 2
        try
            fab_min = _parse_minmax(L, marks[1], nf, ncomp)
            fab_max = _parse_minmax(L, marks[2], nf, ncomp)
        catch err
            err isa ArgumentError || err isa BoundsError || rethrow()
            fab_min = Matrix{Float64}(undef, 0, 0)
            fab_max = Matrix{Float64}(undef, 0, 0)
        end
    end
    return ncomp, fabs, fab_min, fab_max
end

function _parse_minmax(L, mark, nf, ncomp)
    M = Matrix{Float64}(undef, nf, ncomp)
    for i in 1:nf
        vals = filter(!isempty, strip.(split(L[mark+i], ',')))
        M[i, :] .= parse.(Float64, vals[1:ncomp])
    end
    return M
end

# ----------------------------------------------------------------------------
# FAB binary data
# ----------------------------------------------------------------------------

# "FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))((0,0) (255,127) (0,0)) 21"
const _FAB_RE = r"^FAB \(\((\d+),\s*\(([^)]*)\)\),\((\d+),\s*\(([^)]*)\)\)\)(\(.*\))\s+(\d+)\s*$"

function _parse_fab_header(line::AbstractString, file, N)
    m = match(_FAB_RE, strip(line))
    isnothing(m) && error("Unrecognised FAB header in \"$file\": \"$line\"")
    nbytes = parse(Int, m.captures[1])
    order  = parse.(Int, split(m.captures[4]))
    T = nbytes == 8 ? Float64 : nbytes == 4 ? Float32 :
        error("Unsupported real size $nbytes bytes in \"$file\"")
    little = order == collect(nbytes:-1:1)
    big    = order == collect(1:nbytes)
    (little || big) || error("Unsupported byte order $(order) in \"$file\"")
    bm = match(_BOX_RE, m.captures[5])
    isnothing(bm) && error("Unrecognised box in FAB header in \"$file\": \"$line\"")
    lo, hi = _parse_box(bm, N, file)
    return T, big, lo, hi, parse(Int, m.captures[6])
end

"""
    Patch{N}

Data of one box (clipped to a requested region) on one level: 0-based `lo`/`hi`
in that level's index space and one array per requested component.
"""
struct Patch{N}
    level::Int
    lo::NTuple{N,Int}
    hi::NTuple{N,Int}
    data::Vector{Array{Float64,N}}
end

"""
    read_patches(h, comps; level = 0, lo = nothing, hi = nothing) -> Vector{Patch}

Read the stored components with (1-based) indices `comps` from every box of
`level` that intersects the index box `lo:hi` (default: the whole level),
clipped to it. Only the requested bytes are read: each component of a FAB is
one contiguous block, and within it a range of planes along the last axis is
contiguous too, so slabs and slices normal to the last axis read only those
planes.
"""
function read_patches(h::PlotfileHeader{N}, comps::AbstractVector{<:Integer};
                      level::Integer = 0, lo = nothing, hi = nothing) where {N}
    Lv = _level(h, level)
    qlo = isnothing(lo) ? Lv.domain_lo : NTuple{N,Int}(lo)
    qhi = isnothing(hi) ? Lv.domain_hi : NTuple{N,Int}(hi)
    for c in comps
        1 <= c <= h.ncomp || throw(ArgumentError("component index $c out of range 1:$(h.ncomp)"))
    end

    # FABs that intersect the request, grouped by data file
    by_file = Dict{String,Vector{Int}}()
    for (i, f) in pairs(Lv.fabs)
        (all(f.hi .>= qlo) && all(f.lo .<= qhi)) || continue
        push!(get!(by_file, f.file, Int[]), i)
    end
    files = collect(keys(by_file))
    results = Vector{Vector{Patch{N}}}(undef, length(files))

    read_file(t) = begin
        file = files[t]
        isfile(file) || error("Missing FAB data file \"$file\"")
        local_patches = Patch{N}[]
        open(file, "r") do io
            for i in by_file[file]
                push!(local_patches, _read_fab(io, file, Lv.fabs[i], comps, qlo, qhi, h.ncomp, level))
            end
        end
        results[t] = local_patches
    end
    if Threads.nthreads() > 1 && length(files) > 1
        try
            Threads.@threads for t in eachindex(files)
                read_file(t)
            end
        catch err
            throw(_first_task_error(err))
        end
    else
        foreach(read_file, eachindex(files))
    end
    return reduce(vcat, results; init = Patch{N}[])
end

# Unwrap the original error from a failed threaded loop
_first_task_error(err::TaskFailedException) = _first_task_error(err.task.exception)
_first_task_error(err::CompositeException) = _first_task_error(first(err.exceptions))
_first_task_error(err) = err

function _read_fab(io, file, fab::FabInfo{N}, comps, qlo, qhi, ncomp, level) where {N}
    out = Vector{Array{Float64,N}}(undef, length(comps))
    olo, ohi = _read_fab!(io, file, fab, comps, qlo, qhi, ncomp) do k, _, _, buf
        out[k] = Array{Float64,N}(buf)
    end
    return Patch{N}(level, NTuple{N,Int}(olo), NTuple{N,Int}(ohi), out)
end

# Read the overlap of a FAB with qlo:qhi for each component and hand it to
# `sink(k, olo, ohi, view)`; returns the overlap bounds.
function _read_fab!(sink, io, file, fab::FabInfo{N}, comps, qlo, qhi, ncomp) where {N}
    seek(io, fab.offset)
    T, swap, flo, fhi, nc = _parse_fab_header(readline(io), file, N)
    (flo == fab.lo && fhi == fab.hi) ||
        error("FAB box $flo-$fhi in \"$file\" does not match Cell_H box $(fab.lo)-$(fab.hi)")
    nc == ncomp || error("FAB in \"$file\" has $nc components, expected $ncomp")
    data_start = position(io)

    fsize = fhi .- flo .+ 1
    olo = max.(flo, qlo)                 # overlap with the request
    ohi = min.(fhi, qhi)
    osize = ohi .- olo .+ 1

    # Contiguous slab: full extent in the first N-1 axes, overlap range in the last
    plane = prod(fsize[1:N-1])
    nplanes = osize[N]
    slab_dims = (fsize[1:N-1]..., nplanes)
    buf = Array{T,N}(undef, slab_dims)
    sub = ntuple(d -> d < N ? ((olo[d]-flo[d]+1):(ohi[d]-flo[d]+1)) : (1:nplanes), N)

    for (k, c) in pairs(comps)
        offset = data_start + ((c - 1) * prod(fsize) + (olo[N] - flo[N]) * plane) * sizeof(T)
        seek(io, offset)
        try
            read!(io, buf)
        catch err
            err isa EOFError || rethrow()
            error("\"$file\" is truncated: FAB $flo-$fhi, component $c ends past end of file")
        end
        swap && map!(ntoh, buf, buf)
        sink(k, olo, ohi, view(buf, sub...))
    end
    return olo, ohi
end

"""
    read_components(h, comps; level = 0, lo = nothing, hi = nothing) -> Vector{Array{Float64,N}}

Stored components `comps` on a uniform grid at `level` covering the index box
`lo:hi` (default: the whole domain). Where `level` has no data of its own, the
values come from the finest coarser level that covers the cell (each coarse
cell repeated over the fine cells it contains). Castro averages finer data
down onto coarser levels before writing, so every level is a consistent
representation at its own resolution.
"""
function read_components(h::PlotfileHeader{N}, comps::AbstractVector{<:Integer};
                         level::Integer = 0, lo = nothing, hi = nothing) where {N}
    Lt = _level(h, level)
    blo = isnothing(lo) ? Lt.domain_lo : NTuple{N,Int}(lo)
    bhi = isnothing(hi) ? Lt.domain_hi : NTuple{N,Int}(hi)
    # No pre-fill: level 0 always covers the whole request (read_header checks that
    # its boxes tile the domain exactly), so every cell is written below.
    out = [Array{Float64,N}(undef, (bhi .- blo .+ 1)...) for _ in comps]
    isempty(comps) && return out

    for lev in 0:level
        if lev == level
            _read_level_into!(out, h, comps, level, blo, bhi)   # no resampling: read straight into place
            continue
        end
        R = refinement_factor(h, lev, level)
        clo = fld.(blo, R)                      # request box on level `lev`
        chi = fld.(bhi, R)
        for p in read_patches(h, comps; level = lev, lo = clo, hi = chi)
            _inject!(out, p, R, blo, bhi)
        end
    end
    return out
end

# Read the boxes of `level` intersecting blo:bhi directly into `out` (same level).
function _read_level_into!(out::Vector{Array{Float64,N}}, h::PlotfileHeader{N}, comps, level, blo, bhi) where {N}
    Lv = _level(h, level)
    by_file = Dict{String,Vector{Int}}()
    for (i, f) in pairs(Lv.fabs)
        (all(f.hi .>= blo) && all(f.lo .<= bhi)) || continue
        push!(get!(by_file, f.file, Int[]), i)
    end
    files = collect(keys(by_file))
    read_file(t) = begin
        file = files[t]
        isfile(file) || error("Missing FAB data file \"$file\"")
        open(file, "r") do io
            for i in by_file[file]
                _read_fab!(io, file, Lv.fabs[i], comps, blo, bhi, h.ncomp) do k, olo, ohi, buf
                    out[k][ntuple(d -> (olo[d]-blo[d]+1):(ohi[d]-blo[d]+1), N)...] .= buf
                end
            end
        end
    end
    if Threads.nthreads() > 1 && length(files) > 1
        try
            Threads.@threads for t in eachindex(files)
                read_file(t)
            end
        catch err
            throw(_first_task_error(err))
        end
    else
        foreach(read_file, eachindex(files))
    end
    return out
end

# Copy a patch onto the target grid, repeating each cell R[d] times per axis.
function _inject!(out::Vector{Array{Float64,N}}, p::Patch{N}, R::NTuple{N,Int}, blo, bhi) where {N}
    if all(==(1), R)
        rng = ntuple(d -> (p.lo[d]-blo[d]+1):(p.hi[d]-blo[d]+1), N)
        for (k, a) in pairs(p.data)
            out[k][rng...] .= a
        end
        return
    end
    for I in CartesianIndices(p.data[1])
        c = ntuple(d -> p.lo[d] + I[d] - 1, N)            # coarse cell index
        flo = max.(c .* R, blo)
        fhi = min.(c .* R .+ R .- 1, bhi)
        rng = ntuple(d -> (flo[d]-blo[d]+1):(fhi[d]-blo[d]+1), N)
        for (k, a) in pairs(p.data)
            out[k][rng...] .= a[I]
        end
    end
end

# ----------------------------------------------------------------------------
# Derived variables
# ----------------------------------------------------------------------------

# |v| and ½ρv² from 1–3 velocity components, as single fused loops
# (operation order ((a² + b²) + c²) as before, so results are unchanged).
function _magnitude(vs)
    length(vs) == 1 && (a = vs[1]; return @. sqrt(a^2))
    length(vs) == 2 && ((a, b) = vs; return @. sqrt(a^2 + b^2))
    (a, b, c) = vs
    return @. sqrt(a^2 + b^2 + c^2)
end

function _kinetic(ρ, vs)
    length(vs) == 1 && (a = vs[1]; return @. 0.5 * ρ * (a^2))
    length(vs) == 2 && ((a, b) = vs; return @. 0.5 * ρ * (a^2 + b^2))
    (a, b, c) = vs
    return @. 0.5 * ρ * (a^2 + b^2 + c^2)
end

_vel_comps(names) = filter(v -> _available(names, v), ["x_velocity", "y_velocity", "z_velocity"])

# Returns (deps, f) for a variable that can be derived from available ones, else nothing.
function _derived_rule(names::Vector{String}, name::AbstractString)
    rule = if name in ("magvel", "velocity_magnitude")
        vc = _vel_comps(names)
        length(vc) >= 1 ? (vc, (vs...) -> _magnitude(vs)) : nothing
    elseif name in ("x_velocity", "y_velocity", "z_velocity")
        mom = string(name[1], "mom")
        ([mom, "density"], (m, ρ) -> m ./ ρ)
    elseif name == "kineng"
        vc = _vel_comps(names)
        length(vc) >= 1 ? (["density"; vc], (ρ, vs...) -> _kinetic(ρ, vs)) : nothing
    elseif name == "T_rad"
        (["rad"], E -> (max.(E, 0.0) ./ A_RAD) .^ 0.25)
    elseif (m = match(r"^X\((.+)\)$", name)) !== nothing
        (["rho_" * m.captures[1], "density"], (a, ρ) -> a ./ ρ)
    else
        nothing
    end
    isnothing(rule) && return nothing
    all(d -> _available(names, d), rule[1]) || return nothing
    return rule
end

_available(names::Vector{String}, v::AbstractString) = v in names || _derived_rule(names, v) !== nothing

"""
    list_variables(path; derived = false) -> Vector{String}

Variables stored in the plotfile. With `derived = true`, also list the
variables CasPost can compute from them (e.g. `magvel`, `X(He4)`, `T_rad`).
"""
function list_variables(path; derived::Bool = false)
    h = read_header(path)
    derived || return copy(h.var_names)
    extra = ["magvel", "velocity_magnitude", "x_velocity", "y_velocity", "z_velocity",
             "kineng", "T_rad"]
    for v in h.var_names
        startswith(v, "rho_") && !(v in ("rho_e", "rho_E", "rho_enuc")) &&
            push!(extra, "X(" * v[5:end] * ")")
    end
    return vcat(h.var_names, filter(v -> !(v in h.var_names) && _available(h.var_names, v), extra))
end

function _collect_native!(set::Vector{String}, names, name)
    if name in names
        name in set || push!(set, name)
        return
    end
    rule = _derived_rule(names, name)
    isnothing(rule) && error("Variable '$name' not found and cannot be derived. Available: " *
                             join(names, ", "))
    foreach(d -> _collect_native!(set, names, d), rule[1])
end

function _resolve!(cache::Dict{String,<:AbstractArray}, names, name)
    haskey(cache, name) && return cache[name]
    deps, f = _derived_rule(names, name)
    args = [_resolve!(cache, names, d) for d in deps]
    return cache[name] = f(args...)
end

# ----------------------------------------------------------------------------
# Public loading API
# ----------------------------------------------------------------------------

const DEFAULT_MAX_BYTES = 2^31   # 2 GiB

_axis_index(h, axis::Integer) = 1 <= axis <= h.ndim ? Int(axis) :
    throw(ArgumentError("axis $axis out of range 1:$(h.ndim)"))
function _axis_index(h, axis::Union{Symbol,AbstractString})
    a = String(axis)
    names = axis_names(h)
    i = findfirst(==(a), names)
    isnothing(i) && (i = findfirst(==(a), ("x", "y", "z")[1:h.ndim]))
    isnothing(i) && throw(ArgumentError("unknown axis :$a; this plotfile's axes are $(join(names, ", "))"))
    return i
end

# Index of the cell containing physical coordinate `x` along axis `d` at a level
function _cell_index(h, Lv, d, x)
    i = floor(Int, (x - h.prob_lo[d]) / Lv.dx[d]) + Lv.domain_lo[d]
    return clamp(i, Lv.domain_lo[d], Lv.domain_hi[d])
end

# Index box at `level` for a physical `region` ((lo, hi) per axis, `nothing` = whole axis)
# and an optional `slice = (axis, position)`.
function _index_box(h::PlotfileHeader{N}, level, region, slice) where {N}
    Lv = _level(h, level)
    lo = collect(Lv.domain_lo)
    hi = collect(Lv.domain_hi)
    if !isnothing(region)
        length(region) == N || throw(ArgumentError("region needs one (lo, hi) pair per dimension ($N)"))
        for d in 1:N
            r = region[d]
            isnothing(r) && continue
            a, b = minmax(Float64(r[1]), Float64(r[2]))
            lo[d] = max(lo[d], _cell_index(h, Lv, d, a))
            # a region ending exactly on a cell edge does not include the next cell
            ib = floor(Int, (b - h.prob_lo[d]) / Lv.dx[d]) + Lv.domain_lo[d]
            ib = (b - h.prob_lo[d]) / Lv.dx[d] == ib - Lv.domain_lo[d] ? ib - 1 : ib
            hi[d] = min(hi[d], max(ib, lo[d]))
        end
    end
    sd = nothing
    if !isnothing(slice)
        sd = _axis_index(h, slice[1])
        i = _cell_index(h, Lv, sd, Float64(slice[2]))
        lo[sd] = hi[sd] = i
    end
    any(lo .> hi) && throw(ArgumentError("region is empty"))
    return NTuple{N,Int}(lo), NTuple{N,Int}(hi), sd
end

function _resolve_level(h, level, allow_amr)
    if !isnothing(allow_amr)
        Base.depwarn("`allow_amr` is deprecated; use `level = 0` for the coarsest level or `level = :finest` (the default).",
                     :load_variables)
        allow_amr && return 0
    end
    level === :finest && return h.finest_level
    level isa Integer || throw(ArgumentError("level must be an integer or :finest, got $level"))
    _level(h, level)
    return Int(level)
end

"""
    load_variables(path, names; level = :finest, region = nothing, slice = nothing,
                   max_bytes = 2^31) -> Dict{String,Array{Float64}}

Load several variables from one plotfile in a single pass, on a uniform grid.

* `level` – resolution of the result: `:finest` (default) or a level number.
  For AMR plotfiles each cell takes its value from the finest level that
  covers it at or below `level` (coarse cells are repeated over the finer
  cells they contain; finer levels are already averaged down by Castro).
* `region` – physical bounds `((lo, hi), …)` per axis (`nothing` for a whole
  axis); only the boxes that intersect it are read.
* `slice = (axis, position)` – a single plane through the domain, e.g.
  `(:z, 0.0)` in 3D; the result has one dimension fewer.
* `max_bytes` – refuse requests whose arrays would exceed this size (default
  2 GiB) and suggest a coarser `level` or a `region` instead.

`path` may also be a [`PlotfileHeader`](@ref). Derived variables (used when
not stored): `magvel` / `velocity_magnitude`, `x/y/z_velocity` (from
momenta), `kineng`, `T_rad` (from `rad`), `X(spec)` (from `rho_spec / density`).
"""
function load_variables(path, names::AbstractVector{<:AbstractString};
                        level = :finest, region = nothing, slice = nothing,
                        max_bytes::Real = DEFAULT_MAX_BYTES, allow_amr = nothing)
    h = read_header(path)
    lev = _resolve_level(h, level, allow_amr)
    lo, hi, sd = _index_box(h, lev, region, slice)

    native = String[]
    for n in names
        _collect_native!(native, h.var_names, n)
    end
    nextra = count(n -> !(n in h.var_names), names)
    nbytes = prod(hi .- lo .+ 1) * 8 * (length(native) + nextra)
    if nbytes > max_bytes
        error(@sprintf("Loading %d variable(s) at level %d would need %.2f GB (limit %.2f GB). ",
                       length(names), lev, nbytes / 1e9, max_bytes / 1e9) *
              "Use a coarser level (level = 0 … $(lev - 1)), a region = ((lo, hi), …), a slice, " *
              "or raise max_bytes.")
    end

    comps = [findfirst(==(n), h.var_names) for n in native]
    data = read_components(h, comps; level = lev, lo, hi)
    if !isnothing(sd)
        data = [dropdims(a; dims = sd) for a in data]
    end
    cache = Dict{String,Array{Float64}}(zip(native, data))
    for n in names
        n in h.var_names || @debug "Deriving '$n' from stored components"
        _resolve!(cache, h.var_names, n)
    end
    return Dict{String,Array{Float64}}(String(n) => cache[n] for n in names)
end

"""
    load_variable_data(path, var_name; level = :finest, region = nothing, slice = nothing)

Load one variable. Returns `(data, limits…, time)`: the array, one
`(lo, hi)` physical-limits pair per dimension of the result, and the
simulation time in seconds. In 2D this is `(data, (rlo, rhi), (zlo, zhi), t)`.
With `region`/`slice`, the limits are those of the returned cells.
"""
function load_variable_data(path, var_name::AbstractString; level = :finest, region = nothing,
                            slice = nothing, max_bytes::Real = DEFAULT_MAX_BYTES, allow_amr = nothing)
    h = read_header(path)
    lev = _resolve_level(h, level, allow_amr)
    data = load_variables(h, [var_name]; level = lev, region, slice, max_bytes)[var_name]
    lo, hi, sd = _index_box(h, lev, region, slice)
    return (data, _box_limits(h, lev, lo, hi, sd)..., h.time)
end

# Physical limits of an index box at a level (exact prob_lo/prob_hi for whole axes)
function _box_limits(h, lev, lo, hi, skip = nothing)
    Lv = _level(h, lev)
    lim(d) = (lo[d] == Lv.domain_lo[d] ? h.prob_lo[d] : h.prob_lo[d] + (lo[d] - Lv.domain_lo[d]) * Lv.dx[d],
              hi[d] == Lv.domain_hi[d] ? h.prob_hi[d] : h.prob_lo[d] + (hi[d] - Lv.domain_lo[d] + 1) * Lv.dx[d])
    return Tuple(lim(d) for d in 1:h.ndim if d != skip)
end

"Backward-compatible alias of [`load_variable_data`](@ref)."
read_castro_native(path, var_name; kw...) = load_variable_data(path, var_name; kw...)
