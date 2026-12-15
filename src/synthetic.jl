# Writes small but valid AMReX plotfiles (1D, 2D or 3D, one or more levels).
# Used by the precompile workload and the tests.

"Value stored for component `c` at 0-based cell index (i, j, …) of level 0."
synthetic_value(c, i, j = 0, k = 0) = 1.0 + c * 1000.0 + i + 0.01 * j + 1e-4 * k

"Default smooth, positive field for multi-level files: component `c` at physical position `x`."
synthetic_field(c, x) = 1.0 + c * 10.0 + sum(k * x[k]^2 for k in eachindex(x)) / 100

_boxstr(lo, hi) = "((" * join(lo, ",") * ") (" * join(hi, ",") * ") (" * join(zero.(lo), ",") * "))"

"""
    write_synthetic_plotfile(dir; kwargs...) -> dir

Write a valid plotfile to `dir`.

* `vars` – variable names; `time`, `coord_sys`.
* `ncell` – level-0 cells per direction (its length sets the dimension);
  `nx`, `ny` are shorthands for 2D. `prob_lo`, `prob_hi` – domain corners.
* `split = 2` – level 0 is cut into `split` boxes along x.
* `levels` – refined levels as `[(ratio, [(lo, hi), …]), …]`: the refinement
  ratio from the previous level (integer or tuple) and the 0-based index boxes
  of the new level, in its own index space.
* `values(c, i, j, …)` – level-0 data by 0-based index (single-level files only).
* `field(c, x)` – data by physical cell-centre position; used on every level.
  Each covered coarse cell is replaced by the exact-volume-weighted average of
  its children, as Castro does before writing. Default for multi-level files:
  [`synthetic_field`](@ref).
* `T = Float64`, `bigendian = false` – binary format of the FABs.
"""
function write_synthetic_plotfile(dir; vars = ["density", "x_velocity", "y_velocity"],
                                  nx = 8, ny = 6, ncell = nothing,
                                  prob_lo = (0.0, -3.0), prob_hi = (8.0, 3.0),
                                  time = 1.5e5, coord_sys = 1, split = 2, levels = [],
                                  values = synthetic_value, field = nothing,
                                  T = Float64, bigendian = false)
    n0 = isnothing(ncell) ? (nx, ny) : Tuple(ncell)
    N = length(n0)
    plo = NTuple{N,Float64}(Tuple(prob_lo)[1:N])
    phi = NTuple{N,Float64}(Tuple(prob_hi)[1:N])
    nc = length(vars)
    L = length(levels)
    isnothing(field) && L > 0 && (field = synthetic_field)

    # ---------------------------------------------------------- level layout
    ratios = [ntuple(_ -> 1, N)]                     # ratio from previous level
    for (r, _) in levels
        push!(ratios, r isa Integer ? ntuple(_ -> Int(r), N) : NTuple{N,Int}(Tuple(r)))
    end
    nlev = [n0]
    for l in 1:L
        push!(nlev, nlev[end] .* ratios[l+1])
    end
    dx = [(phi .- plo) ./ n for n in nlev]
    step0 = cumsum(vcat(0, fill(n0[1] ÷ split, split - 1)))
    boxes = Vector{Vector{Tuple{NTuple{N,Int},NTuple{N,Int}}}}()
    push!(boxes, [(ntuple(d -> d == 1 ? s : 0, N),
                   ntuple(d -> d == 1 ? (b < split ? step0[b+1] - 1 : n0[1] - 1) : n0[d] - 1, N))
                  for (b, s) in enumerate(step0)])
    for (_, bs) in levels
        push!(boxes, [(NTuple{N,Int}(Tuple(lo)), NTuple{N,Int}(Tuple(hi))) for (lo, hi) in bs])
    end

    # ---------------------------------------------------- data on every level
    edges(l, d) = range(plo[d], phi[d]; length = nlev[l+1][d] + 1)
    dense = Vector{Vector{Array{Float64,N}}}()
    for l in 0:L
        comps = Array{Float64,N}[]
        for c in 1:nc
            A = Array{Float64,N}(undef, nlev[l+1]...)
            for I in CartesianIndices(A)
                if isnothing(field)
                    A[I] = values(c, (Tuple(I) .- 1)...)
                else
                    x = ntuple(d -> (edges(l, d)[I[d]] + edges(l, d)[I[d]+1]) / 2, N)
                    A[I] = field(c, x)
                end
            end
            push!(comps, A)
        end
        push!(dense, comps)
    end
    # Average down: coarse cells covered by the next finer level take the
    # exact-volume-weighted mean of their children (finest first).
    for l in L-1:-1:0
        r = ratios[l+2]
        for (flo, fhi) in boxes[l+2]
            for C in CartesianIndices(ntuple(d -> fld(flo[d], r[d]):fld(fhi[d], r[d]), N))
                c0 = Tuple(C)
                num = zeros(nc); den = 0.0
                for K in CartesianIndices(ntuple(d -> c0[d]*r[d]:c0[d]*r[d]+r[d]-1, N))
                    k = Tuple(K)
                    lo_e = ntuple(d -> edges(l + 1, d)[k[d]+1], N)
                    hi_e = ntuple(d -> edges(l + 1, d)[k[d]+2], N)
                    V = _cell_volume(coord_sys, lo_e, hi_e)
                    den += V
                    for c in 1:nc
                        num[c] += V * dense[l+2][c][(k .+ 1)...]
                    end
                end
                for c in 1:nc
                    dense[l+1][c][(c0 .+ 1)...] = num[c] / den
                end
            end
        end
    end

    # ------------------------------------------------------------------ Header
    mkpath(dir)
    open(joinpath(dir, "Header"), "w") do io
        println(io, "HyperCLaw-V1.1")
        println(io, nc)
        foreach(v -> println(io, v), vars)
        println(io, N)
        println(io, time)
        println(io, L)
        println(io, join(plo, " "), " ")
        println(io, join(phi, " "), " ")
        println(io, L > 0 ? join((ratios[l+1][1] for l in 1:L), " ") * " " : "")
        println(io, join((_boxstr(ntuple(_ -> 0, N), nlev[l+1] .- 1) for l in 0:L), " "), " ")
        println(io, join(fill("7", L + 1), " "), " ")
        for l in 0:L
            println(io, join(dx[l+1], " "), " ")
        end
        println(io, coord_sys)
        println(io, 0)
        for l in 0:L
            println(io, l, " ", length(boxes[l+1]), " ", time)
            println(io, 7)
            for (lo, hi) in boxes[l+1]
                for d in 1:N
                    println(io, plo[d] + lo[d] * dx[l+1][d], " ", plo[d] + (hi[d] + 1) * dx[l+1][d])
                end
            end
            println(io, "Level_$l/Cell")
        end
    end

    # ------------------------------------------------------- Cell_D and Cell_H
    nbytes = sizeof(T)
    real_desc = T == Float64 ? "(8, (64 11 52 0 1 12 0 1023))" : "(4, (32 8 23 0 1 9 0 127))"
    order = bigendian ? join(1:nbytes, " ") : join(nbytes:-1:1, " ")
    for l in 0:L
        ldir = mkpath(joinpath(dir, "Level_$l"))
        bl = boxes[l+1]
        offsets = Int[]
        mins = zeros(length(bl), nc); maxs = zeros(length(bl), nc)
        open(joinpath(ldir, "Cell_D_00000"), "w") do io
            for (b, (lo, hi)) in enumerate(bl)
                push!(offsets, position(io))
                write(io, "FAB ($real_desc,($nbytes, ($order)))$(_boxstr(lo, hi)) $nc\n")
                rng = ntuple(d -> (lo[d]+1):(hi[d]+1), N)
                for c in 1:nc
                    blk = T.(dense[l+1][c][rng...])
                    mins[b, c], maxs[b, c] = extrema(blk)
                    write(io, bigendian ? hton.(blk) : blk)
                end
            end
        end
        open(joinpath(ldir, "Cell_H"), "w") do io
            println(io, 1); println(io, 1); println(io, nc); println(io, 0)
            println(io, "(", length(bl), " 0")
            foreach(((lo, hi),) -> println(io, _boxstr(lo, hi)), bl)
            println(io, ")")
            println(io, length(bl))
            foreach(o -> println(io, "FabOnDisk: Cell_D_00000 ", o), offsets)
            println(io)
            for M in (mins, maxs)
                println(io, length(bl), ",", nc)
                for b in eachindex(bl)
                    println(io, join(M[b, :], ","), ",")
                end
                println(io)
            end
        end
    end
    return dir
end
