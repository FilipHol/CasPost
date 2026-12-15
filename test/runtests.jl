using CasPost
using CasPost: write_synthetic_plotfile, synthetic_value, synthetic_field
using Test

const TMP = mktempdir()
pf(name; kw...) = write_synthetic_plotfile(joinpath(TMP, name); kw...)

@testset "CasPost" begin

@testset "header" begin
    p = pf("basic")
    h = read_header(p)
    @test h.var_names == ["density", "x_velocity", "y_velocity"]
    @test grid_size(h) == (8, 6)
    @test h.time == 1.5e5
    @test h.step == 7
    @test h.coord_sys == 1
    @test h.finest_level == 0
    @test h.dx == (1.0, 1.0)
    @test domain_limits(h) == ((0.0, 8.0), (-3.0, 3.0))
    @test length(h.fabs) == 2
    @test size(h.fab_max) == (2, 3)
    @test h.fab_max[2, 1] == synthetic_value(1, 7, 5)
    xc, yc = cell_centers(h)
    @test xc[1] == 0.5 && yc[1] == -2.5
    @test list_variables(p) == h.var_names
    @test "magvel" in list_variables(p; derived = true)
end

@testset "reader round-trip" begin
    for (name, kw) in (("f64", ()), ("f32", (T = Float32,)), ("big", (bigendian = true,)))
        p = pf(name; kw...)
        d = load_variables(p, ["density", "x_velocity", "y_velocity"])
        for (c, v) in enumerate(["density", "x_velocity", "y_velocity"])
            expected = [synthetic_value(c, i, j) for i in 0:7, j in 0:5]
            @test d[v] ≈ expected rtol = (name == "f32" ? 1e-6 : 0)
        end
        # single-variable API keeps the old tuple
        data, xl, yl, t = load_variable_data(p, "y_velocity")
        @test size(data) == (8, 6) && xl == (0.0, 8.0) && yl == (-3.0, 3.0) && t == 1.5e5
        @test !any(isnan, data)
    end
end

@testset "derived variables" begin
    p = pf("derived"; vars = ["density", "x_velocity", "y_velocity", "zmom", "rho_He4", "rad"])
    d = load_variables(p, ["magvel", "z_velocity", "X(He4)", "T_rad", "kineng"])
    raw = load_variables(p, ["density", "x_velocity", "y_velocity", "zmom", "rho_He4", "rad"])
    vz = raw["zmom"] ./ raw["density"]
    @test d["z_velocity"] ≈ vz
    @test d["magvel"] ≈ sqrt.(raw["x_velocity"] .^ 2 .+ raw["y_velocity"] .^ 2 .+ vz .^ 2)
    @test d["X(He4)"] ≈ raw["rho_He4"] ./ raw["density"]
    @test d["T_rad"] ≈ (raw["rad"] ./ CasPost.A_RAD) .^ 0.25
    @test d["kineng"] ≈ 0.5 .* raw["density"] .* d["magvel"] .^ 2
    @test_throws ErrorException load_variables(p, ["nonexistent"])
end

@testset "validation" begin
    # unsupported dimension
    bad = pf("dim4")
    hl = readlines(joinpath(bad, "Header")); hl[3+length(read_header(bad).var_names)] = "4"
    write(joinpath(bad, "Header"), join(hl, "\n") * "\n")
    @test_throws ErrorException read_header(bad)
    # checkpoint instead of plotfile
    chk = pf("chk")
    hl = readlines(joinpath(chk, "Header")); hl[1] = "CheckPointVersion_1.0"
    write(joinpath(chk, "Header"), join(hl, "\n") * "\n")
    err = try read_header(chk); nothing catch e; e end
    @test err isa ErrorException && occursin("checkpoint", err.msg)
    # a declared level whose data is missing
    miss = pf("missing_level"; levels = [(2, [((2, 2), (5, 7))])])
    rm(joinpath(miss, "Level_1"); recursive = true)
    err = try read_header(miss); nothing catch e; e end
    @test err isa ErrorException && occursin("level = 0", err.msg)
    trunc = pf("trunc")
    f = joinpath(trunc, "Level_0", "Cell_D_00000")
    bytes = read(f)
    write(f, bytes[1:end-16])
    @test_throws ErrorException load_variable_data(trunc, "y_velocity")
end

@testset "every dimension and geometry" begin
    cases = [  # (name, ncell, prob_lo, prob_hi, coord_sys, analytic total volume)
        ("1d_cart", (16,),      (0.0,),        (4.0,),        0, 4.0),
        ("1d_cyl",  (16,),      (0.0,),        (2.0,),        1, π * 2.0^2),
        ("1d_sph",  (16,),      (0.5,),        (2.0,),        2, 4π / 3 * (2.0^3 - 0.5^3)),
        ("2d_cart", (8, 6),     (0.0, 0.0),    (2.0, 3.0),    0, 6.0),
        ("2d_cyl",  (8, 6),     (0.0, -1.0),   (2.0, 1.0),    1, π * 2.0^2 * 2.0),
        ("2d_sph",  (8, 12),    (0.5, 0.0),    (2.0, π),      2, 4π / 3 * (2.0^3 - 0.5^3)),
        ("2d_wedge",(8, 6),     (0.5, 0.0),    (2.0, π / 2),  2, 2π / 3 * (2.0^3 - 0.5^3)),
        ("3d_cart", (8, 6, 4),  (0.0, 0.0, 0.0), (1.0, 2.0, 3.0), 0, 6.0),
    ]
    for (name, n, lo, hi, cs, vol) in cases
        N = length(n)
        p = pf(name; ncell = n, prob_lo = lo, prob_hi = hi, coord_sys = cs,
               vars = ["density", "x_velocity", "Temp"])
        h = read_header(p)
        @test h isa PlotfileHeader{N}
        @test grid_size(h) == n && h.coord_sys == cs
        d = load_variables(p, ["density", "Temp", "magvel"])
        @test d["density"] == [synthetic_value(1, (Tuple(I) .- 1)...) for I in CartesianIndices(n)]
        @test d["Temp"] == [synthetic_value(3, (Tuple(I) .- 1)...) for I in CartesianIndices(n)]
        @test d["magvel"] ≈ abs.(load_variables(p, ["x_velocity"])["x_velocity"])
        @test sum(cell_volumes(h)) ≈ vol rtol = 1e-12
        out = load_variable_data(p, "density")
        @test length(out) == N + 2 && out[end] == h.time
        @test out[2] == (lo[1], hi[1])
    end
    # Float32 and big-endian in 3D
    for kw in ((T = Float32,), (bigendian = true,))
        p = pf("3d_" * string(first(keys(kw))); ncell = (6, 4, 5), prob_lo = (0, 0, 0),
               prob_hi = (1, 1, 1), coord_sys = 0, kw...)
        a = load_variables(p, ["y_velocity"])["y_velocity"]
        @test a ≈ [synthetic_value(3, (Tuple(I) .- 1)...) for I in CartesianIndices((6, 4, 5))] rtol = 1e-6
    end
    @test axis_names(read_header(pf("ax"; ncell = (8, 6), coord_sys = 2, prob_lo = (1.0, 0.0), prob_hi = (2.0, π)))) == ("r", "θ")
end

@testset "fast reading paths" begin
    # derived variables equal the 0.2 formulas bit for bit
    pv = pf("derived_bits"; ncell = (12, 10), prob_lo = (0.0, 0.0), prob_hi = (1.0, 1.0),
            vars = ["density", "x_velocity", "y_velocity", "z_velocity"],
            values = (c, i, j) -> c == 1 ? 1.0 + 0.37i + 0.11j : sin(0.3c * i + 0.7j) * 10.0^c)
    r = load_variables(pv, ["density", "x_velocity", "y_velocity", "z_velocity", "magvel", "kineng"])
    vs = [r["x_velocity"], r["y_velocity"], r["z_velocity"]]
    old_sumsq = reduce((a, b) -> a .+ b, (v .^ 2 for v in vs))
    @test r["magvel"] == sqrt.(old_sumsq)
    @test r["kineng"] == 0.5 .* r["density"] .* old_sumsq
    # uninitialised allocation: every cell of composites, regions and slices is written
    pa = pf("nonan"; ncell = (8, 6, 4), prob_lo = (0.0, 0.0, 0.0), prob_hi = (8.0, 6.0, 4.0), coord_sys = 0,
            split = 4, levels = [(2, [((2, 2, 2), (9, 7, 5))])])
    for kw in ((;), (level = 0,), (region = ((1.0, 6.5), nothing, (0.5, 3.0)),), (slice = (:y, 2.5),))
        a = load_variables(pa, ["density", "magvel"]; kw...)
        @test all(isfinite, a["density"]) && all(isfinite, a["magvel"])
    end
    # overlapping level-0 boxes are rejected (they would leave gaps elsewhere)
    po = pf("overlap"; ncell = (8, 6))
    ch = joinpath(po, "Level_0", "Cell_H")
    txt = read(ch, String)
    write(ch, replace(txt, "((4,0) (7,5) (0,0))" => "((3,0) (6,5) (0,0))"))
    err = try read_header(po); nothing catch e; e end
    @test err isa ErrorException && occursin("overlap", err.msg)
end

@testset "regions and slices" begin
    p = pf("3d_slices"; ncell = (8, 6, 10), prob_lo = (0.0, 0.0, 0.0), prob_hi = (8.0, 6.0, 10.0),
           coord_sys = 0, split = 4)
    full = load_variables(p, ["density"])["density"]
    # slices normal to every axis (z reads only the needed planes)
    @test load_variables(p, ["density"]; slice = (:z, 3.5))["density"] == full[:, :, 4]
    @test load_variables(p, ["density"]; slice = (:x, 6.2))["density"] == full[7, :, :]
    @test load_variables(p, ["density"]; slice = (2, 0.0))["density"] == full[:, 1, :]
    @test load_variables(p, ["density"]; slice = (:z, 10.0))["density"] == full[:, :, 10]   # upper edge
    # region: cells whose extent overlaps [lo, hi); an exact edge does not pull in the next cell
    r = load_variables(p, ["density"]; region = ((2.0, 5.0), nothing, (1.5, 4.0)))["density"]
    @test r == full[3:5, :, 2:4]
    d, xl, yl, zl, t = load_variable_data(p, "density"; region = ((2.0, 5.0), nothing, (1.5, 4.0)))
    @test xl == (2.0, 5.0) && yl == (0.0, 6.0) && zl == (1.0, 4.0)
    d2, xl2, yl2, t2 = load_variable_data(p, "density"; slice = (:y, 2.5))
    @test d2 == full[:, 3, :] && xl2 == (0.0, 8.0) && yl2 == (0.0, 10.0)
    @test_throws ArgumentError load_variables(p, ["density"]; slice = (:q, 1.0))
    # memory guard
    err = try load_variables(p, ["density"]; max_bytes = 100); nothing catch e; e end
    @test err isa ErrorException && occursin("region", err.msg)
end

@testset "AMR" begin
    f(c, x) = synthetic_field(c, x)
    inbox(h, l, ci) = any(fb -> all(ci .>= fb.lo) && all(ci .<= fb.hi), h.levels[l+1].fabs)
    # Value Castro stores in cell `ci` of level `l`: the field at the cell centre if the
    # cell is not refined, otherwise the exact-volume-weighted mean of its children.
    function stored(h, c, l, ci)
        dxl = h.levels[l+1].dx
        if l == h.finest_level || !inbox(h, l + 1, ci .* h.levels[l+1].ratio)
            return f(c, ntuple(d -> h.prob_lo[d] + (ci[d] + 0.5) * dxl[d], h.ndim))
        end
        r = h.levels[l+1].ratio
        dxf = h.levels[l+2].dx
        num = 0.0; den = 0.0
        for K in CartesianIndices(ntuple(d -> (ci[d]*r[d]):(ci[d]*r[d]+r[d]-1), h.ndim))
            k = Tuple(K)
            lo = ntuple(d -> h.prob_lo[d] + k[d] * dxf[d], h.ndim)
            hi = ntuple(d -> h.prob_lo[d] + (k[d] + 1) * dxf[d], h.ndim)
            V = CasPost._cell_volume(h.coord_sys, lo, hi)
            num += V * stored(h, c, l + 1, k); den += V
        end
        return num / den
    end
    # Independent expectation for a composite at `target`: each cell takes the stored
    # value of the finest level ≤ target whose boxes contain it.
    function expected(h, c, target)
        A = Array{Float64}(undef, grid_size(h; level = target)...)
        for I in CartesianIndices(A)
            i = Tuple(I) .- 1
            for l in target:-1:0
                ci = fld.(i, refinement_factor(h, l, target))
                if inbox(h, l, ci)
                    A[I] = stored(h, c, l, ci)
                    break
                end
            end
        end
        return A
    end
    cases = [
        # 2D r–z, ratio 2 then 4 (mixed), nested boxes
        ("amr_rz", (8, 6), (0.0, -3.0), (8.0, 3.0), 1,
         [(2, [((2, 2), (9, 7))]), (4, [((8, 8), (23, 19)), ((24, 12), (31, 27))])]),
        # 2D r–z with anisotropic ratio (2 in r, 4 in z)
        ("amr_aniso", (8, 6), (0.0, -3.0), (8.0, 3.0), 1, [((2, 4), [((4, 4), (11, 15))])]),
        # 1D spherical
        ("amr_1d", (16,), (0.0,), (1.0,), 2, [(2, [((4,), (15,))]), (2, [((10,), (19,))])]),
        # 2D spherical r–θ wedge
        ("amr_rth", (8, 8), (0.2, 0.0), (1.0, π / 2), 2, [(2, [((0, 4), (7, 11))])]),
        # 3D Cartesian
        ("amr_3d", (8, 8, 8), (0.0, 0.0, 0.0), (1.0, 1.0, 1.0), 0, [(2, [((4, 4, 4), (11, 11, 9))])]),
    ]
    for (name, n, lo, hi, cs, levels) in cases
        p = pf(name; ncell = n, prob_lo = lo, prob_hi = hi, coord_sys = cs, levels,
               vars = ["density", "x_velocity", "Temp"])
        h = read_header(p)
        L = h.finest_level
        @test L == length(levels)
        # composite at every level, default = finest
        @test load_variables(p, ["density"])["density"] ≈ expected(h, 1, L) rtol = 1e-14
        for t in 0:L
            @test load_variables(p, ["Temp"]; level = t)["Temp"] ≈ expected(h, 3, t) rtol = 1e-14
        end
        # derived variables on the composite
        dd = load_variables(p, ["magvel", "x_velocity"])
        @test dd["magvel"] ≈ abs.(dd["x_velocity"])
        # conservation: Castro-style averaged-down data integrate to the same total
        # from the leaf cells of all levels and from level 0 alone
        Mleaf = integrate(p, "density")
        @test Mleaf ≈ integrate(p, "density"; level = 0) rtol = 1e-12
        @test Mleaf ≈ sum(load_variables(p, ["density"]; level = 0)["density"] .* cell_volumes(h)) rtol = 1e-12
        # any variable: the leaf-cell integral equals the same integral over the finest composite
        Vf = cell_volumes(h; level = L)
        cf = load_variables(p, ["density", "Temp"])
        @test integrate(p, "Temp"; weight = :mass) ≈ sum(cf["density"] .* cf["Temp"] .* Vf) rtol = 1e-12
        @test Mleaf ≈ sum(cf["density"] .* Vf) rtol = 1e-12
        @test_throws ArgumentError integrate(p, "Temp")
        # leaf masks of all levels tile the domain exactly once (counted at the finest level)
        cover = zeros(Int, grid_size(h; level = L)...)
        for l in 0:L
            R = refinement_factor(h, l, L)
            m = leaf_mask(h, l)
            for I in CartesianIndices(cover)
                m[(fld.(Tuple(I) .- 1, R) .+ 1)...] && (cover[I] += 1)
            end
        end
        @test all(==(1), cover)
        # native patches
        ps = load_patches(p, ["density", "magvel"]; level = L)
        @test length(ps) == length(h.levels[end].fabs)
        @test all(q -> size(q.data["density"]) == q.hi .- q.lo .+ 1, ps)
    end
    # leaf-cell .dat export: each region of the domain exactly once, at its own level
    pl = pf("amr_leafdat"; ncell = (8, 6), prob_lo = (0.0, -3.0), prob_hi = (8.0, 3.0), coord_sys = 1,
            levels = [(2, [((2, 2), (9, 7))])])
    out = joinpath(TMP, "leaf.dat")
    export_to_dat(pl, out; variables = ["density"], leaf = true)
    L = readlines(out)
    @test L[1] == "# npoints = $(48 - 12 + 48)"                  # 48 coarse − 12 refined + 48 fine
    @test L[5] == "# r(cm) z(cm) level dr(cm) dz(cm) density"
    rowsL = [parse.(Float64, split(l)) for l in L if !startswith(l, "#")]
    hl = read_header(pl)
    Vsum = sum(r -> CasPost._cell_volume(1, (r[1] - r[4]/2, r[2] - r[5]/2), (r[1] + r[4]/2, r[2] + r[5]/2)), rowsL)
    @test Vsum ≈ sum(cell_volumes(hl)) rtol = 1e-12                # leaf cells tile the domain
    @test sum(r -> r[6] * CasPost._cell_volume(1, (r[1] - r[4]/2, r[2] - r[5]/2), (r[1] + r[4]/2, r[2] + r[5]/2)), rowsL) ≈
          integrate(pl, "density") rtol = 1e-9

    # regions on AMR data equal the matching part of the full composite
    p = pf("amr_region"; ncell = (8, 6), prob_lo = (0.0, -3.0), prob_hi = (8.0, 3.0), coord_sys = 1,
           levels = [(2, [((2, 2), (9, 7))])])
    full = load_variables(p, ["density"])["density"]
    @test load_variables(p, ["density"]; region = ((1.0, 6.0), (-1.0, 2.5)))["density"] == full[3:12, 5:11]
    @test load_variables(p, ["density"]; slice = (:z, 0.3))["density"] == full[:, 7]
    # deprecated allow_amr still reads level 0
    @test load_variables(p, ["density"]; allow_amr = true)["density"] == load_variables(p, ["density"]; level = 0)["density"]
    @test_throws ArgumentError load_variables(p, ["density"]; level = 3)
end

@testset "coarsen conserves integrals" begin
    nx, ny = 16, 12
    r = [(i - 0.5) for i in 1:nx]
    W = repeat(r, 1, ny)
    ρ = 1 .+ rand(nx, ny) .* 1e3
    v = randn(nx, ny)
    Wc = coarsen(W, 2, ones(nx, ny)) .* 4           # coarse cell volume
    ρc = coarsen(ρ, 2, W)
    vc = coarsen(v, 2, ρ .* W)
    @test sum(ρc .* Wc) ≈ sum(ρ .* W) rtol = 1e-12
    @test sum(ρc .* vc .* Wc) ≈ sum(ρ .* v .* W) rtol = 1e-12
    @test coarsen(ρ, 1, W) == ρ
    @test_throws ArgumentError coarsen(ρ, 5, W)
end

@testset "SIROCCO export" begin
    readrows(file) = [split(l) for l in eachline(file) if !isempty(l) && tryparse(Int, split(l)[1]) !== nothing]

    # ---------------------------------------------------------------- cylindrical
    vars = ["density", "Temp", "x_velocity", "y_velocity", "z_velocity", "rho_He4"]
    # X(He4) ≈ 0.9 for fine columns i < 6 (coarse i ≤ 2), ≈ 0.1 elsewhere; v_r = 3, v_z = 4, v_φ = 5
    vals(c, i, j) = c == 6 ? (i < 6 ? 0.9 : 0.1) * (2.0 + j) : c == 2 ? 50.0 : c >= 3 ? Float64(c) : 1.0 + j
    p = pf("sirocco"; vars, nx = 16, ny = 2048, prob_lo = (0.0, -1024.0),
           prob_hi = (16.0, 1024.0), values = vals)
    out = joinpath(TMP, "sirocco.txt")
    # default: crop to z ≥ 0, corners, 2 guard layers outside, no real cells masked
    s = export_to_sirocco(p, out; factor = 2, he4_cutoff = 0.5, verbose = false)
    @test s.geometry == :cylindrical && s.cells == (8, 512) && s.grid == (10, 514)
    rows = readrows(out)
    @test length(rows) == 10 * 514                               # complete grid, guards included
    @test all(length(r) == 10 for r in rows)
    P = [(parse(Int, r[1]), parse(Int, r[2]), parse(Int, r[3]), parse.(Float64, r[4:10])...) for r in rows]
    @test [t[1] for t in P] == repeat(0:9, inner = 514)          # i-outer, j-inner
    @test [t[2] for t in P[1:514]] == collect(0:513)
    @test P[1][4] == 0.0 && P[1][5] == 0.0                       # first corner at r = 0, z = 0
    @test all(t -> t[4] ≈ 2.0 * t[1] && t[5] ≈ 2.0 * t[2], P)    # corners continue past the domain
    real = filter(t -> t[1] < 8 && t[2] < 512, P)
    guard = filter(t -> t[1] >= 8 || t[2] >= 512, P)
    @test all(t -> t[3] == -1 && t[9] == 0.0, guard)
    @test all(t -> t[3] == 0, filter(t -> t[1] >= 3, real))       # mid-plane row kept
    @test all(t -> t[3] == -1, filter(t -> t[1] <= 2, real))      # ejecta columns (fine i < 6)
    @test s.n_ejecta == 3 * 512 && s.n_active == 5 * 512
    @test all(t -> (t[6], t[7], t[8]) == (3.0, 5.0, 4.0), P)    # (v_x, v_y, v_z) = (v_r, v_φ, v_z)
    # mass conservation of the written densities (upper half)
    h = read_header(p)
    ρf = load_variables(p, ["density"])["density"]
    Vf = cell_volumes(h)
    ρw = zeros(8, 512)
    foreach(t -> ρw[t[1]+1, t[2]+1] = t[3] == 0 || t[1] == 2 ? t[9] : 0.0, real)
    s2 = export_to_sirocco(p, out; factor = 2, verbose = false)   # no ejecta cut: every real cell has rho
    @test s2.n_active == 8 * 512 && s2.n_masked == 0               # axis column and mid-plane row in the wind
    ρw2 = zeros(8, 512)
    foreach(t -> t[1] < 8 && t[2] < 512 && (ρw2[t[1]+1, t[2]+1] = t[9]), [(parse(Int, r[1]), parse(Int, r[2]), parse(Int, r[3]), parse.(Float64, r[4:10])...) for r in readrows(out)])
    Vc = CasPost.coarsen(Vf, 2, ones(size(Vf))) .* 4
    @test sum(ρw2 .* Vc[:, 513:end]) ≈ sum(ρf[:, 1025:end] .* Vf[:, 1025:end]) rtol = 1e-4   # 4-digit output
    # :mask keeps the lower half as excluded cells; velocities can be cell-centred
    sm = export_to_sirocco(p, out; factor = 2, symmetry = :mask, velocity_at = :center, verbose = false)
    @test sm.cells == (8, 1024) && sm.n_masked == 8 * 512
    @test all(length(r) == 10 for r in readrows(out))            # j ≥ 1000 stays separate
    @test_throws ArgumentError export_to_sirocco(p, out; factor = 3, verbose = false)
    st = export_to_sirocco(p, out; factor = 3, trim = true, verbose = false)
    @test st.cells[1] == 5 && st.r_max == 15.0

    # corner velocities: a linear v_r(r) is reproduced exactly at interior corners
    lin(c, i, j) = c == 3 ? (i + 0.5) : c == 1 ? 1.0 : 2.0
    pl = pf("sirocco_lin"; vars = ["density", "Temp", "x_velocity"], nx = 8, ny = 4,
            prob_lo = (0.0, 0.0), prob_hi = (8.0, 4.0), values = lin, coord_sys = 0)
    @test_throws ErrorException export_to_sirocco(pl, out; verbose = false)   # Cartesian: not a SIROCCO geometry
    pl = pf("sirocco_lin_rz"; vars = ["density", "Temp", "x_velocity"], nx = 8, ny = 4,
            prob_lo = (0.0, 0.0), prob_hi = (8.0, 4.0), values = lin, coord_sys = 1)
    export_to_sirocco(pl, out; factor = 1, symmetry = :none, verbose = false)
    Q = [(parse(Int, r[1]), parse(Float64, r[6])) for r in readrows(out)]
    # interior corner r_i: mean of cells centred at r_i ± 1/2 weighted by r–z volume ∝ r
    @test all(isapprox(v, ((i - 0.5)^2 + (i + 0.5)^2) / 2i; rtol = 1e-3) for (i, v) in Q if 1 <= i <= 7)
    @test all(isapprox(v, 0.5; rtol = 1e-3) for (i, v) in Q if i == 0)   # axis corner: first cell only

    # ------------------------------------------------------------------- polar
    # 2D spherical r–θ, θ ∈ [0, π]; v_r = 1, v_θ = 0, v_φ = 0
    pv(c, i, j) = c == 3 ? 1.0 : c == 1 ? 2.0 : c == 2 ? 300.0 : 0.0
    pp = pf("sirocco_polar"; vars = ["density", "Temp", "x_velocity", "y_velocity", "z_velocity"],
            ncell = (8, 16), prob_lo = (0.5, 0.0), prob_hi = (2.5, π), coord_sys = 2, values = pv)
    sp = export_to_sirocco(pp, out; factor = 1, verbose = false)
    @test sp.geometry == :polar && sp.cells == (8, 8) && sp.grid == (10, 10)   # θ ≤ 90° kept
    R = [(parse(Int, r[1]), parse(Int, r[2]), parse(Int, r[3]), parse.(Float64, r[4:10])...) for r in readrows(out)]
    @test all(length(r) == 10 for r in readrows(out))
    @test R[1][4] ≈ 0.5 && R[1][5] == 0.0                        # r_lo, θ = 0 (degrees)
    @test maximum(t[5] for t in R if t[2] < 8) ≈ 78.75            # last real corner below 90°
    @test any(t -> t[2] == 8 && t[5] ≈ 90.0, R)                    # first guard corner at 90°
    # radial unit velocity projected at the corner angle: (sin θ, 0, cos θ)
    @test all(t -> isapprox(t[6], sind(t[5]); atol = 1e-3) && isapprox(t[8], cosd(t[5]); atol = 1e-3), R)
    @test all(t -> t[3] == 0, filter(t -> t[1] < 8 && t[2] < 8, R))

    # --------------------------------------------------------------- spherical
    ps = pf("sirocco_sph"; vars = ["density", "Temp", "x_velocity"], ncell = (16,),
            prob_lo = (0.0,), prob_hi = (16.0,), coord_sys = 2, values = (c, i) -> c == 3 ? 7.0 : 1.0 + i)
    ss = export_to_sirocco(ps, out; factor = 2, verbose = false)
    S = readrows(out)
    @test ss.geometry == :spherical && ss.first_cell_is_guard     # r_lo = 0: first real cell is the guard
    @test all(length(r) == 6 for r in S) && length(S) == 8 + 2
    r = [parse(Float64, x[3]) for x in S]
    @test issorted(r; lt = <=) && r[1] == 0.0 && r[end] == 18.0
    @test [parse(Int, x[2]) for x in S] == vcat(-1, zeros(Int, 7), -1, -1)
    @test all(parse(Float64, x[4]) == 7.0 for x in S)              # constant v_r at every edge
    ps2 = pf("sirocco_sph2"; vars = ["density", "Temp", "x_velocity"], ncell = (16,),
             prob_lo = (4.0,), prob_hi = (20.0,), coord_sys = 2)
    ss2 = export_to_sirocco(ps2, out; factor = 2, verbose = false)
    @test !ss2.first_cell_is_guard && ss2.grid == (11,)           # guard prepended below r_lo
    @test parse(Float64, readrows(out)[1][3]) == 2.0
end

@testset "ASCII export" begin
    p = pf("dat")
    out = joinpath(TMP, "out.dat")
    export_to_dat(p, out; variables = ["density", "magvel", "missing"])
    lines = readlines(out)
    @test lines[1] == "# npoints = 48"
    @test lines[5] == "# r(cm) z(cm) density magvel missing"
    first_row = parse.(Float64, split(lines[6]))
    @test first_row[1:3] == [0.5, -2.5, synthetic_value(1, 0, 0)]
    @test isnan(first_row[5])
    @test count(l -> !startswith(l, "#"), lines) == 48
end

@testset "labels" begin
    @test CasPost.get_fancy_label("rho_He4") == "ρ_He4 (g cm⁻³)"
    @test CasPost.get_fancy_label("y_velocity"; coord_sys = 1) == "v_z (cm s⁻¹)"
    @test CasPost.get_fancy_label("z_velocity"; coord_sys = 1) == "v_φ (cm s⁻¹)"
    @test CasPost.get_fancy_label("X(He4)") == "X_He4"
    @test CasPost._insert_scale("ρ(He4) (g cm⁻³)", -5) == "ρ(He4) (×10⁻⁵ g cm⁻³)"
    @test CasPost._insert_scale("M", 3) == "M (×10³)"
    @test CasPost._fmt(4.0, 0) == "4"
end

@testset "plot preparation (no Makie)" begin
    # automatic level: coarsest level with ≥ npixels cells along the plotted axes
    pa = pf("autolevel"; ncell = (16, 8), prob_lo = (0.0, 0.0), prob_hi = (2.0, 1.0), coord_sys = 1,
            levels = [(2, [((0, 0), (31, 15))]), (2, [((0, 0), (63, 31))])])
    ha = read_header(pa)
    @test auto_level(ha, 10) == 0 && auto_level(ha, 30) == 1 && auto_level(ha, 60) == 2 && auto_level(ha, 1000) == 2
    @test auto_level(ha, 15; axes = [2]) == 1 && auto_level(ha, 20; axes = [2]) == 2   # 8 / 16 / 32 cells along z
    # pixelizer: a full half-disc r ∈ [0.5, 2], θ ∈ [0, π] with value = θ-cell index
    nr, nθ = 4, 8
    A = [Float64(j) for i in 1:nr, j in 1:nθ]
    re = range(0.5, 2.0; length = nr + 1); te = range(0.0, π; length = nθ + 1)
    Re, ze, img = pixelize_rtheta(A, re, te; npixels = 200)
    @test abs(Re[1]) < 1e-12
    @test Re[end] ≥ 2.0 && ze[1] ≈ -2.0 && ze[end] ≥ 2.0
    pix(R, z) = img[searchsortedlast(Re, R), searchsortedlast(ze, z)]
    @test isnan(pix(0.1, 0.1))                        # inside r_lo
    @test isnan(pix(1.9, 1.9))                        # outside r_hi
    @test pix(1.0, 1.0) == 2.0                         # θ = 45° → second of 8 cells (22.5° each)
    @test pix(1.2, -0.05) == 5.0                       # just below the equator
    Re2, ze2, img2 = pixelize_rtheta(A, re, te; npixels = 100, z_min = 0.0)
    @test ze2[1] == 0.0 && all(isnan(v) || v <= 4 for v in img2)
    # outlines: r–z rectangles, r–θ arcs, 3D slices crossing boxes only, 1D edges
    pr = pf("outl_rz"; ncell = (8, 6), prob_lo = (0.0, -3.0), prob_hi = (8.0, 3.0), coord_sys = 1,
            levels = [(2, [((2, 2), (9, 7))])])
    ol = grid_outlines(read_header(pr), 1)
    @test length(ol) == 1 && ol[1][1] == (1.0, -2.0) && ol[1][3] == (5.0, 1.0)
    pt = pf("outl_rth"; ncell = (8, 8), prob_lo = (0.5, 0.0), prob_hi = (2.5, π), coord_sys = 2,
            levels = [(2, [((0, 0), (7, 7))])])
    om = grid_outlines(read_header(pt), 1; mode = :meridional)
    @test length(om[1]) == 67 && om[1][1] == (0.0, 0.5)   # arc from the pole at r = 0.5
    @test grid_outlines(read_header(pt), 1)[1][3] == (1.5, 90.0)
    p3 = pf("outl_3d"; ncell = (8, 8, 8), prob_lo = (0, 0, 0), prob_hi = (8, 8, 8), coord_sys = 0,
            levels = [(2, [((0, 0, 0), (7, 7, 5))])])
    h3 = read_header(p3)
    @test length(grid_outlines(h3, 1; slice = (:z, 1.0))) == 1
    @test isempty(grid_outlines(h3, 1; slice = (:z, 6.0)))
    p1 = pf("outl_1d"; ncell = (16,), prob_lo = (0.0,), prob_hi = (16.0,), coord_sys = 2,
            levels = [(2, [((4,), (11,))])])
    @test [o[1][1] for o in grid_outlines(read_header(p1), 1)] == [2.0, 6.0]
end

@testset "plotting without CairoMakie" begin
    # Fresh process: CasPost alone must not load Makie, and plotting must say what to load.
    code = """
        using CasPost
        print(isdefined(Main, :CairoMakie) || Base.get_extension(CasPost, :CasPostMakieExt) !== nothing, "|")
        try
            process_frame("x", "x", ".", "density"; cmap = :jet)
        catch e
            showerror(stdout, e)
        end
        print("|", Base.get_extension(CasPost, :CasPostHDF5Ext) !== nothing, "|")
        try
            export_to_sedona("x", "x.h5"; time_offset = 0)
        catch e
            showerror(stdout, e)
        end
        """
    out = read(`$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no -e $code`, String)
    @test startswith(out, "false|")
    @test occursin("needs CairoMakie", out)
    @test occursin("|false|", out) && occursin("needs HDF5.jl", out)
end

using CairoMakie

@testset "plotting" begin
    @test Base.get_extension(CasPost, :CasPostMakieExt) !== nothing
    p = pf("plot")
    out = mkpath(joinpath(TMP, "png"))
    figs = plot_frames(p, out, [(var = "density", scale_func = log10),
                                (var = "x_velocity", mirror_r = true, filename = "m")])
    @test all(!isnothing, figs)
    @test isfile(joinpath(out, "density_day0002_plot.png"))
    @test isfile(joinpath(out, "x_velocity_day0002_m.png"))
    @test_throws ArgumentError process_frame(p, "x", out, "density"; strict = true, coord_unit = "ly")
    # a line through a 2D file
    @test !isnothing(process_frame(p, "line", out, "density"; strict = true, slice = (:z, 0.0), scale_func = log10))
    @test isfile(joinpath(out, "density_day0002_line_z0.png"))

    # time tags in file names: sortable, the time once, digits as in the label, sign
    tt(t, unit, d; off = 0.0) = Base.get_extension(CasPost, :CasPostMakieExt)._time_text((time = t,), off, unit, d)
    @test tt(1234.4, "s", 0) == ("1234 s", "sec0000001234")
    @test tt(1.3e-4, "s", 5) == ("0.00013 s", "sec0000000000.00013")
    @test tt(1234.5678, "s", 2) == ("1234.57 s", "sec0000001234.57")
    @test tt(3.197926e6, "d", 0) == ("37 d", "day0037")
    @test tt(0.25 * 86400, "d", 2) == ("0.25 d", "day0000.25")
    @test tt(-5.0, "s", 0)[2] == "sec-0000000005"
    @test tt(-1e-9, "s", 0)[2] == "sec0000000000"                    # rounds to zero: no sign
    @test tt(0.0, "d", 0; off = -2.0)[2] == "day-0002"
    @test tt(1.5 * 365.25 * 86400, "yr", 1)[2] == "yr00000001.5"
    @test tt(3.0 * 365.25 * 86400, "yr", 0)[2] == "yr00000003"
    tags = [tt(t, "s", 5)[2] for t in (1e-5, 1.3e-4, 0.02, 1.0, 37.5, 1e6)]
    @test issorted(tags) && allunique(tags)
    process_frame(p, "short", out, "density"; strict = true, time_unit = "s", time_digits = 3)
    @test isfile(joinpath(out, "density_sec0000150000.000_short.png"))

    # every kind of label: species density, mass fraction (derived), momentum, radiation group
    pl = pf("labels"; vars = ["density", "rho_Ni56", "xmom", "rad1"])
    for v in ("rho_Ni56", "X(Ni56)", "xmom", "rad1")
        @test process_frame(pl, "lab", out, v; strict = true, format = [:png, :pgf]) !== nothing
    end

    # every other geometry, AMR with grid outlines
    p1 = pf("plot_1d"; ncell = (16,), prob_lo = (0.0,), prob_hi = (1.0,), coord_sys = 2,
            levels = [(2, [((4,), (11,))])])
    @test !isnothing(process_frame(p1, "p1", out, "density"; strict = true, show_grids = true, scale_func = log10))
    prt = pf("plot_rth"; ncell = (16, 16), prob_lo = (0.5, 0.0), prob_hi = (2.0, π), coord_sys = 2,
             levels = [(2, [((0, 8), (15, 23))])])
    @test !isnothing(process_frame(prt, "rth", out, "density"; strict = true, show_grids = true, mirror_r = true))
    @test !isnothing(process_frame(prt, "rthn", out, "density"; strict = true, native = true))
    @test !isnothing(process_frame(prt, "rthz", out, "density"; strict = true, crop_z_zero = false))
    p3 = pf("plot_3d"; ncell = (8, 8, 8), prob_lo = (0, 0, 0), prob_hi = (1, 1, 1), coord_sys = 0,
            levels = [(2, [((4, 4, 4), (11, 11, 11))])])
    @test_throws ArgumentError process_frame(p3, "p3", out, "density"; strict = true)
    figs3 = plot_frames(p3, out, [(var = "density",), (var = "x_velocity", slice = (:x, 0.5))];
                        slice = (:z, 0.5), show_grids = true)
    @test all(!isnothing, figs3)
    # plot_series: same files, byte for byte, as plot_frames per plotfile; bad plotfiles are skipped
    sa = pf("series_a"; nx = 8, ny = 6); sb = pf("series_b"; nx = 8, ny = 6, time = 3.0e5)
    specs = [(var = "density", scale_func = log10), (var = "x_velocity", cmap = :jet)]
    o1 = mkpath(joinpath(TMP, "series1")); o2 = mkpath(joinpath(TMP, "series2"))
    w = plot_series([sa, sb], o1, specs; time_unit = "d")
    @test w == [[true, true], [true, true]]
    foreach(p -> plot_frames(p, o2, specs; time_unit = "d"), [sa, sb])
    @test sort(readdir(o1)) == sort(readdir(o2)) && length(readdir(o1)) == 4
    @test all(read(joinpath(o1, f)) == read(joinpath(o2, f)) for f in readdir(o1))
    w2 = plot_series([sa, joinpath(TMP, "no_such_plotfile"), sb], o1, specs)
    @test w2 == [[true, true], [false, false], [true, true]]
    @test_throws ErrorException plot_series([joinpath(TMP, "no_such_plotfile")], o1, specs; strict = true)
    # parallel drawing (when Julia has threads) gives byte-identical files to sequential drawing,
    # also when two panels use the same variable (each must get its own copy)
    dup = [(var = "density", scale_func = log10, filename = "log"), (var = "density", filename = "lin"),
           (var = "x_velocity",), (var = "y_velocity", mirror_r = true)]
    o3 = mkpath(joinpath(TMP, "par_seq")); o4 = mkpath(joinpath(TMP, "par_par"))
    plot_frames(sa, o3, dup; parallel = false, strict = true)
    figs = plot_frames(sa, o4, dup; parallel = true, strict = true)
    @test all(!isnothing, figs) && length(figs) == 4
    @test sort(readdir(o3)) == sort(readdir(o4)) && length(readdir(o3)) == 4
    @test all(read(joinpath(o3, f)) == read(joinpath(o4, f)) for f in readdir(o3))
    @info "parallel drawing test ran with $(Threads.nthreads()) thread(s)"

    # plot_series reuses each panel's figure: with other data, times, automatic colour
    # ranges and a raw image, the files equal fresh figures, sequentially and on threads
    vars4 = ["density", "x_velocity", "y_velocity", "Temp"]
    ser = [pf("reuse_$k"; nx = 8, ny = 6, vars = vars4, time = 1.0e5 * k,
              values = (c, i, j) -> (2.0 + sin(i + 0.7k * c) + 0.3j) * 10.0^(-c)) for k in 1:4]
    specs2 = [(var = "density", scale_func = log10, cmin = 1e-3, cmax = 10.0), (var = "Temp", scale_func = log10),
              (var = "x_velocity", cmap = :jet, raw_image = true), (var = "y_velocity", mirror_r = true)]
    o5, o6, o7 = (mkpath(joinpath(TMP, d)) for d in ("reuse_seq", "reuse_par", "reuse_fresh"))
    @test plot_series(ser, o5, specs2; parallel = false, strict = true) == fill(fill(true, 4), 4)
    @test plot_series(ser, o6, specs2; parallel = true, strict = true) == fill(fill(true, 4), 4)
    foreach(p -> plot_frames(p, o7, specs2; parallel = false, strict = true), ser)
    @test length(readdir(o7)) == 16 && sort(readdir(o5)) == sort(readdir(o6)) == sort(readdir(o7))
    @test all(read(joinpath(o5, f)) == read(joinpath(o7, f)) == read(joinpath(o6, f)) for f in readdir(o7))

    # the PNG writer stores exactly the rendered pixels, with the colour metadata of PNGFiles
    ext = Base.get_extension(CasPost, :CasPostMakieExt)
    fig = process_frame(sa, "pngcheck", out, "density"; strict = true, scale_func = log10)
    img = CairoMakie.Makie.colorbuffer(fig)
    png = joinpath(out, "density_day0002_pngcheck.png")
    loaded_png = CairoMakie.FileIO.load(png)
    @test loaded_png == eltype(loaded_png).(img)
    bytes = read(png)
    @test all(occursin(c, String(copy(bytes))) for c in ("IHDR", "sRGB", "gAMA", "cHRM", "pHYs", "IDAT", "IEND"))
    @test bytes[26] == 0x02                                   # RGB: every pixel is opaque
    px = UInt32[0x80ff0000 0x00000000; 0xff00ff00 0xff0000ff] # non-opaque pixels -> RGBA
    io = IOBuffer(); CasPost._write_png(io, px); b2 = take!(io)
    @test b2[26] == 0x06 && b2[1:8] == UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]

    # heatmaps far from zero relative to the cell size stay on CairoMakie's bitmap path
    po = pf("offset"; nx = 2048, ny = 8, prob_lo = (0.9e10, 0.0), prob_hi = (1.0e10, 1.0e7), coord_sys = 0,
            vars = ["density"])
    xe = collect(range(0.9, 1.0; length = 2049))
    @test ext._heatmap_grid(xe, [0.0, 1.0])[3] == (0.9, 0.0)
    @test ext._heatmap_grid([0.0, 0.5, 1.0], [0.0, 1.0]) == ([0.0, 0.5, 1.0], [0.0, 1.0], nothing)
    fo = process_frame(po, "offset", out, "density"; strict = true)
    hmo = only(filter(p -> p isa Heatmap, fo.content[1].scene.plots))
    @test hmo.attributes[:grid_x][] isa AbstractRange
    # the shifted, translated bitmap is placed exactly like the same bitmap drawn near zero
    xs_o = collect(range(0.9, 1.0; length = 2049)); ys_o = collect(range(0.0, 1.0; length = 9))
    vo = Float32[sin(5i) + j for i in 1:2048, j in 1:8]
    function draw_o(x, lims)
        f = Figure(size = (600, 400)); a = Axis(f[1, 1]); hidedecorations!(a)
        xg, yg, sh = ext._heatmap_grid(x, ys_o)
        hh = heatmap!(a, xg, yg, vo); isnothing(sh) || translate!(hh, sh[1], sh[2], 0)
        limits!(a, lims..., 0.0, 1.0)
        CairoMakie.Makie.colorbuffer(f)
    end
    ia = draw_o(xs_o, (0.9, 1.0)); ib = draw_o(xs_o .- 0.9, (0.0, 0.1))
    @test count(ia .!= ib) < 0.001 * length(ia)

    # a constant field on a log axis (used to fail); native r–θ plots get a square axis
    pc = pf("const1d"; ncell = (16,), prob_lo = (1.0,), prob_hi = (2.0,), coord_sys = 2,
            vars = ["density"], values = (c, i) -> 1.0)
    @test !isnothing(process_frame(pc, "c1", out, "density"; strict = true, scale_func = log10))
    fn = process_frame(prt, "rthn2", out, "density"; strict = true, native = true)
    @test maximum(size(CairoMakie.Makie.colorbuffer(fn))) < 3000
    @test isfile(joinpath(out, "density_day0002_plot_3d_z0.5.png")) && isfile(joinpath(out, "x_velocity_day0002_plot_3d_x0.5.png"))
end

@testset "output formats" begin
    FileIO = CairoMakie.FileIO
    p = pf("fmt"; nx = 16, ny = 32, prob_lo = (0.0, -16.0), prob_hi = (16.0, 16.0))
    o_all, o_png = mkpath(joinpath(TMP, "fmt_all")), mkpath(joinpath(TMP, "fmt_png"))
    process_frame(p, "f", o_all, "density"; strict = true, scale_func = log10,
                  format = [:png, :pdf, :svg, :eps, :jpeg, :tif, :pgf])
    process_frame(p, "f", o_png, "density"; strict = true, scale_func = log10)
    base = joinpath(o_all, "density_day0002_f")
    head(ext, n) = read(base * ext, n)
    # several formats at once: the PNG equals a PNG-only call
    @test read(base * ".png") == read(joinpath(o_png, "density_day0002_f.png"))
    @test String(head(".pdf", 5)) == "%PDF-"
    @test String(head(".eps", 10)) == "%!PS-Adobe"
    @test occursin("<svg", String(head(".svg", 400)))
    @test head(".jpg", 3) == UInt8[0xff, 0xd8, 0xff]
    @test String(head(".tiff", 4)) in ("II*\0", "MM\0*")
    sz = size(FileIO.load(base * ".png"))
    @test size(FileIO.load(base * ".jpg")) == sz && size(FileIO.load(base * ".tiff")) == sz
    tex = read(base * ".tex", String)
    @test all(occursin(s, tex) for s in ("\\begin{tikzpicture}", "\\begin{axis}", "\\addplot graphics",
                                         "density_day0002_f_CELLS.png", "colormap = {caspost}", "point meta min",
                                         "axis equal image", "\\end{tikzpicture}"))
    @test isfile(base * "_CELLS.png")
    @test_throws ArgumentError process_frame(p, "f", o_all, "density"; strict = true, format = :bmp)
    @test_throws ArgumentError process_frame(p, "f", o_all, "density"; strict = true, raw_image = true, format = :pgf)
    @test_throws ArgumentError process_frame(p, "f", o_all, "density"; strict = true, raw_image = :cells, format = :pdf)
    # pgf alone builds no Makie figure; line plots get a pgfplots table
    @test process_frame(p, "g", o_all, "density"; strict = true, format = :pgf) == joinpath(o_all, "density_day0002_g.tex")
    process_frame(p, "line", o_all, "density"; strict = true, slice = (:z, 0.0), scale_func = log10, format = [:pgf, :pdf])
    ltex = read(joinpath(o_all, "density_day0002_line_z0.tex"), String)
    @test occursin("\\addplot", ltex) && occursin("table", ltex)
    @test isfile(joinpath(o_all, "density_day0002_line_z0.pdf"))
    # a 2048-cell heatmap far from zero stays one embedded image in vector output, not polygons
    po = pf("offset_pdf"; nx = 2048, ny = 8, prob_lo = (0.9e10, 0.0), prob_hi = (1.0e10, 1.0e7), coord_sys = 0,
            vars = ["density"])
    process_frame(po, "o", o_all, "density"; strict = true, format = :pdf)
    pdf = read(joinpath(o_all, "density_day0002_o.pdf"))
    @test 1 <= length(findall(b"/Subtype /Image", pdf)) <= 2
    @test length(pdf) < 300_000
end

@testset "cell-exact images" begin
    FileIO = CairoMakie.FileIO
    p = pf("cells"; nx = 16, ny = 32, prob_lo = (0.0, -16.0), prob_hi = (16.0, 16.0),
           values = (c, i, j) -> exp(-0.05c) * (1.0 + i + 0.5j) * 10.0^(-c))
    o = mkpath(joinpath(TMP, "cells"))
    f = process_frame(p, "c", o, "density"; strict = true, raw_image = :cells, cell_px = 3, crop_z_zero = false,
                      format = [:png, :tiff])
    @test f == joinpath(o, "density_day0002_c_CELLS.png")
    @test size(FileIO.load(f)) == (32 * 3, 16 * 3)                      # rows = z, columns = r
    @test size(FileIO.load(joinpath(o, "density_day0002_c_CELLS.tiff"))) == (96, 48)
    fm = process_frame(p, "m", o, "density"; strict = true, raw_image = :cells, mirror_r = true, crop_z_zero = true)
    @test size(FileIO.load(fm)) == (16, 32)                             # upper half, both sides of the axis
    # colours equal a Makie heatmap rendered at one pixel per cell
    d = load_variables(p, ["density"])["density"]
    img = cell_image(d; cmap = :jet, scale_func = log10)
    @test size(img) == (32, 16)
    v = Float32.(log10.(d)); lo, hi = extrema(v)
    fig = Figure(size = size(d), figure_padding = 0)
    ax = Axis(fig[1, 1]); hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, 0:size(d, 1), 0:size(d, 2), v; colormap = :jet, colorrange = (lo, hi))
    limits!(ax, 0, size(d, 1), 0, size(d, 2))
    cb = CairoMakie.Makie.colorbuffer(fig; px_per_unit = 1)
    argb(c) = reinterpret(UInt32, convert(CairoMakie.Makie.ARGB32, c))
    @test argb.(cb) == argb.(img)
    # NaN cells: nan_color, transparent gives alpha 0; the top row is the largest z
    t = cell_image([1.0 NaN; 2.0 3.0]; nan_color = :transparent)
    @test t[1, 1].alpha == 0 && all(c -> c.alpha == 1, t[[2, 3, 4]])
    @test cell_image([1.0 2.0; 3.0 4.0]; cell_px = 2) |> size == (4, 4)
end

@testset "movies" begin
    ffprobe = CairoMakie.Makie.FFMPEG_jll.ffprobe()
    frames(f) = parse(Int, strip(read(`$ffprobe -v error -count_frames -select_streams v:0 -show_entries stream=nb_read_frames -of csv=p=0 $f`, String)))
    ser = [pf("movie_$k"; nx = 9, ny = 16, prob_lo = (0.0, -8.0), prob_hi = (9.0, 8.0), time = 86400.0 * k,
              vars = ["density", "Temp"], values = (c, i, j) -> (1 + k) * (1.0 + i + 0.5j) * 10.0^(-c)) for k in 1:3]
    specs = [(var = "density", scale_func = log10), (var = "Temp",)]
    os, op = mkpath(joinpath(TMP, "movie_seq")), mkpath(joinpath(TMP, "movie_par"))
    plot_series(ser, os, specs; movie = :mp4, fps = 4, strict = true, parallel = false)
    plot_series(ser, op, specs; movie = :mp4, fps = 4, strict = true, parallel = true)
    mp4 = joinpath(os, "density_movie_1-movie_3.mp4")
    @test isfile(mp4) && frames(mp4) == 3 && frames(joinpath(os, "Temp_movie_1-movie_3.mp4")) == 3
    @test read(mp4) == read(joinpath(op, "density_movie_1-movie_3.mp4"))
    @test count(endswith(".png"), readdir(os)) == 6                     # frames are still written
    og = mkpath(joinpath(TMP, "movie_gif"))
    plot_series(ser, og, specs[1:1]; movie = :gif, raw_image = :cells, strict = true)
    gif = joinpath(og, "density_movie_1-movie_3.gif")
    @test String(read(gif, 6)) == "GIF89a" && frames(gif) == 3
    @test_throws ArgumentError plot_series(ser, og, specs; movie = :avi)
end

using HDF5

@testset "SEDONA export" begin
    t0, off = 1.0e5, 1.0e5
    t = t0 + off
    ρf(x) = 1.0 + 0.1 * sum(abs, x) + 0.01 * x[1]^2
    # density, Temp, velocities (homologous at t), species ρ_i = X_i ρ, rad
    function field(N, nv)
        (c, x) -> begin
            ρ = ρf(x)
            c == 1 ? ρ : c == 2 ? 1e4 + x[1] : c <= 2 + nv ? x[c-2] / t :
            (0.5ρ, 0.3ρ, 0.05ρ, 0.15ρ, 1e-3)[c-2-nv]
        end
    end
    sp = ["rho_He4", "rho_Ni56", "rho_n", "rho_p", "rad"]
    vel = ["x_velocity", "y_velocity", "z_velocity"]
    cases = (("cyl", 2, 1, (0.0, 0.0), (16.0, 8.0), (16, 8)),            # z ≥ 0: mirrored
             ("cylfull", 2, 1, (0.0, -8.0), (16.0, 8.0), (16, 16)),
             ("sph", 1, 2, (0.0,), (32.0,), (32,)),
             ("cart", 3, 0, (-4.0, -4.0, -4.0), (4.0, 4.0, 4.0), (8, 8, 8)))
    for (name, N, cs, lo, hi, n) in cases
        p = pf("sed_$name"; vars = ["density", "Temp", vel[1:N]..., sp...], ncell = n, prob_lo = lo, prob_hi = hi,
               coord_sys = cs, time = t0, field = field(N, N))
        h = read_header(p)
        src_mass = sum(load_variables(h, ["density"])["density"] .* cell_volumes(h))
        for factor in (1, 2)
            out = joinpath(TMP, "sed_$(name)_$factor.h5")
            r = export_to_sedona(p, out; time_offset = off, factor, verbose = false)
            @test r.species == ["H1", "He4", "Fe56", "Co56", "Ni56"]       # Co56, Fe56 added for the decay chain
            @test r.time == t && r.mirrored == (name == "cyl")
            @test r.homology_p90 < (factor == 1 ? 1e-12 : 0.05)
            factor == 1 && @test isapprox(r.homologous_age, t; rtol = 1e-10)
            @test r.mass ≈ src_mass * (r.mirrored ? 2 : 1) rtol = 1e-12
            @test r.max_neutron_fraction ≈ 0.05 rtol = 1e-12
            h5open(out) do f
                grid = N == 1 ? ["v", "r_min", "r_out"] : N == 2 ? ["vx", "vz", "dr", "rmin"] : ["vx", "vy", "vz", "dr", "rmin"]
                @test Set(keys(f)) == Set(["time", "Z", "A", "rho", "temp", "erad", "comp", grid...])
                nc = n .÷ factor
                r.mirrored && (nc = (nc[1], 2nc[2]))
                # SEDONA reads C order: reversing HDF5.jl's dimensions gives what it sees
                @test reverse(size(f["rho"])) == nc && reverse(size(f["comp"])) == (nc..., 5)
                @test read(f["Z"]) == [1, 2, 26, 27, 28] && eltype(read(f["A"])) == Int32
                @test read(f["time"]) == [t]
                comp = reshape(read(f["comp"]), 5, :)
                @test all(s -> isapprox(s, 1; atol = 1e-12), sum(comp; dims = 1))
                @test all(isapprox.(comp[2, :], 0.5 / 0.95; rtol = 1e-12)) && all(iszero, comp[3:4, :])
                @test read(f["erad"]) ≈ fill(1e-3, size(read(f["rho"])))
                if N == 2
                    @test read(f["rmin"]) ≈ [0.0, -8.0] && read(f["dr"]) ≈ [factor, factor]
                    vz = read(f["vz"])                                    # Julia (nz, nr)
                    zc = range(-8 + factor / 2, 8 - factor / 2; length = size(vz, 1))
                    @test factor == 2 ? vz[1, :] ≈ -vz[end, :] : vz ≈ repeat(zc ./ t, 1, size(vz, 2))
                    @test all(>(0), read(f["vx"]))
                elseif N == 1
                    @test read(f["r_out"])[end] == 32.0 && read(f["r_min"]) == [0.0] && length(read(f["r_out"])) == nc[1]
                else
                    @test read(f["dr"]) ≈ fill(factor, 3) && read(f["rmin"]) ≈ fill(-4.0, 3)
                    vx = read(f["vx"])                                    # Julia (nz, ny, nx)
                    @test vx[1, 1, end] > 0 > vx[1, 1, 1] && vx[1, 1, 1] ≈ vx[end, end, 1]
                end
            end
        end
    end
    pc = joinpath(TMP, "sed_cyl")
    @test_throws ArgumentError sedona_model(pc)                                # time_offset is required
    @test_throws ArgumentError sedona_model(pc; time_offset = -2t0)
    @test_throws ArgumentError sedona_model(pc; time_offset = 0, species = ["Xx12"])
    @test_throws ArgumentError sedona_model(pc; time_offset = 0, species = ["C12"])
    @test_throws ArgumentError sedona_model(joinpath(TMP, "sed_cylfull"); time_offset = 0, mirror_z = true)
    m = sedona_model(pc; time_offset = 0, species = ["He4", "rho_Ni56"], decay_products = false, mirror_z = false)
    @test m.species == ["He4", "Ni56"] && isapprox(m.max_dropped_fraction, 0.15; rtol = 1e-12)
    @test size(m.rho) == (16, 8) && all(m.comp[:, :, 1] .≈ 0.5 / 0.8)
    @test nuclide("rho_p") == (1, 1) && nuclide("NI56") == (28, 56) && nuclide("rho_n") == (0, 1)
    @test nuclide("rho_e") === nothing && nuclide("rho_E") === nothing && nuclide("He") === nothing
    prt = pf("sed_rth"; vars = ["density", "Temp", "x_velocity", "y_velocity", "rho_He4"], coord_sys = 2,
             prob_lo = (1.0, 0.0), prob_hi = (2.0, π))
    @test_throws ArgumentError sedona_model(prt; time_offset = 0)
    # the name must contain ".h5" for SEDONA to read HDF5
    r = @test_logs (:warn,) export_to_sedona(pc, joinpath(TMP, "sed_noext"); time_offset = 0, verbose = false)
    @test r.file == joinpath(TMP, "sed_noext.h5") && isfile(r.file)
end

# Minimal reader for NumPy .npy files holding little-endian float64 arrays
function read_npy(file)
    open(file) do io
        String(read(io, 6)) == "\x93NUMPY" || error("not an .npy file: $file")
        major = read(io, UInt8); read(io, UInt8)
        hlen = major == 1 ? Int(ltoh(read(io, UInt16))) : Int(ltoh(read(io, UInt32)))
        hdr = String(read(io, hlen))
        occursin("'descr': '<f8'", hdr) || error("expected <f8 in $file: $hdr")
        shape = Tuple(parse.(Int, filter(!isempty, strip.(split(match(r"'shape': \(([^)]*)\)", hdr).captures[1], ',')))))
        fortran = occursin("'fortran_order': True", hdr)
        a = Array{Float64}(undef, (fortran ? shape : reverse(shape))...)
        read!(io, a)
        return fortran ? a : permutedims(a, ndims(a):-1:1)
    end
end

if haskey(ENV, "CASPOST_TEST_DATA")
    @testset "real Castro plotfiles vs reference arrays" begin
        root = ENV["CASPOST_TEST_DATA"]
        n_compared = 0
        for case in filter(d -> isdir(joinpath(root, d)), readdir(root)), pfn in readdir(joinpath(root, case))
            p = joinpath(root, case, pfn)
            isfile(joinpath(p, "Header")) || continue
            h = read_header(p)
            for L in 0:h.finest_level, fld_ in ("density", "x_velocity", "Temp")
                ref = joinpath(p, "ref_level$(L)_$(fld_).npy")
                isfile(ref) || continue
                y = read_npy(ref)
                c = load_variables(p, [fld_]; level = L)[fld_]
                ok = isequal(reshape(c, size(y)), y)
                ok || @info "mismatch" case pfn L fld_ maximum(abs.(reshape(c, size(y)) .- y))
                @test ok
                n_compared += 1
            end
            # Castro averages finer data down conservatively: the total mass from the
            # leaf cells of all levels equals the total from level 0 alone
            if h.finest_level > 0
                @test integrate(p, "density") ≈ integrate(p, "density"; level = 0) rtol = 1e-12
            end
        end
        @test n_compared > 0
        @info "compared $n_compared CasPost composites with reference arrays"
    end
end

if haskey(ENV, "CASPOST_TEST_PLOTFILE")
    @testset "real plotfile" begin
        p = ENV["CASPOST_TEST_PLOTFILE"]
        h = read_header(p)
        d = load_variables(h, h.var_names)
        @test all(v -> !any(isnan, d[v]), h.var_names)
        @test maximum(d["density"]) == maximum(h.fab_max[:, findfirst(==("density"), h.var_names)])
    end
end

end
