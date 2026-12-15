module CasPostHDF5Ext

# Writes SEDONA models (see src/sedona.jl). SEDONA reads C-ordered arrays with
# the first spatial axis first and the species last; HDF5.jl stores a Julia
# array with its dimensions reversed, so every array is written with its axes
# reversed: a (nr, nz) Julia array becomes an (nz, nr) one, which SEDONA sees
# as (nr, nz).

using CasPost, HDF5

_c_order(A::AbstractVector) = collect(Float64, A)
_c_order(A::AbstractArray) = permutedims(Float64.(A), ndims(A):-1:1)

function CasPost._write_sedona_h5(path::AbstractString, m)
    h5open(path, "w") do f
        f["time"] = [m.time]
        f["Z"] = Int32.(m.Z)
        f["A"] = Int32.(m.A)
        if m.grid_type == "grid_1D_sphere"
            f["r_min"] = [m.edges[1][1]]
            f["r_out"] = collect(Float64, m.edges[1][2:end])
        else
            f["dr"] = [(e[end] - e[1]) / (length(e) - 1) for e in m.edges]
            f["rmin"] = [e[1] for e in m.edges]
        end
        f["rho"] = _c_order(m.rho)
        f["temp"] = _c_order(m.temp)
        for (name, v) in m.velocity
            f[name] = _c_order(v)
        end
        f["erad"] = _c_order(m.erad)
        f["comp"] = _c_order(m.comp)
        a = HDF5.attributes(f)
        a["source"] = String(m.source)
        a["plotfile_time"] = m.plotfile_time
        a["time_offset"] = m.time_offset
        a["written_by"] = "CasPost $(pkgversion(CasPost))"
    end
    return path
end

end
