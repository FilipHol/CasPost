"""
    CasPost

Post-processing of Castro / AMReX plotfiles (1D–3D, every coordinate system,
AMR): a direct binary reader, AMR compositing and integrals, converters to
ASCII, SIROCCO and SEDONA model grids, and plots.

Plotting (`process_frame`, `plot_frames`, `plot_series`) needs CairoMakie:

    using CasPost, CairoMakie
"""
module CasPost

using Printf

# reader
export PlotfileHeader, LevelInfo, read_header, list_variables, load_variables, load_variable_data,
       grid_size, domain_limits, refinement_factor
# AMR
export load_patches, leaf_mask, integrate
# geometry
export cell_centers, cell_edges, cell_volumes, volume_factors, axis_names
# converters
export export_to_dat, export_to_sirocco, export_to_sedona, sedona_model, nuclide, coarsen, volume_weights
# visualisation (methods in ext/CasPostMakieExt.jl, loaded with CairoMakie)
export process_frame, plot_frames, plot_series, cell_image, auto_level, pixelize_rtheta, grid_outlines

include("reader.jl")
include("geometry.jl")
include("amr.jl")
include("labels.jl")
include("plotting.jl")
include("png.jl")
include("converter.jl")
include("sirocco.jl")
include("sedona.jl")
include("synthetic.jl")
include("precompile.jl")

function __init__()
    Base.Experimental.register_error_hint(_plotting_error_hint, MethodError)
end

end
