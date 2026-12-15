# ============================================================================
# Labels, units and time formatting for plots (no Makie needed)
# ============================================================================

# Label parts: (symbol, subscript, unit). Geometry-dependent entries are added
# in `_label_parts`.
const CASTRO_UNITS = Dict{String,NTuple{3,String}}(
    "density"            => ("ρ",  "",    "g cm⁻³"),
    "rho_E"              => ("E",  "",    "erg cm⁻³"),
    "rho_e"              => ("e",  "",    "erg cm⁻³"),
    "rad"                => ("E",  "r",   "erg cm⁻³"),
    "T_rad"              => ("T",  "r",   "K"),
    "Temp"               => ("T",  "",    "K"),
    "rho_enuc"           => ("ε",  "nuc", "erg cm⁻³ s⁻¹"),
    "phiGrav"            => ("Φ",  "",    "erg g⁻¹"),
    "pressure"           => ("P",  "",    "dyn cm⁻²"),
    "entropy"            => ("s",  "",    "erg g⁻¹ K⁻¹"),
    "MachNumber"         => ("M",  "",    ""),
    "velocity_magnitude" => ("|v|", "",   "cm s⁻¹"),
    "magvel"             => ("|v|", "",   "cm s⁻¹"),
    "soundspeed"         => ("c",  "s",   "cm s⁻¹"),
    "kineng"             => ("K",  "",    "erg cm⁻³"),
    "Gamma_1"            => ("Γ",  "1",   ""),
)

"""
    _label_parts(var_name, coord_sys = 0) -> (symbol, subscript, unit)

Split a Castro variable into a symbol, subscript and unit for axis labels.
Vector components follow the geometry (see `_component_names` in
`geometry.jl`): in cylindrical r–z `x/y/z_velocity` are v_r, v_z, v_φ, in
spherical r–θ they are v_r, v_θ, v_φ.
"""
function _label_parts(var_name::AbstractString, coord_sys::Integer = 0)
    haskey(CASTRO_UNITS, var_name) && return CASTRO_UNITS[var_name]
    comps = _component_names(coord_sys)
    for (k, ax) in enumerate(("x", "y", "z"))
        var_name == "$(ax)_velocity" && return ("v", comps[k], "cm s⁻¹")
        var_name == "$(ax)mom"       && return ("ρv", comps[k], "g cm⁻² s⁻¹")
    end
    if startswith(var_name, "rho_") && !(var_name in ("rho_e", "rho_E", "rho_enuc"))
        return ("ρ", var_name[5:end], "g cm⁻³")
    end
    startswith(var_name, "omegadot_") && return ("ω̇", var_name[10:end], "s⁻¹")
    (m = match(r"^X\((.+)\)$", var_name)) !== nothing && return ("X", String(m.captures[1]), "")
    (m = match(r"^rad(\d+)$", var_name)) !== nothing && return ("E", "r,$(m.captures[1])", "erg cm⁻³")
    return (String(var_name), "", "")
end

"""
    get_fancy_label(var_name; coord_sys = 0) -> String

Plain-text label with units, e.g. `"ρ_He4 (g cm⁻³)"`.
"""
function get_fancy_label(var_name::AbstractString; coord_sys::Integer = 0)
    sym, sub, unit = _label_parts(var_name, coord_sys)
    s = isempty(sub) ? sym : "$(sym)_$(sub)"
    return isempty(unit) ? s : "$s ($unit)"
end

function to_superscript(n::Integer)
    sup_map = Dict('-' => '⁻', '0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴',
                   '5' => '⁵', '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹')
    return join(sup_map[c] for c in string(n))
end

"""
    _insert_scale(label, exp10) -> String

Insert a `×10ⁿ` factor into a plain-text label before its last ` (unit)` part,
e.g. `"ρ(He4) (g cm⁻³)"`, -5 → `"ρ(He4) (×10⁻⁵ g cm⁻³)"`.
"""
function _insert_scale(label::AbstractString, exp10::Integer)
    lab = String(label)
    exp10 == 0 && return lab
    scale = "×10" * to_superscript(exp10)
    i = findlast(" (", lab)
    return isnothing(i) ? lab * " ($scale)" : lab[1:first(i)] * "(" * scale * " " * lab[last(i)+1:end]
end

# ----------------------------------------------------------------------------
# LaTeX versions of the labels (for pgfplots output)
# ----------------------------------------------------------------------------

const _LATEX_MATH = Dict('ρ' => "\\rho", 'ε' => "\\varepsilon", 'Φ' => "\\Phi", 'Γ' => "\\Gamma",
                         'θ' => "\\theta", 'φ' => "\\phi", 'ω' => "\\omega", 'π' => "\\pi",
                         '×' => "\\times", '°' => "^{\\circ}", '|' => "|")
const _LATEX_SUPER = Dict('⁻' => '-', '⁰' => '0', '¹' => '1', '²' => '2', '³' => '3', '⁴' => '4',
                          '⁵' => '5', '⁶' => '6', '⁷' => '7', '⁸' => '8', '⁹' => '9')
const _LATEX_ESCAPE = Dict('_' => "\\_", '%' => "\\%", '&' => "\\&", '#' => "\\#", '$' => "\\\$",
                           '{' => "\\{", '}' => "\\}", '~' => "\\textasciitilde{}",
                           '^' => "\\textasciicircum{}", '\\' => "\\textbackslash{}")

"""
    _latex_text(s) -> String

LaTeX for a plain-text label as CasPost writes them (`"g cm⁻³"`, `"×10⁻⁵"`,
`"°"`): Greek letters and superscripts become inline math, special characters
are escaped. Adjacent math pieces are merged.
"""
function _latex_text(s::AbstractString)
    io = IOBuffer()
    cs = collect(s)
    i = 1
    while i <= length(cs)
        c = cs[i]
        if haskey(_LATEX_SUPER, c)
            j = i
            while j <= length(cs) && haskey(_LATEX_SUPER, cs[j]); j += 1; end
            print(io, "\$^{", String([_LATEX_SUPER[x] for x in cs[i:j-1]]), "}\$")
            i = j
            continue
        elseif haskey(_LATEX_MATH, c)
            cmd = _LATEX_MATH[c]
            if i < length(cs) && cs[i+1] == '̇'       # combining dot (ω̇)
                cmd = "\\dot{$cmd}"; i += 1
            end
            print(io, "\$", cmd, "\$")
        else
            print(io, get(_LATEX_ESCAPE, c, string(c)))
        end
        i += 1
    end
    out = replace(String(take!(io)), "\$\$" => "")
    # "×10⁻⁵" as one math group: $\times 10^{-5}$
    return replace(out, r"\$\\times\$(\d+)\$\^\{([^}]*)\}\$" => s"$\\times \1^{\2}$")
end

# A symbol such as "ρ", "|v|", "ρv", "ω̇" in math mode; long names (unknown
# variables) as upright text.
function _latex_symbol(sym::AbstractString)
    length(sym) > 3 && return "\\mathrm{" * replace(sym, "_" => "\\_") * "}"
    io = IOBuffer()
    cs = collect(sym)
    for (k, c) in enumerate(cs)
        c == '̇' && continue
        if haskey(_LATEX_MATH, c)
            cmd = _LATEX_MATH[c]
            k < length(cs) && cs[k+1] == '̇' && (cmd = "\\dot{$cmd}")
            print(io, cmd, isletter(c) ? " " : "")
        else
            print(io, c)
        end
    end
    return strip(String(take!(io)))
end

_latex_sub(sub) = isempty(sub) ? "" :
    "_{\\mathrm{" * join(haskey(_LATEX_MATH, c) ? _LATEX_MATH[c] * " " : get(_LATEX_ESCAPE, c, string(c)) for c in sub) * "}}"

"""
    _latex_label(var_name, coord_sys, cb_label, prefix, exp10) -> String

The colour-bar (or y-axis) label of `_colorbar_label` in LaTeX, e.g.
`"\$\\log_{10}\\rho_{\\mathrm{He4}}\$ (g cm\$^{-3}\$)"`.
"""
function _latex_label(var_name, coord_sys, cb_label, prefix, exp10)
    pre = isempty(prefix) ? "" : "\\log_{10}"
    if !isnothing(cb_label)
        txt = _latex_text(_insert_scale(cb_label, exp10))
        return isempty(pre) ? txt : "\$" * pre * "\$\\," * txt
    end
    sym, sub, unit = _label_parts(var_name, coord_sys)
    scale = exp10 == 0 ? "" : "×10" * to_superscript(exp10)
    unit_txt = strip(join(filter(!isempty, [scale, unit]), " "))
    q = "\$" * pre * _latex_symbol(sym) * _latex_sub(sub) * "\$"
    return isempty(unit_txt) ? q : q * " (" * _latex_text(unit_txt) * ")"
end

"Axis label in LaTeX: `\$r\$ (\$10^{15}\$ cm)`."
function _latex_axis_label(name, unit, exponent)
    q = "\$" * _latex_symbol(name) * "\$"
    u = _latex_text(unit)
    exponent != 0 && return q * " (\$10^{$exponent}\$ " * u * ")"
    return q * " (" * u * ")"
end

const UNIT_FACTORS = Dict("cm" => 1.0, "m" => 100.0, "km" => 1e5,
                          "au" => 1.495978707e13, "pc" => 3.085677581e18)

const SECONDS_PER_DAY  = 86400.0
const SECONDS_PER_YEAR = 31557600.0     # Julian year

_fmt(x, digits) = Printf.format(Printf.Format("%.$(digits)f"), x)
