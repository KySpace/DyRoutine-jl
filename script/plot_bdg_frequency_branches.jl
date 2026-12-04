using CairoMakie
using CSV
using DataFrames
using JLD2
include(joinpath(@__DIR__, "..", "src", "bdg.jl"))

path_comparison = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\Simulations\06.[2026.11.21].BdG"
dir_response = joinpath(path_comparison, "elongated_trap_bdg_ramps_handoff_20261201", "complete_evidence", "tables")
response_files = (
    couplings = (path = joinpath(dir_response, "bdg_observable_couplings.csv"),
        sector = "even_x_even_y", a22 = :a22_a0, mode = :mode_index, frequency = :bdg_frequency_hz),
    signed = (path = joinpath(dir_response, "mode_fingerprints", "signed_responses.csv"),
        sector = "even_x_even_y", a22 = :a22, mode = :mode, frequency = :frequency_hz),
    odd_x = (path = joinpath(dir_response, "odd_x_even_y", "mode_responses.csv"),
        sector = "odd_x_even_y", a22 = :a22, mode = :mode, frequency = :frequency_hz),
)
response_columns = (
    xM1_162 = ((:couplings, :COM1_x_coupling), (:odd_x, :COM_1)),
    xM1_164 = ((:couplings, :COM2_x_coupling), (:odd_x, :COM_2)),
    xM2_162 = ((:signed, :M2_1_x), (:odd_x, :M2_1_linear)),
    xM2_164 = ((:signed, :M2_2_x), (:odd_x, :M2_2_linear)),
    yM1_162 = ((:couplings, :COM1_y_coupling),),
    yM1_164 = ((:couplings, :COM2_y_coupling),),
    yM2_162 = ((:signed, :M2_1_y),),
    yM2_164 = ((:signed, :M2_2_y),),
    fM0_162 = ((:signed, :height_1),),
    fM0_164 = ((:signed, :height_2),),
    fM1_162 = ((:signed, :position_1),),
    fM1_164 = ((:signed, :position_2),),
)

function align_bdg_response_rows(modes::AbstractDataFrame, spec::NamedTuple)
    response = CSV.read(spec.path, DataFrame; stripwhitespace = true)
    rows = Dict((r[spec.a22], r[spec.mode]) => r for r in eachrow(response))
    length(rows) == nrow(response) || throw(ArgumentError("Duplicate BdG mode keys in $(spec.path)"))
    return map(eachrow(modes)) do mode
        mode.symmetry_sector == spec.sector || return nothing
        row = get(rows, (mode.a22_a0, mode.mode_index), nothing)
        isnothing(row) && return nothing
        isapprox(mode.frequency_real_hz, row[spec.frequency]; atol = 1e-8, rtol = 0) ||
            throw(ArgumentError("BdG frequency mismatch at a22=$(mode.a22_a0), $(spec.sector) mode $(mode.mode_index) in $(spec.path)"))
        return row
    end
end

path_csv = isempty(ARGS) ? joinpath(path_comparison, "four_sector_bdg_modes_a22_90_to110.csv") : only(ARGS)
path_stem = splitext(path_csv)[1]
path_jld2 = joinpath(dirname(path_csv), "bdg_modes_signal_observable.jld2")
modes = read_bdg_spectrum(path_csv)
# Preserve the full response table written by calc_bdg_mode_observables.jl.
full_response_columns = (keys(response_columns)..., :fM2_162, :fM2_164)
has_full_responses(table) = all(column -> hasproperty(table, column), full_response_columns)
computed_responses = has_full_responses(modes)
groups = groupby(modes, [:sector, :symmetry_sector])
keep_completed = !computed_responses && isfile(path_jld2) && jldopen(path_jld2) do file
    all(keys(groups)) do key
        path = "$(key.sector)/$(key.symmetry_sector)"
        haskey(file, path) && has_full_responses(file[path])
    end
end

if !computed_responses && !keep_completed
    response_rows = map(spec -> align_bdg_response_rows(modes, spec), response_files)
    for (name, sources) in pairs(response_columns)
        coefficients = Vector{Union{Missing, Float64}}(missing, nrow(modes))
        for (file, column) in sources
            for (i, row) in pairs(response_rows[file])
                isnothing(row) && continue
                value = row[column]
                if !ismissing(value) && isfinite(value)
                    coefficients[i] = abs(value)
                end
            end
        end
        modes[!, name] = coefficients
    end
end

if !keep_completed
    save_bdg_sector_tables(path_jld2, modes)
end

dash_imag = Linestyle([0.0, 1.5, 2.6])
dir_plot = mkpath(path_stem)
for (key, rows) in pairs(groups)
    fig = Figure(size = (730, 410), backgroundcolor = :transparent, fontsize = 17)
    ax = Axis(fig[1, 1];
        title = "$(key.sector) / $(key.symmetry_sector)",
        xlabel = bdg_a22_axis_label(), ylabel = "Frequency (Hz)",
        backgroundcolor = :transparent, xgridvisible = false, ygridvisible = false,
        yticks = 0:50:100, yminorticks = setdiff(0:10:120, 0:50:100),
        yminorticksvisible = true, xtickalign = 1, ytickalign = 1, yminortickalign = 1,
        xticksmirrored = true, yticksmirrored = true,
    )
    branches = groupby(sort(rows, [:branch, :a22_a0]), :branch)
    branch_keys = LineElement[]
    for mode in branches
        color = bdg_branch_color(first(mode.branch))
        push!(branch_keys, LineElement(color = color, linewidth = 2.4))
        for part in split_bdg_branch(mode)
            if length(part.freq) == 1
                scatter!(ax, part.a22, part.freq; color)
            else
                lines!(ax, part.a22, part.freq; color, linewidth = 2.4,
                    linestyle = part.dashed ? dash_imag : :solid)
            end
        end
    end
    xlims!(ax, extrema(modes.a22_a0)...)
    ylims!(ax, 0, 120)
    labels = [string(key.branch) for key in keys(branches)]
    Legend(fig[1, 2], branch_keys, labels, "Branch"; framevisible = false)
    if "imaginary" in rows.mode_stability
        Label(fig[2, 1:2], "Dashed segments touch an imaginary mode, shown at |Im(f)|."; fontsize = 14)
    end

    path_plot = joinpath(dir_plot, "frequencies_$(key.sector)__$(key.symmetry_sector)")
    CairoMakie.save(path_plot * ".svg", fig; backend = CairoMakie)
    CairoMakie.save(path_plot * ".png", fig; backend = CairoMakie, px_per_unit = 2)
end
