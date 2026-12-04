using CairoMakie
using Printf: @sprintf
include(joinpath(@__DIR__, "..", "src", "bdg.jl"))
include(joinpath(@__DIR__, "..", "src", "bdg_observables.jl"))
include(joinpath(@__DIR__, "plot_bdg_mode_observables.jl"))

const DIR_BDG_OBSERVABLES = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\Simulations\06.[2026.11.21].BdG"
const DIR_BDG_DENSITIES = raw"\\10.16.18.204\实验室内部文件\Results\Theory\Own\Binary SSD\GS_and_BDG"
const BDG_SNAPSHOT_A22 = (90.0, 95.0, 100.0, 105.0, 110.0)

function dir_bdg_accepted(dir_arrays::AbstractString, a22::Real, kind::AbstractString)
    point = replace(@sprintf("%g", a22), "." => "p")
    return joinpath(dir_arrays, "a22_$(point)_$(kind)", "accepted")
end

function calc_bdg_mode_observables(path_csv::AbstractString, dir_arrays::AbstractString;
    config::NamedTuple = BDG_FOURIER_CONFIG)
    modes = read_bdg_spectrum(path_csv)
    for isotope in BDG_OBSERVABLE_ISOTOPES
        for signal in BDG_OBSERVABLES
            modes[!, Symbol(signal, "_", isotope)] = fill(NaN, nrow(modes))
        end
        modes[!, Symbol("sidepeak_source_", isotope)] = fill("", nrow(modes))
        modes[!, Symbol("sidepeak_lo_", isotope)] = fill(NaN, nrow(modes))
        modes[!, Symbol("sidepeak_hi_", isotope)] = fill(NaN, nrow(modes))
    end
    modes.response_probe_amplitude = fill(NaN, nrow(modes))
    records = Vector{NamedTuple}(undef, nrow(modes))
    a22_available = sort!(unique(modes.a22_a0))
    a22_mode_samples = map(a -> a22_available[argmin(abs.(a22_available .- a))], BDG_SNAPSHOT_A22)
    samples_ground = Dict{Float64, Array{Float64, 3}}()
    samples_mode = Dict{Int, Array{Float64, 3}}()
    x_ref = y_ref = q_ref = nothing

    for group in groupby(modes, :a22_a0)
        a22 = first(group.a22_a0)
        dir_accepted = dir_bdg_accepted(dir_arrays, a22, "GS_BdG")
        source = read_bdg_column_density(joinpath(dir_accepted, "result_arrays.npz"), "column_z_atoms_per_um2")
        ground, x, y = source.density, source.x, source.y
        if isnothing(x_ref)
            x_ref, y_ref = x, y
        else
            check_bdg_grid(source, x_ref, y_ref, "a22=$a22")
        end
        a22 in BDG_SNAPSHOT_A22 && (samples_ground[a22] = ground)
        dx, dy = mean(diff(x)), mean(diff(y))
        ground_x = sum(ground; dims = 2)[:, 1, :] .* dy
        ground_y = sum(ground; dims = 1)[1, :, :] .* dx
        guide_ground_x = stack(Tuple(bdg_density_moments(v, x)) for v in eachcol(ground_x))
        guide_ground_y = stack(Tuple(bdg_density_moments(v, y)) for v in eachcol(ground_y))
        ft = setup_bdg_fourier(x, y, config)
        fft_gs = transform_bdg_density(ground, ft)
        gs_q = axial_bdg_fourier(fft_gs, ft)
        gs_peaks = map(v -> find_bdg_sidepeaks(ft.q, v, config), eachcol(gs_q))
        ids_q = 1:searchsortedlast(ft.q, 0.65)
        q_ref = ft.q[ids_q]

        for (i, row) in zip(parentindices(group)[1], eachrow(group))
            sector = last(split(row.run_folder, '/'))
            path = joinpath(dir_accepted, "bdg_high_accuracy", sector,
                @sprintf("mode_%02d_column_z.npz", row.mode_index))
            mode = read_bdg_column_density(path, "delta_column_z")
            check_bdg_grid(mode, x, y, path)
            size(mode.density) == size(ground) ||
                throw(DimensionMismatch("Mode and ground densities have different shapes in $path"))
            delta = real_bdg_density(mode.density)
            delta_x = sum(delta; dims = 2)[:, 1, :] .* dy
            delta_y = sum(delta; dims = 1)[1, :, :] .* dx
            peak = maximum(abs, delta)
            amplitude = iszero(peak) ? 1.0 : config.probe_fraction * maximum(ground) / peak
            a22 in a22_mode_samples && (samples_mode[i] = amplitude .* delta)
            profile_x = ground_x .+ amplitude .* delta_x
            profile_y = ground_y .+ amplitude .* delta_y
            profile_q = axial_bdg_fourier(fft_gs .+ amplitude .* transform_bdg_density(delta, ft), ft)
            guide_x, guide_y, guide_q, guide_ground_q, mask_q = (fill(NaN, 2, 2) for _ in 1:5)
            for (j, isotope) in pairs(BDG_OBSERVABLE_ISOTOPES)
                response_x = bdg_real_responses(view(ground_x, :, j), view(delta_x, :, j), x)
                response_y = bdg_real_responses(view(ground_y, :, j), view(delta_y, :, j), y)
                side = bdg_sideband_response(ft.q, view(gs_q, :, j), view(profile_q, :, j),
                    amplitude, config, gs_peaks[j])
                guide_x[:, j] .= Tuple(bdg_density_moments(view(profile_x, :, j), x))
                guide_y[:, j] .= Tuple(bdg_density_moments(view(profile_y, :, j), y))
                guide_q[:, j] .= side.guide
                guide_ground_q[:, j] .= side.ground_guide
                mask_q[:, j] .= side.bounds
                values = (abs.(response_x)..., abs.(response_y)..., side.response...)
                for (signal, value) in zip(BDG_OBSERVABLES, values)
                    row[Symbol(signal, "_", isotope)] = value
                end
                row[Symbol("sidepeak_source_", isotope)] = side.source
                row[Symbol("sidepeak_lo_", isotope)], row[Symbol("sidepeak_hi_", isotope)] = side.bounds
            end
            row.response_probe_amplitude = amplitude
            records[i] = (; profile_x, profile_y, profile_q = profile_q[ids_q, :],
                guide_x, guide_y, guide_q, guide_ground_x, guide_ground_y, guide_ground_q, mask_q)
        end
        println("a22=$a22: $(nrow(group)) modes")
        flush(stdout)
    end
    for a22 in BDG_SNAPSHOT_A22
        haskey(samples_ground, a22) && continue
        path = joinpath(dir_bdg_accepted(dir_arrays, a22, "GS_only"), "result_arrays.npz")
        source = read_bdg_column_density(path, "column_z_atoms_per_um2")
        check_bdg_grid(source, x_ref, y_ref, path)
        samples_ground[a22] = source.density
    end
    names_profile = keys(first(records))
    profiles = NamedTuple{names_profile}(map(name -> stack(getproperty.(records, name)), names_profile))
    samples = (; a22_ground = BDG_SNAPSHOT_A22, a22_mode = a22_mode_samples,
        ground = samples_ground, mode = samples_mode)
    return (; modes, x = x_ref, y = y_ref, q = q_ref, config, samples, profiles...)
end

function check_bdg_grid(source::NamedTuple, x::AbstractVector, y::AbstractVector, label::AbstractString)
    isapprox(source.x, x; rtol = 0, atol = 1e-12) &&
        isapprox(source.y, y; rtol = 0, atol = 1e-12) || throw(DimensionMismatch("Grid changed in $label"))
end

function save_bdg_mode_observables(data::NamedTuple, dir_output::AbstractString)
    fig = plot_bdg_mode_observables(data)
    mkpath(dir_output)
    mktempdir(dir_output) do staging
        name_table = "bdg_modes_signal_observable.jld2"
        name_pdf = "bdg_mode_observable_profiles.pdf"
        save_bdg_sector_tables(joinpath(staging, name_table), data.modes)
        CairoMakie.save(joinpath(staging, name_pdf), fig; pt_per_unit = 0.82)
        for name in (name_table, name_pdf)
            mv(joinpath(staging, name), joinpath(dir_output, name); force = true)
        end
    end
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    inputs = isempty(ARGS) ? (joinpath(DIR_BDG_OBSERVABLES, "four_sector_bdg_modes_a22_90_to110.csv"),
        DIR_BDG_DENSITIES, DIR_BDG_OBSERVABLES) : Tuple(ARGS)
    length(inputs) == 3 || throw(ArgumentError("Expected mode CSV, density root, and output directory"))
    data_bdg_observables = calc_bdg_mode_observables(inputs[1], inputs[2])
    figure_bdg_observables = save_bdg_mode_observables(data_bdg_observables, inputs[3])
end
