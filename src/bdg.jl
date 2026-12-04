using DataFrames
using CairoMakie: Makie
import CSV
using JLD2: jldopen

function read_bdg_spectrum(path::AbstractString)
    modes = CSV.read(path, DataFrame; stripwhitespace = true, stringtype = String, pool = false)
    rename!(strip, modes)
    for name in (:overlap_from_previous, :overlap_margin)
        name in propertynames(modes) || continue
        modes[!, name] = map(modes[!, name]) do value
            ismissing(value) && return missing
            value isa Real && return Float64(value)
            text = strip(value)
            return isempty(text) ? missing : parse(Float64, text)
        end
    end
    return modes
end

function save_bdg_sector_tables(path::AbstractString, modes::AbstractDataFrame)
    jldopen(path, "w") do file
        for (key, rows) in pairs(groupby(modes, [:sector, :symmetry_sector]))
            file["$(key.sector)/$(key.symmetry_sector)"] = DataFrame(rows)
        end
    end
end

function bdg_a22_axis_label()
    return Makie.rich(Makie.rich("a"; font = :italic), Makie.subscript("22"), "/",
        Makie.rich("a"; font = :italic), Makie.subscript("0"))
end

const BDG_BRANCH_COLORS = Tuple(Makie.to_colormap(:tab10)[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]])

"""Seaborn Deep in source order, omitting the fourth (red) and last (cyan) colors."""
function bdg_branch_color(branch::Integer)
    return BDG_BRANCH_COLORS[mod1(branch, length(BDG_BRANCH_COLORS))]
end

"""Split one a22-ordered branch at changes in the real/imaginary segment style."""
function split_bdg_branch(mode::AbstractDataFrame)
    is_imag = mode.mode_stability .== "imaginary"
    freq = ifelse.(is_imag, abs.(mode.frequency_imag_hz), mode.plot_frequency_hz)
    run(rows, dashed) = (; a22 = mode.a22_a0[rows], freq = freq[rows], dashed, rows)
    length(freq) == 1 && return [run(1:1, false)]

    dashed = is_imag[1:end-1] .| is_imag[2:end]
    # Adjacent runs share their boundary point.
    stops = findall(dashed[1:end-1] .!= dashed[2:end]) .+ 1
    push!(stops, length(freq))
    starts = [1; stops[1:end-1]]
    return [run(lo:hi, dashed[lo]) for (lo, hi) in zip(starts, stops)]
end
