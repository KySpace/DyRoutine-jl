using CairoMakie
using CSV
using DataFrames
using JLD2
using LaTeXStrings
include(joinpath(@__DIR__, "..", "src", "bdg.jl"))

path_comparison = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\Simulations\[2026.11.21].Comparisons"
path_csv = isempty(ARGS) ? joinpath(path_comparison, "four_sector_bdg_modes_a22_90_to110.csv") : only(ARGS)
path_stem = splitext(path_csv)[1]
modes = CSV.read(path_csv, DataFrame; stripwhitespace = true, stringtype = String, pool = false)
rename!(strip, modes)
groups = groupby(modes, [:sector, :symmetry_sector])

jldopen(path_stem * ".jld2", "w") do file
    for (key, rows) in pairs(groups)
        file["$(key.sector)/$(key.symmetry_sector)"] = DataFrame(rows)
    end
end

dash_imag = Linestyle([0.0, 1.5, 2.6])
dir_plot = mkpath(path_stem)
for (key, rows) in pairs(groups)
    fig = Figure(size = (730, 410), backgroundcolor = :transparent, fontsize = 17)
    ax = Axis(fig[1, 1];
        title = "$(key.sector) / $(key.symmetry_sector)",
        xlabel = L"a_{22}/a_0", ylabel = "Frequency (Hz)",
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
