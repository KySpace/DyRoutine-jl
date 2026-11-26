using Dates
using JLD2
include(joinpath(@__DIR__, "..", "src", "graphics.jl"))
include(joinpath(@__DIR__, "..", "src", "bdg.jl"))

function load_overlay_band(path::AbstractString)
    jldopen(path) do f
        ib, freq, istp, weight = f["val_ib"], f["freq_query"], f["val_istp"], f["weight"]
        expected = (length(ib), length(freq), 2)
        size(weight) == expected || throw(DimensionMismatch("$path has weight size $(size(weight)), expected $expected"))
        issetequal(istp, ["162", "164"]) || throw(ArgumentError("Unexpected isotopes $istp in $path"))
        lo, hi = f["time_range"]
        label = "$(f["tag"]) · $(f["variant_name"]) · $(lo)–$(hi) ms"
        return (; path, label, ib, freq, istp, weight)
    end
end

function color_overlay_band(band, weight_max::Real)
    to_miscibility_clr(view(band.weight, :, :, 1), view(band.weight, :, :, 2),
        hue_theme_istp[band.istp[1]], hue_theme_istp[band.istp[2]];
        max = weight_max, chroma_max = 0.06 * weight_max, thres_alpha = 0)
end

function draw_ib_bdg_overlay!(layout, band, tables, sector, weight_max, ib_anchor, scale)
    title = lift((b, s) -> "$(b.label)     |     $s", band, sector)
    Label(layout[1, 1:2], title; fontsize = 17)
    top = Axis(layout[2, 1]; xaxisposition = :top, xlabel = L"a_{22}/a_0",
        backgroundcolor = :transparent, xgridvisible = false, ygridvisible = false)
    hideydecorations!(top)
    hidespines!(top, :b, :l, :r)
    for name in keys(interactions(top))
        deactivate_interaction!(top, name)
    end
    ax = Axis(layout[2, 1]; xlabel = "IB (A)", ylabel = "Frequency (Hz)",
        backgroundcolor = :transparent, xgridvisible = false, ygridvisible = false,
        yticks = 0:50:150, yminorticks = IntervalsBetween(5), yminorticksvisible = true)
    hidespines!(ax, :t)
    b = band[]
    heat = heatmap!(ax, b.ib, b.freq, color_overlay_band(b, weight_max[]))
    onany(band, weight_max) do selected, w
        Makie.update!(heat; arg1 = selected.ib, arg2 = selected.freq, arg3 = color_overlay_band(selected, w))
    end
    on(band; update = true) do selected
        # Makie places the edges of the irregular IB bins halfway between neighboring centers.
        ib = selected.ib
        pad_left = length(ib) > 1 ? (ib[2] - ib[1])/2 : 0.0005
        pad_right = length(ib) > 1 ? (ib[end] - ib[end-1])/2 : 0.0005
        xlims!(ax, first(ib) - pad_left, last(ib) + pad_right)
    end
    ylims!(ax, 0, 120)

    # Use the same affine calibration for the top axis and every branch vertex.
    a22_ref = 99.5
    onany(ax.finallimits, ib_anchor, scale; update = true) do rect, anchor, slope
        lo, hi = minimum(rect)[1], maximum(rect)[1]
        xlims!(top, a22_ref + (lo - anchor)/slope, a22_ref + (hi - anchor)/slope)
    end
    for (group, table) in tables
        active = lift(==(group), sector)
        for mode in groupby(sort(table, [:branch, :a22_a0]), :branch)
            color = bdg_branch_color(first(mode.branch))
            for part in split_bdg_branch(mode)
                points = lift(ib_anchor, scale) do anchor, slope
                    Point2d.(anchor .+ slope .* (part.a22 .- a22_ref), part.freq)
                end
                if length(part.freq) == 1
                    scatter!(ax, points; color, visible = active)
                else
                    lines!(ax, points; color, visible = active, linewidth = 2,
                        linestyle = part.dashed ? Linestyle([0, 1.5, 2.6]) : :solid)
                end
            end
        end
    end
    legend = Ref{Union{Legend, Nothing}}(nothing)
    on(sector; update = true) do group
        isnothing(legend[]) || delete!(legend[])
        table = tables[group]
        ids = sort(unique(table.branch))
        entries = [LineElement(color = bdg_branch_color(i), linewidth = 2) for i in ids]
        labels = string.(ids)
        if "imaginary" in table.mode_stability
            push!(entries, LineElement(color = :black, linestyle = :dash))
            push!(labels, "|Im(f)|")
        end
        legend[] = Legend(layout[2, 2], entries, labels, "Branch"; framevisible = false)
    end
    colgap!(layout, 10)
    return (; ax, top, heat)
end

function show_ib_bdg_overlay(dir_band::AbstractString, path_bdg::AbstractString; dir_output = dir_band)
    paths = filter(p -> occursin("_ib_band_", basename(p)) && endswith(p, ".jld2"), readdir(dir_band; join = true))
    isempty(paths) && throw(ArgumentError("No saved IB band files in $dir_band"))
    bands = load_overlay_band.(paths)
    tables = jldopen(path_bdg) do f
        Dict("$s/$sym" => f["$s/$sym"] for s in keys(f) for sym in keys(f[s]))
    end
    sectors = sort!(collect(keys(tables)))
    fig = Figure(size = (1020, 800), fontsize = 16, backgroundcolor = :white)
    controls = GridLayout(fig[1, 1])
    Label(controls[1, 1], "IB band file"; halign = :left)
    menu_band = Menu(controls[1, 2]; options = [(basename(p), i) for (i, p) in pairs(paths)])
    Label(controls[2, 1], "BdG sector"; halign = :left)
    menu_sector = Menu(controls[2, 2]; options = sectors)
    band = lift(i -> bands[i], menu_band.selection)
    sector = menu_sector.selection
    ib_min, ib_max = extrema(Iterators.flatten(b.ib for b in bands))
    sliders = SliderGrid(fig[2, 1],
        (label = "Weight maximum", range = 0.5:0.05:4.5, startvalue = 4.0, format = "{:.2f}"),
        (label = "IB at 99.5 a₀ (A)", range = min(5.325, ib_min):0.00005:max(5.325, ib_max), startvalue = 5.326, format = "{:.5f}"),
        (label = "Scale (A/a₀)", range = 0.0001:0.00001:0.005, startvalue = 0.0027, format = "{:.5f}"))
    weight_max, ib_anchor, scale = [slider.value for slider in sliders.sliders]
    plot_layout = GridLayout(fig[3, 1])
    plot = draw_ib_bdg_overlay!(plot_layout, band, tables, sector, weight_max, ib_anchor, scale)
    footer = GridLayout(fig[4, 1])
    button = Button(footer[1, 1]; label = "Save SVG")
    status = Label(footer[1, 2], ""; halign = :left, tellwidth = false, fontsize = 13)
    last_save = Ref("")
    on(button.clicks) do _
        try
            b, group = band[], sector[]
            out = Figure(size = (960, 570), fontsize = 16, backgroundcolor = :transparent)
            # Freeze the selected data, calibration and zoom for the export.
            view = draw_ib_bdg_overlay!(GridLayout(out[1, 1]), Observable(b),
                Dict(group => tables[group]), Observable(group), Observable(weight_max[]),
                Observable(ib_anchor[]), Observable(scale[]))
            limits!(view.ax, plot.ax.finallimits[])
            stamp = Dates.format(now(), "yyyymmdd_HHMMSS_sss")
            filename = "$(splitext(basename(b.path))[1])__$(replace(group, "/" => "__"))__$stamp.svg"
            path = joinpath(mkpath(dir_output), filename)
            CairoMakie.save(path, out; backend = CairoMakie)
            last_save[] = path
            status.text[] = "SVG saved at $(Dates.format(now(), "HH:MM:SS"))"
            @info "Saved IB/BdG overlay" path
        catch err
            status.text[] = "SVG export failed. See the Julia console."
            @error "SVG export failed" exception = (err, catch_backtrace())
        end
    end
    screen = display(GLMakie.Screen(; title = "IB spectrum and BdG modes"), fig)
    return (; fig, screen, plot, bands, tables, menu_band, menu_sector, sliders, button, last_save)
end

dir_ib_overlay = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\AnlzRoutine\[11.21].105.DynRangeSel.[←100,103]"
path_bdg_overlay = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\Simulations\[2026.11.21].Comparisons\four_sector_bdg_modes_a22_90_to110.jld2"
ib_bdg_viewer = show_ib_bdg_overlay(dir_ib_overlay, path_bdg_overlay)
if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    wait(ib_bdg_viewer.screen)
end
