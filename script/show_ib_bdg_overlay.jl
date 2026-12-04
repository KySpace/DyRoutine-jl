using Dates
using JLD2
using Peaks: findmaxima, peakproms!
using Printf: @sprintf
include(joinpath(@__DIR__, "..", "src", "graphics.jl"))
include(joinpath(@__DIR__, "..", "src", "bdg.jl"))

# Use nothing as the variant to match all variants of a property.
const BDG_SIGNAL_BY_BAND = Dict(
    ("number", nothing) => :M0,
    ("nvlp-center", "fit-cent-x") => :yM1,
    ("nvlp-center", "fit-cent-y") => :xM1,
    ("nvlp-size-axial", nothing) => :xM2,
    ("nvlp-size-radial", nothing) => :yM2,
    ("weight", nothing) => :fM0,
    ("height", nothing) => :fM0,
    ("wavenum", nothing) => :fM1,
    ("width", nothing) => :fM2,
)
const BDG_LINEWIDTH_RANGE = (min = 0.8, max = 4.0)
const BDG_RESPONSE_ZERO_ATOL = eps(Float64)

format_overlay_number(x::Real) = @sprintf("%#.4g", x)

function label_overlay_calibration(simulated::Bool, ib_anchor::Real, scale::Real)
    if simulated
        return "1:1 alignment  ·  Offset $(format_overlay_number(0.0))  ·  Scale $(format_overlay_number(1.0))"
    end
    return "IB offset at 99.5  $(format_overlay_number(ib_anchor)) A  ·  Scale $(format_overlay_number(scale)) A/a₀"
end

function load_overlay_band(path::AbstractString)
    jldopen(path) do f
        ib, freq, istp, weight = f["val_ib"], f["freq_query"], f["val_istp"], f["weight"]
        expected = (length(ib), length(freq), 2)
        size(weight) == expected || throw(DimensionMismatch("$path has weight size $(size(weight)), expected $expected"))
        issetequal(istp, ["162", "164"]) || throw(ArgumentError("Unexpected isotopes $istp in $path"))
        lo, hi = f["time_range"]
        tag = f["tag"]
        property = haskey(f, "property_name") ? f["property_name"] : ""
        variant = f["variant_name"]
        label = "$tag · $variant · $(format_overlay_number(lo))–$(format_overlay_number(hi)) ms"
        return (; path, label, property, variant, simulated = startswith(tag, "SIMU-"), ib, freq, istp, weight)
    end
end

function overlay_bdg_signal(property::AbstractString, variant::AbstractString)
    return get(BDG_SIGNAL_BY_BAND, (property, variant), get(BDG_SIGNAL_BY_BAND, (property, nothing), nothing))
end

function calc_bdg_response_maxima(tables::AbstractDict)
    maxima = Dict{Symbol, Float64}()
    for signal in unique(values(BDG_SIGNAL_BY_BAND))
        max_response = 0.0
        for table in values(tables), isotope in ("162", "164")
            column = Symbol(signal, "_", isotope)
            hasproperty(table, column) || continue
            responses = (value for value in skipmissing(table[!, column]) if isfinite(value))
            max_response = max(max_response, maximum(responses; init = 0.0))
        end
        maxima[signal] = max_response
    end
    return maxima
end

function calc_bdg_linewidths(mode::AbstractDataFrame, signal::Union{Symbol, Nothing},
    isotope::AbstractString, max_responses::AbstractDict)
    lo, hi = BDG_LINEWIDTH_RANGE.min, BDG_LINEWIDTH_RANGE.max
    max_response = get(max_responses, signal, 0.0)
    # Keep roundoff in symmetry-forbidden responses from setting the plot scale.
    max_response > BDG_RESPONSE_ZERO_ATOL || return fill(lo, nrow(mode))
    # A combined spectrum shows both isotope signals, so use the stronger response.
    isotopes = isotope == "combined" ? ("162", "164") : (isotope,)
    responses = zeros(nrow(mode))
    for i in isotopes
        column = Symbol(signal, "_", i)
        hasproperty(mode, column) || continue
        response = coalesce.(mode[!, column], 0.0)
        responses .= max.(responses, ifelse.(isfinite.(response), response, 0.0))
    end
    return lo .+ (hi - lo) .* (responses ./ max_response)
end

function color_combined_spectrum(band, weight_max::Real)
    return to_miscibility_clr(view(band.weight, :, :, 1), view(band.weight, :, :, 2),
        hue_theme_istp[band.istp[1]], hue_theme_istp[band.istp[2]];
        max = weight_max, chroma_max = 0.06 * weight_max, thres_alpha = 0)
end

function find_ib_spectral_peaks(weight::AbstractMatrix, min_prom::Real = 0)
    isfinite(min_prom) && min_prom >= 0 ||
        throw(ArgumentError("Minimum peak prominence must be finite and nonnegative, got $min_prom"))
    function peaks_at(i)
        peaks = findmaxima(view(weight, i, :))
        return iszero(min_prom) ? peaks.indices : peakproms!(peaks; min = min_prom).indices
    end
    return [CartesianIndex(i, j) for i in axes(weight, 1)
        for j in peaks_at(i)]
end

function collect_ib_peak_dots(band, isotope::AbstractString, min_prom::Real)
    isotopes = isotope == "combined" ? ("162", "164") : (isotope,)
    positions = Point2d[]
    colors = RGBAf[]
    for istp in isotopes
        i = findfirst(==(istp), band.istp)
        indices = find_ib_spectral_peaks(view(band.weight, :, :, i), min_prom)
        color = gen_clrmap_solo(hue_theme_istp[istp])[192]
        for index in indices
            x, y = Tuple(index)
            push!(positions, Point2d(band.ib[x], band.freq[y]))
            push!(colors, color)
        end
    end
    return (; positions, colors)
end

function add_cycle_menu!(controls::GridLayout, row::Integer, label::AbstractString, options)
    Label(controls[row, 1], label; halign = :left)
    prev = Button(controls[row, 2]; label = "←", width = 36)
    menu = Menu(controls[row, 3]; options, tellwidth = false)
    next = Button(controls[row, 4]; label = "→", width = 36)
    on(prev.clicks) do _
        menu.i_selected[] = mod1(menu.i_selected[] - 1, length(options))
    end
    on(next.clicks) do _
        menu.i_selected[] = mod1(menu.i_selected[] + 1, length(options))
    end
    return (; menu, prev, next)
end

function draw_ib_bdg_overlay!(layout, band, tables, max_responses, sector, isotope, show_peaks,
    weight_max, ib_anchor, scale, min_prom)
    signal = lift(b -> overlay_bdg_signal(b.property, b.variant), band; ignore_equal_values = true)
    title = lift(band, sector, isotope) do b, s, i
        label = i == "combined" ? "162Dy + 164Dy" : "$(i)Dy"
        "$(b.label)     |     $label     |     $s"
    end
    linewidth_source = lift(signal) do moment
        isnothing(moment) && return "BdG linewidth · No moment mapped"
        suffix = get(max_responses, moment, 0.0) > BDG_RESPONSE_ZERO_ATOL ? "" : " (minimum width)"
        return "BdG linewidth · $moment$suffix"
    end
    header = GridLayout(layout[1, 1:2])
    Label(header[1, 1], title; fontsize = 17)
    Label(header[2, 1], linewidth_source; fontsize = 14)
    rowgap!(header, 4)
    top = Axis(layout[2, 1]; xaxisposition = :top, xlabel = bdg_a22_axis_label(),
        backgroundcolor = :transparent, xgridvisible = false, ygridvisible = false)
    hideydecorations!(top)
    hidespines!(top, :b, :l, :r)
    for name in keys(interactions(top))
        deactivate_interaction!(top, name)
    end
    ax = Axis(layout[2, 1]; xlabel = rich("IB (A)"), ylabel = "Frequency (Hz)",
        backgroundcolor = :transparent, xgridvisible = false, ygridvisible = false,
        yticks = 0:50:150, yminorticks = IntervalsBetween(5), yminorticksvisible = true)
    hidespines!(ax, :t)
    solo_isotope = lift(i -> i == "combined" ? "162" : i, isotope)
    selected_band = lift(band, solo_isotope) do b, i
        (; b.ib, b.freq, weight = view(b.weight, :, :, findfirst(==(i), b.istp)))
    end
    colormap = lift(i -> gen_clrmap_solo(hue_theme_istp[i]), solo_isotope)
    colorrange = lift(w -> (0.0, w), weight_max)
    b = selected_band[]
    heat = heatmap!(ax, b.ib, b.freq, b.weight;
        colormap, colorrange, visible = lift((i, p) -> i != "combined" && !p, isotope, show_peaks))
    on(selected_band) do selected
        Makie.update!(heat; arg1 = selected.ib, arg2 = selected.freq, arg3 = selected.weight)
    end
    combined_heat = heatmap!(ax, band[].ib, band[].freq, color_combined_spectrum(band[], weight_max[]);
        visible = lift((i, p) -> i == "combined" && !p, isotope, show_peaks))
    onany(band, weight_max) do b, w
        Makie.update!(combined_heat; arg1 = b.ib, arg2 = b.freq, arg3 = color_combined_spectrum(b, w))
    end

    peak_data = lift(collect_ib_peak_dots, band, isotope, min_prom)
    peak_positions = lift(p -> p.positions, peak_data)
    peaks = scatter!(ax, peak_positions[], color = peak_data[].colors, markersize = 7, visible = show_peaks)
    on(peak_data) do p
        Makie.update!(peaks; arg1 = p.positions, color = p.colors)
    end
    on(band; update = true) do selected
        ax.xlabel[] = selected.simulated ? bdg_a22_axis_label() : rich("IB (A)")
        # Makie places the edges of the irregular IB bins halfway between neighboring centers.
        ib = selected.ib
        pad_left = length(ib) > 1 ? (ib[2] - ib[1])/2 : 0.0005
        pad_right = length(ib) > 1 ? (ib[end] - ib[end-1])/2 : 0.0005
        xlims!(ax, first(ib) - pad_left, last(ib) + pad_right)
    end
    ylims!(ax, 0, 120)

    # Simulation bands already store a22/a0 in val_ib.
    calibration = lift(band, ib_anchor, scale; ignore_equal_values = true) do b, anchor, slope
        b.simulated ? (offset = 0.0, slope = 1.0) : (offset = anchor - slope * 99.5, slope = slope)
    end
    onany(ax.finallimits, calibration; update = true) do rect, cal
        lo, hi = minimum(rect)[1], maximum(rect)[1]
        xlims!(top, (lo - cal.offset) / cal.slope, (hi - cal.offset) / cal.slope)
    end
    for (group, table) in tables
        active = lift(==(group), sector)
        for mode in groupby(sort(table, [:branch, :a22_a0]), :branch)
            color = bdg_branch_color(first(mode.branch))
            widths = lift((s, i) -> calc_bdg_linewidths(mode, s, i, max_responses), signal, isotope)
            for part in split_bdg_branch(mode)
                coordinates = Point2d.(part.a22, part.freq)
                if length(coordinates) > 1
                    # A constant-width half segment on each side of the midpoint works in Cairo and GL.
                    coordinates = [point for (p, q) in zip(coordinates, view(coordinates, 2:length(coordinates)))
                        for point in (p, p + (q - p)/2, p + (q - p)/2, q)]
                end
                points = lift(calibration) do cal
                    [Point2d(cal.offset + cal.slope * p[1], p[2]) for p in coordinates]
                end
                if length(part.freq) == 1
                    markersize = lift(w -> 2 + 2 * w[only(part.rows)], widths)
                    scatter!(ax, points; color, visible = active, markersize)
                else
                    linewidth = lift(widths) do w
                        [width for (a, b) in zip(part.rows, first(part.rows)+1:last(part.rows))
                            for width in (w[a], w[a], w[b], w[b])]
                    end
                    linesegments!(ax, points; color, visible = active, linewidth, linecap = :round,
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
    return (; ax, top, heat, combined_heat, peaks, peak_positions)
end

function show_ib_bdg_overlay(dir_band::AbstractString, path_bdg::AbstractString; dir_output = dir_band)
    paths = filter(p -> occursin("_ib_band_", basename(p)) && endswith(p, ".jld2"), readdir(dir_band; join = true))
    isempty(paths) && throw(ArgumentError("No saved IB band files in $dir_band"))
    bands = load_overlay_band.(paths)
    tables = jldopen(path_bdg) do f
        Dict("$s/$sym" => f["$s/$sym"] for s in keys(f) for sym in keys(f[s]))
    end
    max_responses = calc_bdg_response_maxima(tables)
    sectors = sort!(collect(keys(tables)))
    fig = Figure(size = (1020, 800), fontsize = 16, backgroundcolor = :white)
    controls = GridLayout(fig[1, 1])
    ctrl_band = add_cycle_menu!(controls, 1, "IB band file", [(basename(p), i) for (i, p) in pairs(paths)])
    ctrl_sector = add_cycle_menu!(controls, 2, "BdG sector", sectors)
    ctrl_istp = add_cycle_menu!(controls, 3, "Spectrum",
        [("¹⁶²Dy", "162"), ("¹⁶⁴Dy", "164"), ("Combined", "combined")])
    band = lift(i -> bands[i], ctrl_band.menu.selection)
    sector = ctrl_sector.menu.selection
    isotope = ctrl_istp.menu.selection
    ib_min, ib_max = extrema(Iterators.flatten(b.ib for b in bands if !b.simulated); init = (5.325, 5.326))
    sliders = SliderGrid(fig[2, 1],
        (label = "Heatmap weight maximum", range = 0.5:0.05:4.5, startvalue = 1.0, format = "{:.2f}"),
        (label = "IB at 99.5 a₀ (A)", range = ib_min:0.00005:ib_max, startvalue = 5.326, format = format_overlay_number),
        (label = "Scale (A/a₀)", range = 0.0001:0.00001:0.005, startvalue = 0.0027, format = format_overlay_number),
        (label = "Minimum peak prominence", range = 0.0:0.01:2.0, startvalue = 0.0, format = "{:.2f}"))
    weight_max, ib_anchor, scale, min_prom = [slider.value for slider in sliders.sliders]
    plot_layout = GridLayout(fig[3, 1])
    footer = GridLayout(fig[4, 1])
    toggle_peaks = Toggle(footer[1, 1]; active = false)
    Label(footer[1, 2], "Peak dots")
    plot = draw_ib_bdg_overlay!(plot_layout, band, tables, max_responses, sector, isotope, toggle_peaks.active,
        weight_max, ib_anchor, scale, min_prom)
    button = Button(footer[1, 3]; label = "Save SVG")
    status = Label(footer[1, 4], ""; halign = :left, tellwidth = false, fontsize = 13)
    last_save = Ref("")
    on(button.clicks) do _
        try
            b, group = band[], sector[]
            out = Figure(size = (960, 595), fontsize = 16, backgroundcolor = :transparent)
            # Freeze the selected data, calibration and zoom for the export.
            view = draw_ib_bdg_overlay!(GridLayout(out[1, 1]), Observable(b),
                Dict(group => tables[group]), max_responses, Observable(group), Observable(isotope[]),
                Observable(toggle_peaks.active[]), Observable(weight_max[]), Observable(ib_anchor[]),
                Observable(scale[]), Observable(min_prom[]))
            limits!(view.ax, plot.ax.finallimits[])
            Label(out[2, 1], label_overlay_calibration(b.simulated, ib_anchor[], scale[]);
                halign = :right, fontsize = 13, tellwidth = false)
            rowgap!(out.layout, 8)
            stamp = Dates.format(now(), "yyyymmdd_HHMMSS_sss")
            mode = toggle_peaks.active[] ? "peaks" : "heatmap"
            spectrum = isotope[] == "combined" ? "combined" : "Dy$(isotope[])"
            filename = "$(splitext(basename(b.path))[1])__$(replace(group, "/" => "__"))__$(spectrum)__$(mode)__$stamp.svg"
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
    return (; fig, screen, plot, bands, tables, ctrl_band, ctrl_sector, ctrl_istp,
        menu_band = ctrl_band.menu, menu_sector = ctrl_sector.menu,
        toggle_peaks, sliders, button, last_save)
end

dir_ib_overlay = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\AnlzRoutine\[12.04].107.DynRangeSel.[←100,103]"
path_bdg_overlay = raw"C:\Users\ky\OneDrive\Source Shared\DyGist\Data\Excitations\Simulations\06.[2026.11.21].BdG\bdg_modes_signal_observable.jld2"
ib_bdg_viewer = show_ib_bdg_overlay(dir_ib_overlay, path_bdg_overlay)
if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    wait(ib_bdg_viewer.screen)
end
