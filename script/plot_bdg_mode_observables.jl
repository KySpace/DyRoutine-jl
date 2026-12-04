include(joinpath(@__DIR__, "..", "src", "isotope_palette.jl"))

const BDG_PROFILE_WIDTH = 432
const BDG_PROFILE_HEIGHT = 144
const BDG_PROFILE_XLIMS = (89.5, 110.5)
const BDG_PROFILE_XTICKS = 90:5:110
const BDG_PARITY_LABELS = (
    "even_x_even_y" => "Even x / even y",
    "odd_x_even_y" => "Odd x / even y",
    "even_x_odd_y" => "Even x / odd y",
    "odd_x_odd_y" => "Odd x / odd y",
)

function color_bdg_profile(q::AbstractVector, profile::AbstractMatrix,
    palette::AbstractVector, muted::AbstractVector, masks::Union{AbstractMatrix, Nothing})
    maximum_profile = max(maximum(profile), eps(Float64))
    return [
        begin
            strength = clamp(profile[j, i] / maximum_profile, 0, 1)
            if isnothing(masks)
                colors = palette
            else
                strength = clamp(1 + log10(max(strength, 1e-3))/3, 0, 1)
                colors = masks[1, i] <= q[j] <= masks[2, i] ? palette : muted
            end
            colors[1 + round(Int, strength * (length(colors) - 1))]
        end
        for i in axes(profile, 2), j in eachindex(q)
    ]
end

function draw_bdg_profile!(position, a22::AbstractVector, coord::AbstractVector, profile::AbstractMatrix,
    guide::AbstractMatrix, guide_ground::AbstractMatrix, spec::NamedTuple, palette::AbstractVector, muted::AbstractVector;
    masks::Union{AbstractMatrix, Nothing} = nothing)
    axis = Axis(position; width = BDG_PROFILE_WIDTH, height = BDG_PROFILE_HEIGHT,
        ylabel = spec.label, yticks = spec.ticks, xticks = BDG_PROFILE_XTICKS,
        xgridvisible = false, ygridvisible = false)
    hidexdecorations!(axis)
    edges = [first(BDG_PROFILE_XLIMS); (a22[2:end] .+ a22[1:end-1]) ./ 2; last(BDG_PROFILE_XLIMS)]
    colors = color_bdg_profile(coord, profile, palette, muted, masks)
    heatmap!(axis, edges, coord, colors; rasterize = 2)
    draw_bdg_moment_guides!(axis, a22, guide, :springgreen3, :mediumspringgreen, :solid)
    draw_bdg_moment_guides!(axis, a22, guide_ground, :gold2, :gold2, :dash)
    xlims!(axis, BDG_PROFILE_XLIMS...)
    ylims!(axis, spec.limits...)
    return axis
end

function draw_bdg_moment_guides!(axis, a22::AbstractVector, guide::AbstractMatrix, center_color, bounds_color, linestyle)
    centre = view(guide, 1, :)
    width = sqrt.(max.(view(guide, 2, :), 0))
    lines!(axis, a22, centre; color = center_color, linewidth = 2, linestyle)
    lines!(axis, a22, centre .- width; color = (bounds_color, 0.68), linewidth = 1.2, linestyle)
    lines!(axis, a22, centre .+ width; color = (bounds_color, 0.68), linewidth = 1.2, linestyle)
end

function draw_bdg_weight!(position, modes::AbstractDataFrame, isotope::Integer, max_weight::Real, color)
    axis = Axis(position; width = BDG_PROFILE_WIDTH, height = 44, ylabel = "fM0 response",
        xlabel = bdg_a22_axis_label(), xticks = BDG_PROFILE_XTICKS, yticks = [0, max_weight],
        ytickformat = ticks -> [iszero(tick) ? "0" : @sprintf("%.2g", tick) for tick in ticks],
        xgridvisible = false, ygridvisible = false)
    weights = modes[!, Symbol("fM0_", isotope)]
    lines!(axis, modes.a22_a0, weights; color, linewidth = 1.7)
    ids_mode_only = findall(==("mode"), modes[!, Symbol("sidepeak_source_", isotope)])
    if !isempty(ids_mode_only)
        scatter!(axis, modes.a22_a0[ids_mode_only], weights[ids_mode_only]; color = :springgreen3, markersize = 6)
    end
    xlims!(axis, BDG_PROFILE_XLIMS...)
    ylims!(axis, 0, 1.05 * max_weight)
    return axis
end

function draw_bdg_profile_frequency!(position, modes::AbstractDataFrame, max_frequency::Real)
    axis = Axis(position; width = 370, height = 126, title = "Mode frequency", ylabel = "Hz",
        xlabel = bdg_a22_axis_label(), xticks = BDG_PROFILE_XTICKS, yticks = 0:max_frequency/2:max_frequency,
        xgridvisible = false, ygridcolor = (:gray70, 0.4))
    color = bdg_branch_color(first(modes.branch))
    for part in split_bdg_branch(modes)
        lines!(axis, part.a22, part.freq; color, linewidth = 1.5, linestyle = part.dashed ? :dash : :solid)
    end
    freq = ifelse.(modes.mode_stability .== "imaginary", abs.(modes.frequency_imag_hz), modes.frequency_real_hz)
    colors = ifelse.(modes.continuity_confident, color, RGBAf(1, 1, 1, 1))
    scatter!(axis, modes.a22_a0, freq; color = colors, strokecolor = color, markersize = 5, strokewidth = 0.8)
    xlims!(axis, BDG_PROFILE_XLIMS...)
    ylims!(axis, 0, max_frequency)
    return axis
end

function draw_bdg_snapshots!(layout, data::NamedTuple, ids::AbstractVector{<:Integer}, colormaps::Tuple, mode_colormap)
    (; a22_ground, a22_mode, ground, mode) = data.samples
    ids_mode = map(a -> only(i for i in ids if data.modes.a22_a0[i] == a), a22_mode)
    xlims = (-12, 12)
    ylims = (-4, 4)
    ix = searchsortedfirst(data.x, xlims[1])-1:searchsortedlast(data.x, xlims[2])+1
    iy = searchsortedfirst(data.y, ylims[1])-1:searchsortedlast(data.y, ylims[2])+1
    x, y = data.x[ix], data.y[iy]
    Label(layout[2, 2:6], "x–y column density at a₂₂/a₀"; fontsize = 14, font = :bold)
    for j in eachindex(a22_ground)
        a, b = a22_ground[j], a22_mode[j]
        label = a == b ? @sprintf("%g", a) : @sprintf("%g GS / %g mode", a, b)
        Label(layout[3, j+1], label; fontsize = 11)
    end
    for (k, isotope) in pairs(BDG_OBSERVABLE_ISOTOPES)
        densities = map(a -> view(ground[a], ix, iy, k), a22_ground)
        responses = map(i -> view(mode[i], ix, iy, k), ids_mode)
        max_density = max(eps(Float64), maximum(maximum, densities))
        max_response = max(eps(Float64), maximum(r -> maximum(abs, r), responses))
        rows = (
            ("Dy$isotope GS", densities, first(colormaps[k]), (0.0, max_density)),
            ("Dy$isotope mode", responses, mode_colormap, (-max_response, max_response)),
        )
        for (r, (label, images, colormap, colorrange)) in pairs(rows)
            i = 3 + 2 * (k-1) + r
            Label(layout[i, 1], label; fontsize = 11, halign = :right)
            for (j, image) in pairs(images)
                axis = Axis(layout[i, j+1]; width = 108, height = 36)
                hidedecorations!(axis)
                heatmap!(axis, x, y, image; colormap, colorrange, rasterize = 2)
                xlims!(axis, xlims...)
                ylims!(axis, ylims...)
            end
        end
    end
    rowgap!(layout, 7)
    colgap!(layout, 5)
end

function draw_bdg_profile_branch!(layout, data::NamedTuple, ids::AbstractVector{<:Integer},
    parity::AbstractString, max_frequency::Real, colormaps::Tuple, mode_colormap)
    modes = view(data.modes, ids, :)
    a22 = modes.a22_a0
    Label(layout[1, 1:3], "$(parity)  |  Branch $(@sprintf("%02d", first(modes.branch)))";
        fontsize = 19, font = :bold, halign = :left)
    profiles = (
        (data.x, data.profile_x, data.guide_x, data.guide_ground_x,
            (label = "x (μm)", limits = (-12, 12), ticks = [-12, 0, 12])),
        (data.y, data.profile_y, data.guide_y, data.guide_ground_y,
            (label = "y (μm)", limits = (-4, 4), ticks = [-4, 0, 4])),
        (data.q, data.profile_q, data.guide_q, data.guide_ground_q,
            (label = "qₓ (cycles/μm)", limits = (0, 0.60), ticks = [0, 0.3, 0.6])),
    )
    max_weight = max(maximum(modes.fM0_162), maximum(modes.fM0_164), eps(Float64))
    for (j, isotope) in pairs(BDG_OBSERVABLE_ISOTOPES)
        palette, muted = colormaps[j]
        Label(layout[2, j], "Dy$isotope"; fontsize = 15, font = :bold, color = palette[190])
        for (i, (coord, profile, guide, guide_ground, spec)) in pairs(profiles)
            masks = i == 3 ? view(data.mask_q, :, j, ids) : nothing
            draw_bdg_profile!(layout[i+2, j], a22, coord, view(profile, :, j, ids),
                view(guide, :, j, ids), view(guide_ground, :, j, ids), spec, palette, muted; masks)
        end
        draw_bdg_weight!(layout[6, j], modes, isotope, max_weight, palette[225])
    end
    detail = GridLayout(layout[3:6, 3])
    draw_bdg_profile_frequency!(detail[1, 2:6], modes, max_frequency)
    draw_bdg_snapshots!(detail, data, ids, colormaps, mode_colormap)
    rowgap!(layout, 16)
    colgap!(layout, 16)
end

function plot_bdg_mode_observables(data::NamedTuple)
    CairoMakie.activate!()
    fig = Figure(size = (1200, 12000), fontsize = 12, figure_padding = 24, backgroundcolor = :white)
    Label(fig[1, 1], "BdG mode observable profiles"; fontsize = 28, font = :bold, halign = :left)
    Label(fig[2, 1], @sprintf("GS + probe heatmaps (%.0f%% of peak density). Green solid guides show GS + probe. Yellow dashed guides show GS. Each shows M1 and M1 ± √M2.",
        100 * data.config.probe_fraction); fontsize = 13, halign = :left)
    Label(fig[3, 1], @sprintf("Fourier masks must cover %.2g cycles/μm. Color is logarithmic and muted outside the mask. Dashed frequency segments touch imaginary modes. Open markers flag uncertain tracking.",
        data.config.required_mask_q); fontsize = 13, halign = :left)
    Label(fig[4, 1], "Snapshots span x = ±12 μm and y = ±4 μm. Signed mode snapshots show the scaled probe (green positive, magenta negative). Each row shares its color scale.";
        fontsize = 13, halign = :left)
    max_frequency = ceil(maximum(abs, data.modes.plot_frequency_hz) / 20) * 20
    colormaps = map(BDG_OBSERVABLE_ISOTOPES) do isotope
        hue = hue_theme_istp[string(isotope)]
        (gen_clrmap_solo(hue), gen_clrmap_solo(hue; chroma_scale = 0.15))
    end
    mode_colormap = gen_clrmap_posneg(145.0, 345.0)
    row = 5
    for (sector, parity) in BDG_PARITY_LABELS
        ids_sector = findall(==(sector), data.modes.symmetry_sector)
        for branch in groupby(view(data.modes, ids_sector, :), :branch; sort = true)
            ids = sort(parentindices(branch)[1]; by = i -> data.modes.a22_a0[i])
            draw_bdg_profile_branch!(GridLayout(fig[row, 1]), data, ids, parity, max_frequency, colormaps, mode_colormap)
            row += 1
        end
    end
    rowgap!(fig.layout, 13)
    resize_to_layout!(fig)
    return fig
end
