using FFTW
using NPZ: npzread
using NumericalIntegration: integrate
using Statistics: mean

const BDG_OBSERVABLES = (:xM1, :xM2, :yM1, :yM2, :fM0, :fM1, :fM2)
const BDG_OBSERVABLE_ISOTOPES = (162, 164)
const BDG_FOURIER_CONFIG = (psf_sigma = 0.538, min_peak_q = 0.05, max_peak_q = 0.50,
    min_prominence = 0.002, required_mask_q = 0.30, padding_x = 8, probe_fraction = 0.10)

function read_bdg_column_density(path::AbstractString, member::AbstractString)
    data = npzread(path, (member, "x_um", "y_um"))
    return (; density = permutedims(data[member], (2, 3, 1)), x = data["x_um"], y = data["y_um"])
end

function real_bdg_density(delta::AbstractArray{<:Complex})
    pivot = argmax(abs, delta)
    iszero(pivot) && return real.(delta)
    phased = delta .* cis(-angle(pivot))
    maximum(v -> abs(imag(v)), phased) <= 1e-5 * abs(pivot) ||
        throw(ArgumentError("BdG density mode requires more than one real quadrature"))
    return real.(phased)
end

function bdg_density_moments(profile::AbstractVector, coord::AbstractVector)
    mass = sum(profile)
    centre = sum(profile .* coord) / mass
    variance = sum(profile .* (coord .- centre).^2) / mass
    return (; centre, variance)
end

function bdg_real_responses(ground::AbstractVector, delta::AbstractVector, coord::AbstractVector)
    (; centre, variance) = bdg_density_moments(ground, coord)
    centred = coord .- centre
    mass = sum(ground)
    return (sum(delta .* centred) / mass, sum(delta .* (centred.^2 .- variance)) / mass)
end

function setup_bdg_fourier(x::AbstractVector, y::AbstractVector, config::NamedTuple)
    dx, dy = mean(diff(x)), mean(diff(y))
    nx_pad = length(x) * config.padding_x
    buffer = zeros(nx_pad, length(y), length(BDG_OBSERVABLE_ISOTOPES))
    plan = plan_rfft(buffer, (1, 2); flags = FFTW.ESTIMATE)
    q = range(0.0; step = 1 / (nx_pad * dx), length = fld(nx_pad, 2) + 1)
    qy = reshape(collect(fftfreq(length(y), 1 / dy)), 1, :)
    transfer = @. dx * dy * exp(-2 * (pi * config.psf_sigma)^2 * (q^2 + qy^2))
    return (; q, dqy = 1 / (length(y) * dy), buffer, plan, transfer)
end

function transform_bdg_density(density::AbstractArray{<:Real, 3}, ft::NamedTuple)
    ft.buffer[1:size(density, 1), :, :] .= density
    return (ft.plan * ft.buffer) .* ft.transfer
end

function axial_bdg_fourier(spectrum::AbstractArray{<:Complex, 3}, ft::NamedTuple)
    axial = dropdims(sum(abs, spectrum; dims = 2); dims = 2) .* ft.dqy
    # The positive half of the spectrum carries half of its full integral.
    return axial ./ [2 * integrate(ft.q, v) for v in eachcol(axial)]'
end

function find_bdg_sidepeaks(q::AbstractVector, profile::AbstractVector, config::NamedTuple)
    inner = 2:length(profile)-1
    minima = filter(i -> profile[i] <= profile[i-1] && profile[i] < profile[i+1], inner)
    peaks = NamedTuple[]
    for i in inner
        config.min_peak_q < q[i] <= config.max_peak_q || continue
        profile[i] > profile[i-1] && profile[i] >= profile[i+1] || continue
        j = searchsortedfirst(minima, i)
        j > 1 || continue
        lo = minima[j-1]
        hi = if j <= length(minima)
            minima[j]
        else
            floor = max(profile[lo], last(profile))
            limit = floor + 0.01 * (profile[i] - floor)
            index = findnext(<=(limit), profile, i + 1)
            isnothing(index) ? lastindex(profile) : index
        end
        prominence = profile[i] - max(profile[lo], profile[hi])
        prominence >= config.min_prominence * first(profile) &&
            push!(peaks, (; index = i, mask = lo:hi, prominence))
    end
    return sort!(peaks; by = p -> p.prominence, rev = true)
end

function bdg_band_moments(q::AbstractVector, profile::AbstractVector)
    weight = integrate(q, profile)
    centre = integrate(q, profile .* q) / weight
    return (weight, centre, integrate(q, profile .* (q .- centre).^2) / weight)
end

function bdg_sideband_response(q::AbstractVector, ground::AbstractVector, excited::AbstractVector,
    amplitude::Real, config::NamedTuple, ground_peaks::AbstractVector)
    excited_peaks = find_bdg_sidepeaks(q, excited, config)
    rejected = (; response = (0.0, NaN, NaN), bounds = (NaN, NaN), guide = (NaN, NaN),
        ground_guide = (NaN, NaN), source = "rejected")
    mode_only = isempty(ground_peaks)
    if mode_only
        isempty(excited_peaks) && return rejected
        mask = first(excited_peaks).mask
    else
        mask = first(ground_peaks).mask
        any(p -> first(mask) < p.index < last(mask), excited_peaks) || return rejected
    end

    bounds = (q[first(mask)], q[last(mask)])
    # Reject only after choosing the original mask so the target cannot change peak selection.
    first(bounds) <= config.required_mask_q <= last(bounds) || return rejected
    q_mask = q[mask]
    excited_moments = bdg_band_moments(q_mask, view(excited, mask))
    if mode_only
        weight = abs(excited_moments[1] - integrate(q_mask, view(ground, mask))) / amplitude
        return (; response = (weight, 0.0, 0.0), bounds, guide = (NaN, NaN),
            ground_guide = (NaN, NaN), source = "mode")
    end
    ground_moments = bdg_band_moments(q_mask, view(ground, mask))
    return (; response = abs.(excited_moments .- ground_moments) ./ amplitude, bounds,
        guide = excited_moments[2:end], ground_guide = ground_moments[2:end], source = "ground")
end
