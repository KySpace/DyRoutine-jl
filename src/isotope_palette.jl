using CairoMakie: RGBAf
using Colors: Oklch

hue_theme_istp = Dict("162" => 11.0, "164" => 250.0)

function gen_clrmap_solo(hue; thres_alpha=0.0, alpha_base=1.0, chroma_scale=1.0)
    return [
        begin
            alpha = thres_alpha <= 0 || abs(t) > thres_alpha ?
                    1.0 :
                    clamp(abs(t) / thres_alpha * (1 - alpha_base) + alpha_base, 0, 1)
            RGBAf(Oklch(1 - 0.8 * t, 0.24 * t * chroma_scale, hue), alpha)
        end
        for t in range(0, 1; length=256)
    ]
end

function gen_clrmap_posneg(hue_pos, hue_neg)
    return [RGBAf(Oklch(1 - abs(t), 0.24 * abs(t), t > 0 ? hue_pos : hue_neg))
        for t in range(-1, 1; length=256)]
end
