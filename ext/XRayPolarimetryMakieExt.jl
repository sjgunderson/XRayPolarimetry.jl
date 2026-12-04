module XRayPolarimetryMakieExt

import Makie
import XRayPolarimetry as XP

const DETECTOR_COLORS = (:royalblue, :darkorange, :seagreen)

function XP._render_stokes(series::AbstractVector; errorbars, residuals, xaxis)
    components = [stokes for stokes in XP.STOKES if any(c -> c.stokes === stokes, series)]
    columns = residuals ? 2 : 1
    figure = Makie.Figure(size=(residuals ? 1050 : 760, 220 * length(components) + 50))
    axes = Makie.Axis[]
    coordinate_label = xaxis === :wavelength ? "Wavelength (Å)" : "Energy (keV)"

    for (row, stokes) in enumerate(components)
        curves = filter(c -> c.stokes === stokes, series)
        units = first(curves).units
        all(c -> c.units == units, curves) ||
            throw(ArgumentError("Use common data units for the Stokes $stokes panel."))
        last_row = row == length(components)
        xlabel = last_row ? coordinate_label : ""
        axis = Makie.Axis(figure[row, 1]; xlabel, ylabel="$stokes ($units)")
        push!(axes, axis)
        stokes !== :I && Makie.hlines!(axis, [0.0]; color=:gray, linestyle=:dash)

        residual_axis = if residuals
            ax = Makie.Axis(figure[row, 2]; xlabel, ylabel="$stokes residual (σ)")
            Makie.hlines!(ax, [0.0]; color=:gray, linestyle=:dash)
            push!(axes, ax)
            ax
        end

        for curve in curves
            color = DETECTOR_COLORS[curve.detector]
            if errorbars
                Makie.errorbars!(axis, curve.x, curve.observed, curve.error; color=(color, 0.55))
            end
            Makie.scatter!(axis, curve.x, curve.observed; color, markersize=5)
            if !isnothing(curve.model)
                edges = collect(Iterators.flatten(zip(curve.low, curve.high)))
                levels = repeat(curve.model; inner=2)
                Makie.linesegments!(axis, edges, levels; color, linewidth=2)
            end
            if residuals
                values = (curve.observed .- curve.model) ./ curve.error
                Makie.scatter!(residual_axis, curve.x, values; color, markersize=5)
            end
        end

        if !last_row
            Makie.hidexdecorations!(axis; grid=false, ticks=false)
            residuals && Makie.hidexdecorations!(residual_axis; grid=false, ticks=false)
        end
    end

    length(axes) > 1 && Makie.linkxaxes!(axes...)
    detectors = sort!(unique([c.detector for c in series]))
    markers = [Makie.MarkerElement(color=DETECTOR_COLORS[d], marker=:circle, markersize=8)
               for d in detectors]
    Makie.Legend(figure[0, 1:columns], markers, ["DU$d" for d in detectors];
                 orientation=:horizontal, tellwidth=false, framevisible=false)
    return figure
end

end
