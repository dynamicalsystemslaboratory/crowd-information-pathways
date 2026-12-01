
include( "args.jl" )

using Plots
using LaTeXStrings

# ------------ Helper Functions to Visualize Simulation ------------- #
@userplot AgentSim
@recipe function f(as::AgentSim)
    # Unpack data.
    L, t, xdata, ydata, θdata = as.args

    # Set plot variables.
    seriestype := :scatter
    aspect_ratio := 1
    markersize := 2

    # Color by state.
    color := :gray

    # Plot settings.
    xlims := (0,L)
    ylims := (0,L)
    size := (300,300)
    legend := false

    title := latexstring( "t=$(round( defInt, Δt*t ))" )
    titlealign := :left

    dpi := 100

    # Agent positions.
    @series begin
        seriestype := :scatter
        color := :gray
        xdata[t,:], ydata[t,:]
    end

    # Heading vectors.
    scale = 0.05L   # adjust arrow length

    @series begin
        seriestype := :quiver
        color := :black
        quiver := (scale .* cos.(θdata[t,:]),
                   scale .* sin.(θdata[t,:]))
        xdata[t,:], ydata[t,:]
    end
end

function creategif(L, tlist, xdata, ydata, θdata; T=length( tlist ), step=1, every=1)
    return @animate for t in tlist[1:step:T]
        agentsim(L, t, xdata, ydata, θdata)
    end every every
end

println( "Loaded visual.jl class file." )
