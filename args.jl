
const defFloat = Float64
const defInt = Int64

using Plots
using Measures
using LaTeXStrings

using CSV
using DataFrames

using StatsBase
using StatsPlots
using HypothesisTests
using MixedModels
using CategoricalArrays

using DSP
using DelimitedFiles

using ProgressMeter

const vecsum = cumsum

# Predetermined file folders.
# For saving figures.
figurefolder = "~/Documents/papers/crowd-network/figures/"

# Colors and linestyles for statistical plots.
boxcolors = [:white, :gray]
colorlist = [:plum, :mediumslateblue]
linelist = [:solid, :dot]

# Define a custom color palette and figure defaults.
colormap = cgrad( [:gray10, :mediumpurple, :plum, :lavenderblush] )
default(
    guidefont=font(10, "Computer Modern"),
    tickfont=font(10, "Computer Modern"),
    legendfont=font(10, "Computer Modern"),
    titlefont=font(10, "Computer Modern"),
    palette=colorlist, cmap=colormap,
    xformatter=:plain, yformatter=:plain, dpi=100,
    # cmap=cgrad( :ice, [1, 2]./3, rev=true )
    # left_margin=5pt, right_margin=5pt, bottom_margin=5pt, top_margin=5pt,
)

function createfolder(folder::String)::String
    if ~isdir( folder )
        mkdir( folder )
    end
    return folder
end

function expfolder(group::String; drive::String="napoli-fast/")::Tuple{String,String}
    user = ENV["USER"]
    home = "/media/"*user*"/"*drive*"crowd-network-data/"
    return home, home*group*"/"
end

function saveplot(plt, filename::String; background=:transparent, args...)
    plot!( plt; background=background, legend_background_color=:white, args... )
    savefig( plt,  filename )
    plot!( plt; background=:white )
    return plt
end

function rotz(θ::defFloat)::Matrix{defFloat}
    return [cos( θ ) -sin( θ ); sin( θ ) cos( θ )]
end

function plotsignificance!(plt, p::defFloat,
    x::Vector{defFloat}, y::defFloat, δy::defFloat; p0::defFloat=0.05, args...)
    # If not significant, skip.
    p0 < p && return plt

    # If significant, build significance indicator at the specified height.
    z = [[x[1], x[1], x[2], x[2]],[y*(1.0 - δy), y, y, y*(1.0 - δy)]]

    # Plot the significance indicator.
    plot!( plt, z[1], z[2]; args... )

    # Add annotation.
    label = text( p > 0.01 ? "*" : (p > 0.001 ? "**" : "***"), "Computer Modern", 10, :center )
    annotate!( plt, (x[1] + x[2])/2, y*(1.0 + δy), label )

    # Return the plot variable.
    return plt
end

jitter(σ, N) = σ*randn( N );
