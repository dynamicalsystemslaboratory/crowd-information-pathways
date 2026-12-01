
include( "../four/power.jl" )
include( "args.jl" )

using StatsBase

# Helper to integrate position data.
function patchintegrate(x0::defFloat, v::Vector{defFloat}, δt::defFloat; ι::BitVector=trues( length( v ) ), verbose::Bool=false)
    # Initialize position vector.
    T = length( v )
    x = Vector{defFloat}( undef, T )

    # Initial position and velocity.
    v̂ = v[1]
    x[1] = x0

    # Iterate through time series.
    n = 0
    for t ∈ 2:T
        if ι[t-1]
            v̂ = v[t-1]
        else
            n += 1
        end
        x[t] = x[t-1] + δt*v̂
    end

    # Return the patched position vector.
    return verbose ? (n, x) : x
end

# Helper functions for computing smoothing window.
function snr(xlist::Vector{defFloat}, x̂list::Vector{defFloat})::defFloat
    snr1 = var( x̂list )
    snr2 = var( xlist .- x̂list )
    return snr1/(snr1 + snr2)
end

# Simple moving average.
function sma(xlist::Vector{defFloat}, w::Int; T::defInt=length( xlist ))::Vector{defFloat}
    pad = div(w, 2)
    return [mean( xlist[max( 1, i - pad ):min( T, i + pad )] ) for i ∈ 1:T]
end

# Gaussian moving average.
function gma(xlist::Vector{defFloat}, σ::defFloat; T::defInt=length( xlist ))
    # Initialize loop variables.
    tlist = 1:T
    x̂list = Vector{defFloat}( undef, T )

    # Compute moving average at each step.
    for t ∈ tlist
        # Compute the weights per-point.
        ωlist = exp.( -(1/2)*((t .- tlist)./σ).^2.0 )

        # Compute the weighted average.
        x̂list[t] = sum( xlist.*ωlist )/sum( ωlist )
    end

    # Return the applied filter.
    return x̂list
end

# Lowpass filter.
function lowpass(xlist::Vector{defFloat}, σ::defFloat; verbose::Bool=false)
    # Extract the mean of the time series and a stand-in for time.
    x̄ = mean( xlist )
    tlist = collect( 1.0:length( xlist ) )

    # Compute the Fourier transforms.
    F = ComplexFourier( dft!( Fourier( tlist, xlist .- x̄ ) ) )

    # Extract the frequency and amplitudes.
    ω = F.ω;  C = F.C

    # Compute the Gaussian low-pass filter.
    H = exp.( -(1/2).*(σ.*ω).^2 )

    # Build the filtered Fourier transform variable.
    F̂ = copy( F; C=H.*C )

    # Return the filtered solution.
    x̂list = real.( solve( F̂; X=tlist ) ) .+ x̄
    return verbose ? (F̂, x̂list) : x̂list
end

# Notched filter.
function notch(xlist::Vector{defFloat}, σ::defFloat; verbose::Bool=false)
    # Extract the mean of the time series and a stand-in for time.
    x̄ = mean( xlist )
    tlist = collect( 1.0:length( xlist ) )

    # Compute the Fourier transforms.
    F = ComplexFourier( dft!( Fourier( collect( tlist ), xlist .- x̄ ) ) )

    # Compute the signal's power spectrum.
    P = PowerSpectrum( F )
    ωmax = max( P ) < tlist[end] ? max( P ) : mean( P )
    # Default frequency used for numerical stability.

    # Extract the frequency and amplitudes.
    ω = F.ω;  C = F.C

    # Compute the Gaussian notch.
    depth = 1.0#1 - exp( -σ )
    H = (1 .- depth.*exp.( -(1/2).*(( ω .- ωmax )./σ).^2 )).*(1 .- depth.*exp.( -(1/2).*(( ω .+ ωmax )./σ).^2 ))

    # Build the filtered Fourier transform variable.
    F̂ = copy( F; C=H.*C )

    # Return the filtered solution.
    x̂list = real.( solve( F̂; X=collect( tlist ) ) ) .+ x̄
    return verbose ? (F̂, x̂list) : x̂list
end

# Helper function for reconstructing the time series.
function reconstruct(δt::defFloat, xlist::Vector{defFloat}, σlow::defFloat, σnch::defFloat; t0::AbstractArray{defInt}=[1])::Vector{defFloat}
    # Apply the lowpass filter to the time series.
    ylist = lowpass( xlist, σlow )

    # Compute the derivative of the time series.
    T = length( xlist )
    δylist = (last( ylist, T-2 ) .- first( ylist, T-2 ))./2δt

    # Apply the notched filter to the difference time series.
    δzlist = notch( δylist, σnch )

    # Reintegrate the time series.
    x0 = mean( xlist[t0] )
    return x0 .+ vecsum( δzlist ).*δt
end

# Notched low-pass combination filter.
function nlp(xlist::Vector{defFloat}, σ1::defFloat, σ2::defFloat; verbose::Bool=false)
    # Extract the mean of the time series and a stand-in for time.
    x̄ = mean( xlist )
    tlist = collect( 1.0:length( xlist ) )

    # Compute the Fourier transforms.
    F = ComplexFourier( dft!( Fourier( tlist, xlist .- x̄ ) ) )

    # Compute the signal's power spectrum.
    P = PowerSpectrum( F )
    ωmax = max( P ) < tlist[end] ? max( P ) : mean( P )
    # Default frequency used for numerical stability.

    # Extract the frequency and amplitudes.
    ω = F.ω;  C = F.C

    # Compute the Gaussian notch.
    klist = [1/2, 1, 2, 3]
    Hlist = [
        ((1 .- exp.( -(1/2).*(( ω .- k*ωmax )./σ1).^2 ))
        .*(1 .- exp.( -(1/2).*(( ω .+ k*ωmax )./σ1).^2 )))
        for k ∈ klist]
    H1 = reduce( .*, Hlist )

    # Compute the Gaussian low-pass filter.
    H2 = exp.( -(1/2).*(σ2.*ω).^2 )

    # Build the filtered Fourier transform variable.
    F̂ = copy( F; C=H1.*H2.*C )

    # Return the filtered solution.
    x̂list = real.( solve( F̂; X=tlist ) ) .+ x̄
    return verbose ? (F̂, x̂list) : x̂list
end

# Hill function (used to select the best smoothing window).
function hill(x::defFloat; x0::defFloat=1.0, w::defFloat=10.0, α::defFloat=1.0)::defFloat
    return x0/(1.0 + (x/w)^α)
end

# Calibrate the Hill function.
function fithill(θ0::Vector{defFloat}, xlist::AbstractVector{<:Real}, ylist::Vector{defFloat})::Vector{defFloat}
    cost(θ̂::Vector{defFloat})::defFloat = sum(
        (ylist .- hill.( xlist; x0=(length( θ̂ ) < 3 ? 1.0 : 10.0^θ̂[3]), w=10.0^θ̂[1], α=10.0^θ̂[2] ) ).^2 )
    return optimize( cost, log10.( θ0 ) ).minimizer
end

println( "Loaded proc.jl class file." )
