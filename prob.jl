
include( "args.jl" )

using StatsBase
using Distributions

function entropy(p::defFloat)::defFloat
    q = 1.0 - p
    return -(p*log2( p ) + q*log2( q ))
end

function entropy(p::Vector{defFloat})::defFloat
    # Leverage access probability mass into a "world" node.
    P = [p; 1.0 - sum( p )]

    # Return the entropy.
    i = 0.0 .< P
    return -sum( P[i].*log2.( P[i] ) )
end

function entropy(p::Vector{defFloat}, i::defInt)::defFloat
    # Extract the cumulative entropy score.
    H = entropy( p )

    # Compute the proportion attributed to bin i.
    h = -p[i]*log2( p[i] )

    # Return the partial entropy score.
    return h/H
end

function kld(p::Vector{defFloat}, q::Vector{defFloat})::defFloat
    # Make vectors equal length.
    Np = length( p );  Nq = length( q )
    p̂ = Np < Nq ? [p;zeros( Nq-Np )] : p;  p̂ = p̂./sum( p̂ )
    q̂ = Nq < Np ? [q;zeros( Np-Nq )] : q;  q̂ = q̂./sum( q̂ )

    # Compute the Kullback-Leibler distance.
    i = (0.0 .< p̂) .&  (0.0 .< q̂)
    return sum( p̂[i].*log10.( p̂[i]./q̂[i] ) )
end

function jsd(p::Vector{defFloat}, q::Vector{defFloat})::defFloat
    # Make vectors equal length.
    Np = length( p );  Nq = length( q )
    p̂ = Np < Nq ? [p;zeros( Nq-Np )] : p
    q̂ = Nq < Np ? [q;zeros( Np-Nq )] : q

    # Compute the Jenson-Shannon divergence.
    m = 1/2*(p̂ .+ q̂)
    return (kld( p̂, m ) + kld( q̂, m ))/2
end

println( "Loaded prob.jl class file." )
