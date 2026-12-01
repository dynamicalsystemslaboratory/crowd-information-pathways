
include( "prob.jl" )

using Graphs

function paths!(A::BitMatrix, i::defInt, α::Set{defInt}; j::defInt=0)::Vector{Vector{defInt}}
    # Check if the search has reached the target.
    target = j > 0
    target && i == j && return [[i]]

    # Failure: Entered a cycle.
    i ∈ α && return Vector{Vector{defInt}}()
    push!( α, i )

    # Failure: Reached leaf before reaching target node j.
    J = filter( k -> !(k ∈ α), findall( A[i,:] ) )
    isempty( J ) && (delete!(α, i);
        return target ? Vector{Vector{defInt}}() : [[i]])

    # Otherwise, initialize a new path set variable.
    p = Vector{Vector{defInt}}()

    # Prepend i to every path leaving each successor.
    for k in J
        # Cycle check.
        # !target && k ∈ α && (push!( p, [i] ); continue)

        # Otherwise, expand next branch.
        for path in paths!( A, k, α; j=j )
            push!( p, vcat( i, path ) )
        end
    end

    # Update the path cache and active node list.
    delete!( α, i )

    # Return the path.
    return p
end

function paths(A::BitMatrix, i::defInt; j::defInt=0)
    # Initialize the visited node list (for cycle detection).
    α = Set{defInt}()

    # Begin the path finding algorithm.
    return paths!( A, i, α; j=j )
end

function pathset(A::BitMatrix; target::Bool=true)
    # Extract the network size.
    n = size( A )[1]

    # Build the simple path set matrix.
    P = target ? [paths( A, i; j=j ) for i ∈ 1:n, j ∈ 1:n] : [paths( A, i; j=0 ) for i ∈ 1:n]

    # Enforce uniqueness and return the exhausted path set.
    return unique!.( P )
end

function buildpathset(n::defInt, ℓ::Vector{Vector{Vector{defInt}}})::Matrix{Vector{Vector{defInt}}}
    # Initialize the path set matrix.
    L = [Vector{Vector{defInt}}( [] ) for i ∈ 1:n, j ∈ 1:n]

    # Package the paths into the corresponding elements.
    for ℓk ∈ vcat( ℓ... )
        i = ℓk[1];  j = ℓk[end]
        push!( L[i,j], ℓk )
    end

    # Return the path set matrix.
    return L
end

function pathprob(n::defInt, Plist::Vector{Vector{defInt}})::Vector{defFloat}
    # Return the probability of being on a simple path.
    N = length( Plist )
    return [sum( i .∈ Plist ) for i ∈ 1:n]./N
end

function pathprob(A::BitMatrix, P::Vector{defInt}; α::defFloat=0.0)::defFloat
    # If the path is a single-node, return 1.
    Np = length( P )
    Np == 1 && return α

    # Extract the bidirectional correction.
    k0 = [0; [sum( A[P[i],P[1:i-1]] ) for i ∈ 2:Np]]

    # Extract the degree of each member of the path.
    k = vec( sum( A[P[1:end-1],:]; dims=2 ) )
    α0 = 0 < (sum( A[P[end],:] ) - k0[end]) ? α : 1.0

    # Return the path probability.
    k̂ = k .- k0[1:end-1]
    @assert all( 0 .< k̂ ) "Node with raw degree equal to zero ($(k))."
    return α0*prod( 1.0./k̂ )*(1 - α)^(Np-1)
end

function predict(A::BitMatrix, P::Matrix{Vector{Vector{defInt}}}, i::defInt)::defFloat
    # Extract the list of nodes adjacent to i.
    ι = findall( A[:,i] )
    length( ι ) == 0 && return NaN

    # Extract all of the incoming paths.
    p = filter( p -> length( p ) > 1, vcat( P[:,i]... ) )

    # Compute the proportion of information passing through the adjacent nodes.
    q = [sum( j .∈ p ) for j ∈ ι]

    # Return the predictability (entropy) of the incoming information.
    return entropy( q./sum( q ) )
end

function terminal(A::BitMatrix)
    # Create the directed graph variable and extract the SCCs.
    g = SimpleDiGraph(A)
    S = strongly_connected_components(g)

    # Initialize the sink list.
    sinks = Vector{Vector{Int}}()

    # For each SCC.
    for C in S
        out = false
        # Check if the corresponding nodes have outgoing edges.
        for i in C
            for j in findall(A[i,:])
                !(j ∈ C) && (out = true; break)
            end
            out && break
        end

        # Save to sink list (if necessary).
        !out && push!( sinks, C )
    end

    # Return the sink list.
    return vcat( sinks... )
end

println( "Loaded paths.jl class file." )
