# Machine-integer storage is retained. Fixed-width intermediates use register
# arithmetic (Int128 for <=64-bit types; range-guarded Int128 with BigInt
# fallback only on overflow for Int128) so an unrepresentable result raises
# OverflowError rather than silently wrapping, without heap allocations on the
# fast path.
const _INT128_SAFE_FACTOR = Int128(1) << 62
const _INT128_SAFE_SUM    = Int128(1) << 125

function _mutation_entry(::Type{T}, x) where {T<:Integer}
    try
        T(x)
    catch e
        e isa InexactError || rethrow()
        throw(OverflowError("exact mutation entry exceeds the matrix integer type $T"))
    end
end

@inline function _checked_neg_entry(x::T) where {T<:Integer}
    T === BigInt && return -x
    return Base.checked_neg(x)
end

@inline function _checked_add_prod(x::T, a::T, b::T) where {T<:Integer}
    if T === BigInt
        return x + a * b
    elseif T === Int128
        if abs(a) <= _INT128_SAFE_FACTOR && abs(b) <= _INT128_SAFE_FACTOR &&
           abs(x) <= _INT128_SAFE_SUM
            return x + a * b
        end
        return _mutation_entry(Int128, BigInt(x) + BigInt(a) * BigInt(b))
    else
        W = widen(T)
        return _mutation_entry(T, W(x) + W(a) * W(b))
    end
end

@inline function _checked_sub_prod(x::T, a::T, b::T) where {T<:Integer}
    if T === BigInt
        return x - a * b
    elseif T === Int128
        if abs(a) <= _INT128_SAFE_FACTOR && abs(b) <= _INT128_SAFE_FACTOR &&
           abs(x) <= _INT128_SAFE_SUM
            return x - a * b
        end
        return _mutation_entry(Int128, BigInt(x) - BigInt(a) * BigInt(b))
    else
        W = widen(T)
        return _mutation_entry(T, W(x) - W(a) * W(b))
    end
end

function mutate_matrix!(out::Matrix{T}, B::Matrix{T}, k::Int;
                        n_mutable::Int = size(B, 1)) where {T <: Integer}
    n = size(B, 1)
    size(B, 2) == n || throw(InvalidArgument("exchange matrix must be square, got $(size(B))"))
    size(out) == (n, n) || throw(InvalidArgument("output matrix size $(size(out)) must match $((n, n))"))
    1 <= k <= n_mutable <= n || throw(InvalidVertex(k, n_mutable))
    for j in 1:n
        bkj = B[k, j]
        frozen_j = j > n_mutable
        for i in 1:n
            if frozen_j && i > n_mutable
                out[i, j] = B[i, j]
            elseif i == k || j == k
                out[i, j] = _checked_neg_entry(B[i, j])
            else
                bik = B[i, k]
                if bik > 0 && bkj > 0
                    out[i, j] = _checked_add_prod(B[i, j], bik, bkj)
                elseif bik < 0 && bkj < 0
                    out[i, j] = _checked_sub_prod(B[i, j], bik, bkj)
                else
                    out[i, j] = B[i, j]
                end
            end
        end
    end
    return out
end

function _mutate_matrix(B::Matrix{T}, k::Int, n_mutable::Int = size(B, 1)) where {T <: Integer}
    out = Matrix{T}(undef, size(B))
    return mutate_matrix!(out, B, k; n_mutable = n_mutable)
end

mutate_matrix(B::Matrix{T}, k::Int; n_mutable::Int = size(B, 1)) where {T <: Integer} =
    _mutate_matrix(B, k, n_mutable)

"""
    mutate(x, k::Int)
    mutate(x, ks::AbstractVector{Int})
    mutate(x, label::String)

Mutate a `Quiver` or `Seed` at mutable vertex `k` (Fomin–Zelevinsky matrix
mutation; for seeds also the exchange relation on cluster variables, and for
principal-coefficient seeds additionally the C-matrix, y-variables, and
F-polynomials). Unrepresentable integer entries throw `OverflowError`.  Returns a new object; the input is never modified.

A vector of indices applies the mutations left to right
(`mutate(x, [1, 2]) == mutate(mutate(x, 1), 2)`).  A string mutates at the
vertex with that label.  Mutating a frozen vertex throws
`FrozenVertexMutation`.
"""
function mutate(q::Quiver, k::Int)
    n_total = q.n_mutable + q.n_frozen
    (1 <= k <= n_total) || throw(InvalidVertex(k, n_total))
    k <= q.n_mutable    || throw(FrozenVertexMutation(k, q.n_mutable))
    return _quiver_unchecked(_mutate_matrix(q.B, k, q.n_mutable), q.n_mutable, copy(q.d), copy(q.labels))
end

# The two monomials of the exchange relation at vertex k,
#
#   x_k x_k' = P_k = ∏_{B[i,k]>0} x_i^{B[i,k]}  +  ∏_{B[i,k]<0} x_i^{−B[i,k]},
#
# the product running over all vertices, frozen included (so for a seed with
# coefficients each monomial carries its tropical coefficient p_k^± as the
# frozen part).  Shared by mutation and by `bounds.jl`, which needs P_k
# without performing the mutation.
function _exchange_monomials(s::Seed, k::Int)
    B       = s.quiver.B
    n_total = s.quiver.n_mutable + s.quiver.n_frozen

    pos = one(s.cluster[k])
    neg = one(s.cluster[k])
    for i in 1:n_total
        i == k && continue
        b = B[i, k]
        if b > 0
            pos *= s.cluster[i]^b
        elseif b < 0
            neg *= s.cluster[i]^(-b)
        end
    end
    return pos, neg
end

# Helper: validate k and compute the new quiver, cluster, and path for any Seed.
function _mutate_cluster(s::Seed, k::Int)
    n_total = s.quiver.n_mutable + s.quiver.n_frozen
    (1 <= k <= n_total)      || throw(InvalidVertex(k, n_total))
    k <= s.quiver.n_mutable  || throw(FrozenVertexMutation(k, s.quiver.n_mutable))

    B    = s.quiver.B

    q_new = _quiver_unchecked(_mutate_matrix(B, k, s.quiver.n_mutable),
                              s.quiver.n_mutable, copy(s.quiver.d), copy(s.quiver.labels))

    pos, neg = _exchange_monomials(s, k)

    cluster_new = copy(s.cluster)
    cluster_new[k] = (pos + neg) / s.cluster[k]

    path_new = push!(copy(s.mutation_path), k)
    return q_new, cluster_new, path_new
end

function mutate(s::Seed{TrivialCoefficients}, k::Int)
    q_new, cluster_new, path_new = _mutate_cluster(s, k)
    return _seed(q_new, cluster_new, s.ring, path_new)
end

# Mutation sequence - works for any Seed kind (delegates to the single-Int method)
mutate(x::Union{Quiver, Seed}, ks::AbstractVector{<:Integer}) =
    foldl((acc, k) -> mutate(acc, Int(k)), ks; init = x)

# Label-based mutation - works for any Seed kind
function mutate(q::Quiver, label::AbstractString)
    k = findfirst(==(label), q.labels)
    k === nothing && throw(InvalidArgument(
        "no vertex with label \"$label\"; valid labels: $(q.labels)"))
    return mutate(q, k)
end

function mutate(s::Seed, label::AbstractString)
    k = findfirst(==(label), s.quiver.labels)
    k === nothing && throw(InvalidArgument(
        "no vertex with label \"$label\"; valid labels: $(s.quiver.labels)"))
    return mutate(s, k)
end
