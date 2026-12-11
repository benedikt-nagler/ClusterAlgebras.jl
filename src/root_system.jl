# Cartan companion, root systems, and finite/affine type detection (Track A: P2 + A2).

# ─── Cartan companion ─────────────────────────────────────────────────────────

"""
    cartan_companion(q::Quiver) -> Matrix{Int}

Return the Cartan companion matrix of the mutable block of `q`.
Diagonal entries are 2; off-diagonal entries are `A[i,j] = -|B[i,j]|`.
"""
function cartan_companion(q::Quiver)
    n = q.n_mutable
    A = Matrix{Int}(undef, n, n)
    for i in 1:n, j in 1:n
        A[i, j] = i == j ? 2 : -abs(q.B[i, j])
    end
    return A
end

# ─── BFS for positive roots ───────────────────────────────────────────────────
#
# Roots are integer vectors in the simple-root basis.
# Criterion: β + e_k is a root when p − c ≥ 1, where
#   p = max{r ≥ 0 : β − r·e_k is already a discovered root}
#   c = A[k,:] · β  (the k-th row of A dotted with β)
#
# The simple "c < 0 ⟹ extend" rule is insufficient for non-simply-laced types
# (e.g. G₂); the p-correction is required.

function _compute_positive_roots(A::Matrix{Int})
    n = size(A, 1)
    root_set = Set{Vector{Int}}()
    queue    = Vector{Vector{Int}}()
    for i in 1:n
        ei = zeros(Int, n); ei[i] = 1
        push!(root_set, ei)
        push!(queue,    ei)
    end
    idx = 1
    while idx <= length(queue)
        β = queue[idx]; idx += 1
        for k in 1:n
            # compute p
            p = 0
            while β[k] - p - 1 >= 0
                γ = copy(β); γ[k] -= (p + 1)
                γ ∉ root_set && break
                p += 1
            end
            # c = A[k,:] · β
            c = 0; for j in 1:n; c += A[k, j] * β[j]; end
            # extend if q = p − c ≥ 1
            if p - c >= 1
                γ = copy(β); γ[k] += 1
                if γ ∉ root_set
                    push!(root_set, γ)
                    push!(queue,    γ)
                end
            end
        end
    end
    return sort!(collect(root_set))
end

# ─── Hardcoded Lie-theory data ────────────────────────────────────────────────

function _coxeter_number(type::Symbol, n::Int)
    type === :A && return n + 1
    type === :B && return 2n
    type === :C && return 2n
    type === :D && return 2(n - 1)
    type === :E && n == 6 && return 12
    type === :E && n == 7 && return 18
    type === :E && n == 8 && return 30
    type === :F && return 12
    type === :G && return 6
    throw(InvalidArgument("unknown finite Dynkin type :$type (n=$n)"))
end

function _exponents(type::Symbol, n::Int)
    type === :A && return collect(1:n)
    type === :B && return collect(1:2:2n-1)
    type === :C && return collect(1:2:2n-1)
    type === :D && return sort!(vcat(collect(1:2:2n-3), [n - 1]))
    type === :E && n == 6 && return [1, 4, 5, 7, 8, 11]
    type === :E && n == 7 && return [1, 5, 7, 9, 11, 13, 17]
    type === :E && n == 8 && return [1, 7, 11, 13, 17, 19, 23, 29]
    type === :F && return [1, 5, 7, 11]
    type === :G && return [1, 5]
    throw(InvalidArgument("unknown finite Dynkin type :$type (n=$n)"))
end

function _weyl_group_order(type::Symbol, n::Int)
    type === :A && return Int(factorial(big(n + 1)))
    type === :B && return Int(big(2)^n * factorial(big(n)))
    type === :C && return Int(big(2)^n * factorial(big(n)))
    type === :D && return Int(big(2)^(n - 1) * factorial(big(n)))
    type === :E && n == 6 && return 51840
    type === :E && n == 7 && return 2903040
    type === :E && n == 8 && return 696729600
    type === :F && return 1152
    type === :G && return 12
    throw(InvalidArgument("unknown finite Dynkin type :$type (n=$n)"))
end

# ─── RootSystem ───────────────────────────────────────────────────────────────

"""
    RootSystem

Root system of a finite Dynkin type, computed from the standard Cartan matrix.

Fields:
- `type::Symbol` - one of `:A, :B, :C, :D, :E, :F, :G`
- `n::Int` - rank
- `positive_roots::Vector{Vector{Int}}` - positive roots in simple-root coordinates (sorted)
- `coxeter_number::Int` - Coxeter number `h`
- `exponents::Vector{Int}` - fundamental exponents `e_1 ≤ … ≤ e_n` (sorted)
- `weyl_group_order::Int` - order of the Weyl group
"""
struct RootSystem
    type::Symbol
    n::Int
    positive_roots::Vector{Vector{Int}}
    coxeter_number::Int
    exponents::Vector{Int}
    weyl_group_order::Int
end

"""
    RootSystem(type::Symbol, n::Int) -> RootSystem

Construct the root system of the given finite Dynkin type and rank.
Positive roots are computed via BFS on the Cartan matrix.
Coxeter number, exponents, and Weyl group order come from classical tables.
"""
function RootSystem(type::Symbol, n::Int)
    B, _ = _dynkin_exchange_matrix(type, n)
    A = Matrix{Int}(undef, n, n)
    for i in 1:n, j in 1:n; A[i, j] = i == j ? 2 : -abs(B[i, j]); end
    return RootSystem(
        type, n,
        _compute_positive_roots(A),
        _coxeter_number(type, n),
        _exponents(type, n),
        _weyl_group_order(type, n),
    )
end

# ─── Almost-positive roots ────────────────────────────────────────────────────

"""
    almost_positive_roots(rs::RootSystem) -> Vector{Vector{Int}}

Return the almost-positive roots: the `n` negative simple roots `{−α_i}` together
with all positive roots, as vectors in the simple-root basis.
`−α_i` is encoded as the vector with `−1` at position `i` and `0` elsewhere.
"""
function almost_positive_roots(rs::RootSystem)
    n = rs.n
    neg_simples = [[-Int(i == j) for j in 1:n] for i in 1:n]
    return vcat(neg_simples, rs.positive_roots)
end

# ─── Acyclicity and acyclic-representative search ────────────────────────────
#
# Finite type is a mutation-class invariant, not a property of one seed.
# By Fomin–Zelevinsky II, A(B) is finite type iff some mutation-equivalent
# quiver is acyclic with positive-definite Cartan companion.  These helpers
# implement that search so is_finite_type / is_affine_type / cartan_type
# are correct on non-acyclic (e.g. oriented-3-cycle) input.

# True iff the mutable block of q has no oriented cycle (i.e. no directed cycle
# in the graph where i→j iff B[i,j]>0).
function _is_acyclic(q::Quiver)
    n = q.n_mutable
    # state: 0=unvisited, 1=on current DFS stack, 2=finished
    state = zeros(Int8, n)
    function dfs(v)
        state[v] = 1
        for u in 1:n
            q.B[v, u] > 0 || continue
            state[u] == 1 && return false   # back edge = directed cycle
            state[u] == 0 && !dfs(u) && return false
        end
        state[v] = 2
        return true
    end
    for v in 1:n
        state[v] == 0 && !dfs(v) && return false
    end
    return true
end

# BFS over the mutation class of q, returning the first acyclic quiver found.
# Returns `nothing` if the class is exhausted without finding one (a definitive
# answer: no acyclic representative exists), and `missing` if the search budget
# is hit first (inconclusive - callers must not silently report `false`).
# The dedup key is the LABELED mutable block, so the enumeration may revisit
# vertex-relabeled copies; the budget is sized to absorb that redundancy for
# the finite types (including E₇/E₈).
function _acyclic_representative(q::Quiver; max_quivers::Int = 30_000)
    _is_acyclic(q) && return q            # fast path: already acyclic
    seen  = Set{Matrix{Int}}()
    queue = Quiver[q]
    head  = 1
    # Key on the mutable sub-block only: the mutable block mutates independently
    # of frozen vertices, so this correctly identifies distinct mutable states
    # while avoiding exponential growth from frozen-vertex interaction terms.
    _mut_key(qi) = qi.B[1:qi.n_mutable, 1:qi.n_mutable]
    push!(seen, _mut_key(q))
    overflowed = false
    while head <= length(queue)
        qi = queue[head]
        head += 1
        for k in 1:qi.n_mutable
            qk = try
                mutate(qi, k)
            catch e
                e isa OverflowError || rethrow()
                overflowed = true
                continue
            end
            key = _mut_key(qk)
            key ∈ seen && continue
            length(seen) >= max_quivers && return missing
            push!(seen, key)
            _is_acyclic(qk) && return qk
            push!(queue, qk)
        end
    end
    return overflowed ? missing : nothing
end

# Shared handling of an inconclusive acyclic-representative search.
function _warn_budget(fn::AbstractString)
    @warn "$fn: acyclic-representative search budget exhausted before the " *
          "mutation class was covered; returning false, but this may be a " *
          "false negative for deep non-acyclic quivers"
end

# ─── Exact integer determinant (O(n³) via AbstractAlgebra over ZZ) ───────────

function _det_int(M::Matrix{Int})
    n = size(M, 1)
    n == 0 && return big(1)
    n == 1 && return big(M[1, 1])
    n == 2 && return big(M[1, 1]) * big(M[2, 2]) - big(M[1, 2]) * big(M[2, 1])
    return BigInt(det(matrix(ZZ, M)))
end

# ─── Finite / affine type detection ──────────────────────────────────────────

function _symmetrized_cartan(q::Quiver)
    n = q.n_mutable
    A = cartan_companion(q)
    return [q.d[i] * A[i, j] for i in 1:n, j in 1:n]
end

"""
    is_finite_type(q::Quiver) -> Bool

Return `true` if `q` is of finite cluster type (finitely many cluster variables).

Finite type is a mutation-class invariant: by Fomin–Zelevinsky II, A(B) is
finite type iff some mutation-equivalent quiver is acyclic with positive-definite
symmetrized Cartan companion. This function searches the mutation class for such
a representative (up to 30 000 quivers) and applies Sylvester's criterion to it.

Named constructors `Quiver(:A, n)` etc. always produce acyclic quivers, so the
search terminates instantly for them.

Note: *finite type* (finitely many cluster variables) is strictly stronger than
*mutation-finite* (finitely many quivers in the class). The Markov quiver is
mutation-finite but not finite type.
"""
function is_finite_type(q::Quiver)
    n = q.n_mutable
    n == 0 && return true
    rep = _acyclic_representative(q)
    rep === missing && (_warn_budget("is_finite_type"); return false)
    rep === nothing && return false
    S = _symmetrized_cartan(rep)
    for k in 1:n
        _det_int(S[1:k, 1:k]) > 0 || return false
    end
    return true
end

function _is_pd_matrix(S::Matrix{Int})
    n = size(S, 1)
    for k in 1:n
        _det_int(S[1:k, 1:k]) > 0 || return false
    end
    return true
end

function _is_connected_affine_matrix(S::Matrix{Int})
    n = size(S, 1)
    n >= 2 || return false
    for k in 1:n-1
        _det_int(S[1:k, 1:k]) > 0 || return false
    end
    return _det_int(S) == 0
end

"""
    is_affine_type(q::Quiver) -> Bool

Return `true` if `q` is of affine (tame) cluster type: the symmetrized Cartan
companion `D·A` of an acyclic mutation representative is positive semidefinite
of corank 1 (all leading principal minors of size 1:n−1 positive; determinant 0).

Searches the mutation class for an acyclic representative (up to 30 000 quivers).

Note: affine type differs from finite type; the Markov quiver is neither.
"""
function is_affine_type(q::Quiver)
    n = q.n_mutable
    n == 0 && return false
    comps = _undirected_components(q.B, n)
    n_affine = 0
    for c in comps
        qc = Quiver(q.B[c, c], length(c), q.d[c])
        rep = _acyclic_representative(qc)
        rep === missing && (_warn_budget("is_affine_type"); return false)
        rep === nothing && return false
        S = _symmetrized_cartan(rep)
        if _is_pd_matrix(S)
            continue
        elseif _is_connected_affine_matrix(S)
            n_affine += 1
            n_affine > 1 && return false
        else
            return false
        end
    end
    return n_affine == 1
end

# ─── Type recognition ─────────────────────────────────────────────────────────

# Undirected connected components of the mutable block: vertices i, j are joined
# whenever an arrow runs between them in either direction.  Finite type is closed
# under direct sums, and mutation acts block-wise, so the components of an acyclic
# representative are exactly the irreducible Dynkin summands.
function _undirected_components(B::AbstractMatrix, n::Int)
    parent = collect(1:n)
    root(x) = parent[x] == x ? x : (parent[x] = root(parent[x]))
    for i in 1:n, j in (i + 1):n
        (B[i, j] != 0 || B[j, i] != 0) && (parent[root(i)] = root(j))
    end
    groups = Dict{Int, Vector{Int}}()
    for i in 1:n
        push!(get!(groups, root(i), Int[]), i)
    end
    return sort(collect(values(groups)); by = first)
end

# Verify `q` is finite type and return an acyclic mutation representative,
# throwing an informative `InvalidArgument` otherwise.  Shared by `cartan_type`
# and `cartan_types`.
function _finite_acyclic_rep(q::Quiver)
    rep = _acyclic_representative(q)
    (rep === nothing || rep === missing) && throw(InvalidArgument(
        "requires a finite-type quiver; no acyclic mutation representative was found" *
        (rep === missing ? " within the search budget (inconclusive)" : "")))
    S = _symmetrized_cartan(rep)
    for k in 1:q.n_mutable
        _det_int(S[1:k, 1:k]) > 0 || throw(InvalidArgument(
            "requires a finite-type quiver; is_finite_type(q) is false"))
    end
    return rep
end

# Classify a *connected*, acyclic, positive-definite quiver into its irreducible
# Dynkin type.  Every return is guarded by the exact positive-root count so the
# fall-through can never misreport (in particular a reducible quiver reaching
# here - it never should - would throw rather than be labeled Eₙ by rank alone).
function _connected_cartan_type(rep::Quiver)
    n        = rep.n_mutable
    A        = cartan_companion(rep)
    n_pos    = length(_compute_positive_roots(A))
    max_bond = maximum(-A[i, j] for i in 1:n, j in 1:n if i != j; init=0)

    if max_bond <= 1
        n_pos == n * (n + 1) ÷ 2 && return (:A, n)
        n_pos == n * (n - 1)      && return (:D, n)
        n == 6 && n_pos == 36     && return (:E, 6)
        n == 7 && n_pos == 63     && return (:E, 7)
        n == 8 && n_pos == 120    && return (:E, 8)
    elseif max_bond == 2
        n == 4 && n_pos == 24 && return (:F, 4)
        if n_pos == n^2
            # Distinguish Bₙ from Cₙ by the symmetrizer multiset, which is
            # permutation-invariant (positional checks like d[1] vs d[end] are
            # not): Bₙ has d-multiset {big × (n−1), small × 1}, Cₙ the reverse.
            # B₂ ≅ C₂: the multiset {2,1} is symmetric, so fall back to the
            # positional convention of the named constructors (long root last
            # for B, short root last for C).  Either answer is correct.
            n == 2 && return rep.d[1] >= rep.d[2] ? (:B, 2) : (:C, 2)
            hi = maximum(rep.d)
            return count(==(hi), rep.d) == n - 1 ? (:B, n) : (:C, n)
        end
    elseif max_bond == 3
        n == 2 && n_pos == 6 && return (:G, 2)
    end

    throw(InvalidArgument(
        "unable to determine Cartan type (n_mutable=$n, n_pos=$n_pos, max_bond=$max_bond)"))
end

"""
    cartan_types(q::Quiver) -> Vector{Tuple{Symbol, Int}}

Return the Dynkin decomposition of a finite-type quiver as a sorted vector of
`(type, rank)` pairs - one per irreducible component.  Finite type is closed
under direct sums, so a disconnected quiver is finite type exactly when each of
its connected components is, and this reports them all: `A1 ⊔ A5` gives
`[(:A, 1), (:A, 5)]`, the empty quiver gives `[]`.

This is the general form; [`cartan_type`](@ref) is the connected special case.
Throws `InvalidArgument` if `q` is not of finite type.
"""
function cartan_types(q::Quiver)
    q.n_mutable == 0 && return Tuple{Symbol, Int}[]
    rep = _finite_acyclic_rep(q)
    comps = _undirected_components(rep.B, rep.n_mutable)
    # Restrict the symmetrizer along with the matrix: dropping it makes every
    # non-simply-laced component fail skew-symmetrizability.
    types = [_connected_cartan_type(Quiver(rep.B[c, c], length(c), rep.d[c])) for c in comps]
    return sort(types)
end

"""
    cartan_type(q::Quiver) -> (Symbol, Int)

Return the Dynkin type `(type, rank)` of a **connected** (irreducible)
finite-type quiver.  `type` is one of `:A, :B, :C, :D, :E, :F, :G` and
`rank = q.n_mutable`.

Searches the mutation class for an acyclic representative (up to 30 000 quivers)
and reads the type from it.  Throws `InvalidArgument` if `q` is not of finite
type, if the type cannot be determined, or if `q` is **reducible** (a nontrivial
direct sum) - a single `(type, rank)` pair cannot name a disconnected type, so
use [`cartan_types`](@ref) for the decomposition in that case.
"""
function cartan_type(q::Quiver)
    n = q.n_mutable
    n >= 1 || throw(InvalidArgument("cartan_type requires n_mutable ≥ 1"))

    rep = _finite_acyclic_rep(q)
    comps = _undirected_components(rep.B, n)
    length(comps) == 1 || throw(InvalidArgument(
        "cartan_type is only defined for connected (irreducible) finite types; this " *
        "quiver decomposes into $(length(comps)) components " *
        "$(sort([_connected_cartan_type(Quiver(rep.B[c, c], length(c), rep.d[c])) for c in comps])). " *
        "Use cartan_types(q) for the full decomposition."))
    return _connected_cartan_type(rep)
end
