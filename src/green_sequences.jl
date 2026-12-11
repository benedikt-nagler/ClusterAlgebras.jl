# ─── Green / red vertex predicates ───────────────────────────────────────────

"""
    is_green(s::Seed{PrincipalCoefficients}, k::Int) → Bool

Return `true` if vertex `k` is green in `s`, meaning its c-vector is
entirely non-negative.  By sign coherence, every c-vector is either all ≥ 0
(green) or all ≤ 0 (red).
"""
is_green(s::Seed{PrincipalCoefficients}, k::Int) = all(>=(0), c_vector(s, k))

"""
    is_red(s::Seed{PrincipalCoefficients}, k::Int) → Bool

Return `true` if vertex `k` is red in `s`, meaning its c-vector is entirely
non-positive.
"""
is_red(s::Seed{PrincipalCoefficients}, k::Int) = all(<=(0), c_vector(s, k))

"""
    is_all_red(s::Seed{PrincipalCoefficients}) → Bool

Return `true` if every mutable vertex of `s` is red.  This is the terminal
condition for a maximal green sequence.
"""
function is_all_red(s::Seed{PrincipalCoefficients})
    all(k -> is_red(s, k), 1:s.quiver.n_mutable)
end

_green_vertices(s::Seed{PrincipalCoefficients}) =
    [k for k in 1:s.quiver.n_mutable if is_green(s, k)]

# ─── Maximal green sequences ──────────────────────────────────────────────────

# Entries above this bound get their branch pruned: 2^62 keeps every product
# of two in-bound entries inside Int128, so the mutation arithmetic in the
# green-sequence searches below stays exact.
const _MGS_ENTRY_LIMIT = Int128(2)^62

function _initial_BC(::Type{T}, s::Seed) where {T <: Integer}
    n = s.quiver.n_mutable
    B = T.(s.quiver.B[1:n, 1:n])
    if s isa Seed{PrincipalCoefficients}
        C = T.(cmatrix(s))
        return n, B, C
    elseif isempty(s.mutation_path)
        C = zeros(T, n, n)
        for i in 1:n; C[i, i] = 1; end
        return n, B, C
    end
    # Replay the mutation path on integer (B, C) without symbolic overhead.
    # For T !== BigInt, fall back to BigInt during replay if an intermediate
    # entry exceeds _MGS_ENTRY_LIMIT, then convert the final C back to T.
    B0 = copy(B)
    overflowed = false
    for k in reverse(s.mutation_path)
        B0 = _mutate_matrix(B0, k)
        if T !== BigInt && maximum(abs, B0; init = zero(T)) > _MGS_ENTRY_LIMIT
            overflowed = true
            break
        end
    end
    if !overflowed
        C = zeros(T, n, n)
        for i in 1:n; C[i, i] = 1; end
        Bcur = B0
        for k in s.mutation_path
            C = _mutate_C(C, Bcur, k)
            Bcur = _mutate_matrix(Bcur, k)
            if T !== BigInt &&
               max(maximum(abs, Bcur; init = zero(T)), maximum(abs, C; init = zero(T))) > _MGS_ENTRY_LIMIT
                overflowed = true
                break
            end
        end
        overflowed || return n, B, C
    end
    Bbig = BigInt.(s.quiver.B[1:n, 1:n])
    B0big = copy(Bbig)
    for k in reverse(s.mutation_path); B0big = _mutate_matrix(B0big, k); end
    Cbig = zeros(BigInt, n, n)
    for i in 1:n; Cbig[i, i] = 1; end
    Bcur = B0big
    for k in s.mutation_path
        Cbig = _mutate_C(Cbig, Bcur, k)
        Bcur = _mutate_matrix(Bcur, k)
    end
    return n, B, T.(Cbig)
end

_initial_BC_int128(s::Seed) = _initial_BC(Int128, s)

"""
    maximal_green_sequences(s::Seed; max_length::Int=100, max_count::Int=1000)
                            → Vector{Vector{Int}}

Enumerate all maximal green sequences (MGS) starting from `s` via
depth-first search.

A *maximal green sequence* is a mutation sequence where every mutation is at a
green vertex (c-vector all ≥ 0) and the sequence is maximal: it terminates
when no green vertex remains (equivalently, all c-vectors are red).

If `s` has `TrivialCoefficients` it is automatically extended to principal
coefficients before the search.

The search prunes any branch whose length exceeds `max_length`, and stops
globally once `max_count` complete sequences have been collected.  For
mutation-finite quivers of moderate rank the defaults are sufficient; raise
`max_length` or lower `max_count` as needed.

Returns a `Vector{Vector{Int}}`; each inner vector lists the mutable vertex
indices mutated in order.
"""
function maximal_green_sequences(s::Seed; max_length::Int = 100, max_count::Int = 1000)
    n, B, C = _initial_BC_int128(s)
    results = Vector{Vector{Int}}()

    # DFS on (B, C) integer matrices only - greenness and the mutation
    # recurrences depend solely on these, so no symbolic cluster arithmetic
    # is needed.  Int128 with the entry guard below, for the same reason as
    # `mgs_search`: silent wraparound can fabricate an all-red state, i.e. a
    # sequence that is not actually green.  Guard-pruned branches can only
    # lose sequences, never invent them.
    # Stack entries: (B, C, mutation sequence leading here).
    stack = [(B, C, Int[])]

    while !isempty(stack) && length(results) < max_count
        B, C, seq = pop!(stack)
        greens = [k for k in 1:n if all(>=(0), view(C, :, k))]

        if isempty(greens)
            all(k -> all(<=(0), view(C, :, k)), 1:n) && push!(results, seq)
            continue
        end

        length(seq) >= max_length && continue

        for k in greens
            state = (_mutate_matrix(B, k), _mutate_C(C, B, k))
            max(maximum(abs, state[1]), maximum(abs, state[2])) > _MGS_ENTRY_LIMIT && continue
            push!(stack, (state[1], state[2], push!(copy(seq), k)))
        end
    end

    return results
end

maximal_green_sequences(q::Quiver; kwargs...) = maximal_green_sequences(Seed(q); kwargs...)

"""
    mgs_search(s::Seed; max_length::Int=100, max_nodes::Int=10^6)
        → (status = ::Symbol, min_length = ::Union{Int,Nothing},
           sequence = ::Union{Vector{Int},Nothing})

Decide whether `s` admits a maximal green sequence, by breadth-first search on
`(B, C)` states with visited-state deduplication.

Because the search is breadth-first, a found sequence has **minimal length**
among all MGS of `s`. `status` is one of:

- `:found` - an MGS exists; `sequence` is a minimal-length one (the sequence
  itself is the certificate).
- `:none` - the reachable state space was exhausted below both budgets and
  contains no all-red state: certified non-existence. Note that by sign
  coherence a state with no green vertex is all-red - every dead end of the
  search *is* an MGS - so `:none` requires the deduplicated state graph to
  be exhausted without any dead end, which for well-behaved quivers does not
  occur: non-existence (e.g. the Markov quiver) typically manifests as an
  *infinite* search, i.e. a budget hit at every finite budget.
- `:none_within_length` - `max_nodes` was never hit and the search was
  exhausted except for branches pruned at `max_length`: certified
  non-existence of any MGS of length ≤ `max_length` (BFS reaches every state
  at its minimal depth, so the pruning cannot hide a shorter sequence).
  Longer MGS may still exist. This is the exact label for the bounded
  question "does an MGS of length ≤ L exist?".
- `:unknown` - more than `max_nodes` states were expanded, **or** a branch was
  pruned because its matrix entries exceeded the overflow guard (see below);
  no conclusion.

`min_length` and `sequence` are `nothing` unless `status == :found`.

The search state is `Int128` with branches pruned once any `|entry|` exceeds
`2^62` (so all mutation arithmetic stays exact). C-matrix entries grow
doubly-exponentially on wild quivers, and silent `Int64` wraparound can turn
an overflowed column "red" and fabricate an all-red state - a real bug this
guard fixed: `[0 2 0 2 0; -2 0 2 -2 -2; 0 -2 0 2 0; -2 2 -2 0 -2; 0 2 0 2 0]`
produced a fake length-10 MGS under `Int64` (BigInt ground truth: no MGS of
length ≤ 10; entries reach ~2^66). Overflow-pruning can only lose sequences,
never invent them, so a `:found` certificate is always exact; when pruning
occurred and nothing was found the result is honestly `:unknown`.

[`maximal_green_sequences`](@ref) enumerates sequences by depth-first search.
Only existence and minimality are decided here, so use it when the answer is
wanted rather than the list.
"""
function mgs_search(s::Seed; max_length::Int = 100, max_nodes::Int = 10^6)
    n, B0, C0 = _initial_BC_int128(s)

    notfound = (status = :unknown, min_length = nothing, sequence = nothing)

    # BFS queue with a head index (O(1) dequeue); states deduplicated by
    # (B, C).  BFS reaches every state first at its minimal depth, so the
    # first all-red state yields a minimal-length MGS.
    queue = [(B0, C0, Int[])]
    visited = Set{Tuple{Matrix{Int128},Matrix{Int128}}}([(B0, C0)])
    head = 1
    truncated = false
    overflowed = false

    while head <= length(queue)
        length(queue) > max_nodes && return notfound
        B, C, seq = queue[head]
        head += 1

        greens = [k for k in 1:n if all(>=(0), view(C, :, k))]
        if isempty(greens)
            all(k -> all(<=(0), view(C, :, k)), 1:n) &&
                return (status = :found, min_length = length(seq), sequence = seq)
            continue    # sign-incoherent dead end (defensive; not an MGS)
        end

        if length(seq) >= max_length
            truncated = true
            continue
        end

        for k in greens
            state = (_mutate_matrix(B, k), _mutate_C(C, B, k))
            if max(maximum(abs, state[1]), maximum(abs, state[2])) > _MGS_ENTRY_LIMIT
                overflowed = true    # prune: can only lose sequences, never invent them
            elseif state ∉ visited
                push!(visited, state)
                push!(queue, (state[1], state[2], vcat(seq, k)))
            end
        end
    end

    overflowed && return notfound
    truncated && return (status = :none_within_length, min_length = nothing, sequence = nothing)
    return (status = :none, min_length = nothing, sequence = nothing)
end

mgs_search(q::Quiver; kwargs...) = mgs_search(Seed(q); kwargs...)

# A green-search state up to relabelling the vertices. The columns of C are
# distinct (C is invertible), so sorting them fixes the permutation, which is
# then applied to B on rows and columns alike.
function _canonical_state(B::Matrix{Int128}, C::Matrix{Int128})
    p = sortperm(collect(eachcol(C)))
    return (B[p, p], C[:, p])
end

"""
    mgs_length_spectrum(s::Seed; max_length::Int = 100, max_states::Int = 10^6)
        → (status = ::Symbol, lengths = ::Vector{Int},
           witnesses = ::Dict{Int,Vector{Int}}, max_length = ::Int)

List the lengths up to `max_length` that the maximal green sequences of `s`
can have, with one sequence of each length as a witness.

Use it in place of [`maximal_green_sequences`](@ref) when only the lengths
matter. It visits green states up to relabelling and never lists sequences, so
it reaches lengths at which the full list runs to millions.

With `status == :exact`, `lengths` holds every MGS length up to `max_length`
and nothing else. A length missing between two listed ones is then a certified
gap. With `status == :unknown`, the state budget or the overflow guard of
[`mgs_search`](@ref) cut the search: listed lengths keep their witnesses, and
missing ones prove nothing. Brüstle, Dupont and Pérotin (2013) conjecture that
the lengths always form an interval.

# Examples
```jldoctest
julia> r = mgs_length_spectrum(Quiver(:A, 3));

julia> (r.status, r.lengths)
(:exact, [3, 4, 5, 6])

julia> verify_mutation_sequence(Quiver(:A, 3), r.witnesses[6]).valid
true

julia> markov = Quiver([0 2 -2; -2 0 2; 2 -2 0]);

julia> mgs_length_spectrum(markov; max_length = 8).lengths
Int64[]
```
"""
function mgs_length_spectrum(s::Seed; max_length::Int = 100, max_states::Int = 10^6)
    n, B0, C0 = _initial_BC_int128(s)

    # memo[canonical state] = (budget, first brick of one MGS completion for
    # each completion length ≤ budget). The green state graph has no cycles
    # (torsion classes grow strictly), but one state is reachable along paths
    # of different lengths, so an entry is recomputed when a larger budget
    # asks for it.
    memo = Dict{Tuple{Matrix{Int128},Matrix{Int128}},Tuple{Int,Dict{Int,Vector{Int128}}}}()
    incomplete = Ref(false)

    function visit(B, C, budget)
        key = _canonical_state(B, C)
        hit = get(memo, key, nothing)
        hit !== nothing && hit[1] >= budget && return filter(p -> p.first <= budget, hit[2])
        if length(memo) >= max_states
            incomplete[] = true
            return Dict{Int,Vector{Int128}}()
        end
        out = Dict{Int,Vector{Int128}}()
        greens = [k for k in 1:n if all(>=(0), view(C, :, k))]
        if isempty(greens)
            all(k -> all(<=(0), view(C, :, k)), 1:n) && (out[0] = Int128[])
        elseif budget > 0
            for k in greens
                B2, C2 = _mutate_matrix(B, k), _mutate_C(C, B, k)
                if max(maximum(abs, B2), maximum(abs, C2)) > _MGS_ENTRY_LIMIT
                    incomplete[] = true    # prune: can only lose lengths
                    continue
                end
                for len in keys(visit(B2, C2, budget - 1))
                    haskey(out, len + 1) || (out[len + 1] = C[:, k])
                end
            end
        end
        memo[key] = (budget, out)
        return out
    end

    root = visit(B0, C0, max_length)

    # Replay the stored first bricks into a mutation word. Bricks are
    # label-free, so the canonical relabelling in the memo does not matter.
    function witness(len)
        B, C, word = B0, C0, Int[]
        for remaining in len:-1:1
            brick = memo[_canonical_state(B, C)][2][remaining]
            k = findfirst(j -> view(C, :, j) == brick, 1:n)
            push!(word, k)
            B, C = _mutate_matrix(B, k), _mutate_C(C, B, k)
        end
        return word
    end

    lengths = sort!(collect(keys(root)))
    return (status = incomplete[] ? :unknown : :exact, lengths = lengths,
            witnesses = Dict(len => witness(len) for len in lengths),
            max_length = max_length)
end

mgs_length_spectrum(q::Quiver; kwargs...) = mgs_length_spectrum(Seed(q); kwargs...)

# ─── Reddening (green-to-red) sequences ──────────────────────────────────────
#
# A reddening sequence drops the greenness requirement at each step and keeps
# only the all-red terminal condition ([Mul16] Def 3.1.1), so every maximal
# green sequence is one and the converse fails: Q_{2,2,3} has a reddening
# sequence (ibid., Fig. 11) and no maximal green sequence (ibid., Thm 2.3.1).
# The difference that matters here is invariance - reddening existence is a
# property of the mutation class ([Kel17] Thm 4.7, after [Mul16] Def 3.1.1),
# MGS existence is not, so a negative transfers to every representative.
# Hereditarity holds for both ([Mul16] Thm 3.1.3).

"""
    reddening_search(s::Seed; max_length::Int = 100, max_nodes::Int = 10^6)
        → (status = ::Symbol, min_length = ::Union{Int, Nothing},
           sequence = ::Union{Vector{Int}, Nothing})

Find a shortest reddening sequence of `s` of length at most `max_length`.

A reddening (green-to-red) sequence carries the framed quiver to the all-red
state by any mutations, green or not, in the sense of Muller's Definition 3.1.1.
Every maximal green sequence is one, and the converse fails: Muller shows
``Q_{2,2,3}`` has a reddening sequence and no maximal green sequence. A returned
word is generally not green, so replay it with
`verify_mutation_sequence(...; require_green = false)`.

Existence is invariant under mutation, unlike existence of a maximal green
sequence, so an answer here describes the whole mutation class of `s`. The
statuses mean what they mean for [`mgs_search`](@ref): `:none_within_length`
bounds only the stated length, and `:unknown` is a budget or overflow hit.

# Examples
```jldoctest
julia> reddening_search(Quiver(:A, 2))
(status = :found, min_length = 2, sequence = [2, 1])

julia> markov = Quiver([0 2 -2; -2 0 2; 2 -2 0]);

julia> reddening_search(markov; max_length = 12).status
:none_within_length

julia> reddening_search(Quiver([0 2 -3; -2 0 2; 3 -2 0])).min_length
6
```
"""
function reddening_search(s::Seed; max_length::Int = 100, max_nodes::Int = 10^6)
    n, B0, C0 = _initial_BC_int128(s)

    notfound = (status = :unknown, min_length = nothing, sequence = nothing)
    _red(C) = all(k -> all(<=(0), view(C, :, k)), 1:n)
    _red(C0) && return (status = :found, min_length = 0, sequence = Int[])

    # BFS over (B, C) with the last mutated vertex carried alongside: μ_k is an
    # involution on (B, C), so mutating at it again returns to the parent, which
    # is already visited. Skipping it prunes without losing a sequence.
    queue = [(B0, C0, 0, Int[])]
    visited = Set{Tuple{Matrix{Int128},Matrix{Int128}}}([(B0, C0)])
    head = 1
    truncated = false
    overflowed = false

    while head <= length(queue)
        length(queue) > max_nodes && return notfound
        B, C, last, seq = queue[head]
        head += 1

        if length(seq) >= max_length
            truncated = true
            continue
        end

        for k in 1:n
            k == last && continue
            state = (_mutate_matrix(B, k), _mutate_C(C, B, k))
            if max(maximum(abs, state[1]), maximum(abs, state[2])) > _MGS_ENTRY_LIMIT
                overflowed = true    # prune: can only lose sequences, never invent them
                continue
            end
            _red(state[2]) && return (status = :found, min_length = length(seq) + 1,
                                      sequence = vcat(seq, k))
            if state ∉ visited
                push!(visited, state)
                push!(queue, (state[1], state[2], k, vcat(seq, k)))
            end
        end
    end

    overflowed && return notfound
    truncated && return (status = :none_within_length, min_length = nothing,
                         sequence = nothing)
    return (status = :none, min_length = nothing, sequence = nothing)
end

reddening_search(q::Quiver; kwargs...) = reddening_search(Seed(q); kwargs...)

"""
    verify_mutation_sequence(s::Seed, word::AbstractVector{<:Integer};
                             require_maximal::Bool = true)
        → (valid = ::Bool, maximal = ::Bool,
           charges = ::Union{Vector{Vector{BigInt}}, Nothing},
           reason = ::Union{String, Nothing})

Certify a candidate green sequence by exact replay: check that `word` mutates
only green vertices starting from `s`, and (with `require_maximal = true`)
that the sequence is maximal, i.e. ends in the all-red state.  When `valid`,
`charges` holds the c-vector of each mutated vertex recorded immediately
before its mutation - the ordered BPS charges of the chamber, identical in
meaning to [`ordered_c_vectors`](@ref).

This is the certification entry point for externally proposed sequences
(search heuristics, reinforcement-learning agents, hand computations): a
found sequence is a proof only if the verifier is trusted code, so the
replay runs on `Int128` `(B, C)` matrices with the same `2^62` entry guard
as [`mgs_search`](@ref) - and when the guard trips, the single word is
replayed again in `BigInt` (exact at any size, cheap for one sequence), so
the verifier has no ceiling and never refuses a genuine certificate.
Failure reasons name the first offending step.

[`ordered_c_vectors`](@ref) throws on a bad sequence and replays through the
full symbolic seed. Verdicts are reported here as data, and only integer
matrices are touched.

# Example
```julia
julia> verify_mutation_sequence(Seed(Quiver(:A, 2)), [2, 1]).valid
true

julia> verify_mutation_sequence(Seed(Quiver(:A, 2)), [1, 2]).reason
"sequence is green but not maximal: green vertices remain after step 2"
```
"""
function verify_mutation_sequence(s::Seed, word::AbstractVector{<:Integer};
                                  require_maximal::Bool = true,
                                  require_green::Bool = true)
    r = _verify_replay(Int128, s, word, require_maximal, require_green)
    # Guard trip on the fast path → exact BigInt replay of this one word.
    r === :overflow && return _verify_replay(BigInt, s, word, require_maximal, require_green)
    return r
end

function _verify_replay(::Type{T}, s::Seed, word::AbstractVector{<:Integer},
                        require_maximal::Bool,
                        require_green::Bool = true) where {T <: Integer}
    n, B, C = try
        _initial_BC(T, s)
    catch e
        if T !== BigInt && (e isa InexactError || e isa OverflowError)
            return :overflow
        end
        rethrow()
    end
    if T !== BigInt &&
       max(maximum(abs, B; init = zero(T)), maximum(abs, C; init = zero(T))) > _MGS_ENTRY_LIMIT
        return :overflow
    end

    reject(reason) = (valid = false, maximal = false, charges = nothing, reason = reason)

    charges = Vector{Vector{BigInt}}()
    for (t, k) in enumerate(word)
        1 <= k <= n || return reject("vertex $k out of range 1:$n at step $t")
        col = view(C, :, k)
        require_green && !all(>=(0), col) &&
            return reject("vertex $k not green at step $t")
        push!(charges, BigInt.(col))
        state = (_mutate_matrix(B, k), _mutate_C(C, B, k))
        if T !== BigInt &&
           max(maximum(abs, state[1]), maximum(abs, state[2])) > _MGS_ENTRY_LIMIT
            return :overflow
        end
        B, C = state
    end

    maximal = all(k -> all(<=(0), view(C, :, k)), 1:n)
    if require_maximal && !maximal
        return reject("sequence is $(require_green ? "green" : "valid") but not " *
                      "maximal: green vertices remain after step $(length(word))")
    end
    return (valid = true, maximal = maximal, charges = charges, reason = nothing)
end

verify_mutation_sequence(q::Quiver, word::AbstractVector{<:Integer}; kwargs...) =
    verify_mutation_sequence(Seed(q), word; kwargs...)

# Sign type of one c-vector column: c-vectors are sign-coherent (never mixed for
# a valid seed), but classify defensively so externally-built seeds render too.
function _cvector_sign(col)
    all(>=(0), col) && return :green
    all(<=(0), col) && return :red
    return :mixed
end

"""
    green_sequence_signs(s::Seed, seq::AbstractVector{<:Integer}) → Matrix{Symbol}

Track the sign type of every c-vector as the mutation sequence `seq` is applied
starting from `s`.  Returns a `(length(seq)+1) × n` matrix (`n = s.quiver.n_mutable`)
of `:green` (c-vector all ≥ 0), `:red` (all ≤ 0), or `:mixed`.  Row `t` is the
state *before* the `t`-th mutation; the final row is the state after the whole
sequence.

If `s` has `TrivialCoefficients` it is first extended to principal coefficients
(where c-vectors live).  For a maximal green sequence the first row is all
`:green` and the last all `:red` - the "all green → all red" theorem made into a
matrix.  Rendered by `plot_green_sequence` in the Makie extension.
"""
function green_sequence_signs(s::Seed, seq::AbstractVector{<:Integer})
    n, B, C = _initial_BC_int128(s)
    signs = Matrix{Symbol}(undef, length(seq) + 1, n)
    for k in 1:n
        signs[1, k] = _cvector_sign(@view C[:, k])
    end
    for (t, j_raw) in enumerate(seq)
        j = Int(j_raw)
        n_tot = nvertices(s.quiver)
        1 <= j <= n_tot || throw(InvalidVertex(j, n_tot))
        j <= n || throw(FrozenVertexMutation(j, n))
        C = _mutate_C(C, B, j)
        B = _mutate_matrix(B, j)
        for k in 1:n
            signs[t + 1, k] = _cvector_sign(@view C[:, k])
        end
    end
    return signs
end

green_sequence_signs(q::Quiver, seq::AbstractVector{<:Integer}) =
    green_sequence_signs(Seed(q), seq)
