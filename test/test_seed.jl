@testset "Seed construction" begin
    B = [0 1; -1 0]
    q = Quiver(B)
    s = Seed(q)

    @test s.quiver === q
    @test length(s.cluster) == 2

    # Custom variable names
    s2 = Seed(q, ["a", "b"])
    @test string(numerator(s2.cluster[1])) == "a"
    @test string(numerator(s2.cluster[2])) == "b"

    # Wrong number of names
    @test_throws InvalidArgument Seed(q, ["a"])

    # Seed with frozen vertex
    B3 = [0 1 0; -1 0 0; 0 0 0]
    q3 = Quiver(B3, 2)
    s3 = Seed(q3)
    @test length(s3.cluster) == 3
end

@testset "Seed collection interface" begin
    B = [0 1; -1 0]
    s = Seed(Quiver(B))

    @test length(s) == 2
    @test s[1] == s.cluster[1]
    @test s[2] == s.cluster[2]

    collected = collect(s)
    @test collected == s.cluster
end

@testset "Seed mutation_path" begin
    B = [0 1; -1 0]
    s = Seed(Quiver(B))

    @test s.mutation_path == Int[]

    s1 = mutate(s, 1)
    @test s1.mutation_path == [1]

    s12 = mutate(s1, 2)
    @test s12.mutation_path == [1, 2]

    # Sequence form also accumulates path
    s_seq = mutate(s, [1, 2, 1])
    @test s_seq.mutation_path == [1, 2, 1]
end

@testset "Seed show uses labels" begin
    B = [0 1; -1 0]
    q = Quiver(B, 2, [1, 1], ["alpha", "beta"])
    s = Seed(q)
    buf = IOBuffer()
    show(buf, MIME"text/plain"(), s)
    out = String(take!(buf))
    @test occursin("alpha", out)
    @test occursin("beta", out)
    # must not fall back to hardcoded x1/x2
    @test !occursin("x1 =", out)
    @test !occursin("x2 =", out)
end

@testset "Seed text/latex show" begin
    B = [0 1; -1 0]
    s = Seed(Quiver(B))
    buf = IOBuffer()
    show(buf, MIME"text/latex"(), s)
    out = String(take!(buf))
    @test occursin("\\begin{aligned}", out)
    @test occursin("\\end{aligned}", out)
    @test occursin("x_{1}", out)
    @test occursin("x_{2}", out)
end

@testset "Regression tests for ecosystem fixes" begin
    # Seed equality, hashing, and public accessors
    q = Quiver(:A, 3)
    s = Seed(q)
    @test s == Seed(q)
    @test hash(s) == hash(Seed(q))
    @test mutate(mutate(s, 1), 1) == s
    @test quiver(s) === q
    @test cluster(s) == s.cluster
    @test exchange_matrix(q) == q.B
    @test n_mutable(q) == 3 && n_frozen(q) == 0 && symmetrizers(q) == [1, 1, 1]

    # Non-simply-laced tropical duality G^T D C = D (B2)
    qb2 = Quiver(:B, 2)
    sb2 = mutate(extend(Seed(qb2)), [1, 2, 1])
    D = [i == j ? qb2.d[i] : 0 for i in 1:2, j in 1:2]
    @test transpose(gmatrix(sb2)) * D * cmatrix(sb2) == D

    # Frozen-frozen block stays zero under mutation
    qgr = grassmannian(2, 5).quiver
    qgr1 = mutate(qgr, 1)
    @test all(iszero, qgr1.B[3:end, 3:end])

    # O(n^3) determinant and vertex-order-invariant is_affine_type
    @test is_finite_type(Quiver(:A, 13))
    B_aff1 = [0 0 0; 0 0 2; 0 -2 0]   # A1 ⊔ A1^(1)
    B_aff2 = [0 2 0; -2 0 0; 0 0 0]   # A1^(1) ⊔ A1
    @test is_affine_type(Quiver(B_aff1)) == is_affine_type(Quiver(B_aff2)) == true
    # Reducible non-simply-laced cartan_type throws InvalidArgument, not NotSkewSymmetrizable
    B_red = [0 1 0; -2 0 0; 0 0 0]
    @test_throws InvalidArgument cartan_type(Quiver(B_red, 3, [2, 1, 1]))

    # y_system on A1 has period h + 2 = 4
    @test y_system(Quiver(:A, 1)).period == 4

    # Block decomposition on A3 has no spurious :point block
    bd = block_decomposition(Quiver(:A, 3))
    @test bd !== nothing && all(b -> b.label !== :point, bd.blocks)

    # ks_dilog_adjoint works for negative sum(μ)
    w = quantum_dilog_word(Quiver(:A, 2), [1, 2, 1])
    adj_neg = ks_dilog_adjoint(w, [-1, 0]; truncation_degree = 3)
    @test haskey(adj_neg, [-1, 0])

    # MutationClass / ExchangeGraph iteration
    mc = mutation_class(Quiver(:A, 2))
    @test collect(mc) == mc.quivers
    eg = exchange_graph(Seed(Quiver(:A, 2)))
    @test collect(eg) == eg.seeds
end
