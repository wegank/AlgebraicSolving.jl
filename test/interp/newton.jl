using AlgebraicSolving.Interpolation

@testset "Interpolation -> Newton" begin
    R, (x, y, z) = polynomial_ring(QQ, [:x, :y, :z])
    n = 5
    xs = [ZZ(i) for i in 1:n]
    for f in [zero(R), one(R), x, y, z, x + z, y * z, x * y * (x + y + z)]
        @test newton(R, t -> evaluate(f, t), [n - 1, n - 1, n - 1]) == f
    end
end

@testset "Interpolation -> Newton (simplex)" begin
    R, (_, b, c) = polynomial_ring(QQ, [:a, :b, :c])
    x = Vector{ZZRingElem}[[7, 1, 1], [7, 1, 3], [7, 1, 5], [7, 3, 2], [7, 3, 4], [7, 6, 9]]
    for (f, d) in ((R(5), 0), (2*b + 3*c + 5, 1), (b^2 + b*c + c^2 + b + 1, 2))
        @test newton(R, x, [evaluate(f, t) for t in x], d) == f
    end
end
