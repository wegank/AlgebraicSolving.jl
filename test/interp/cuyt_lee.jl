using AlgebraicSolving.Interpolation
import Nemo: coeff

@testset "Interpolation -> Cuyt-Lee" begin
    R, (z1, z2) = polynomial_ring(QQ, [:z1, :z2])
    f = (3 + 2 * z1 + 4 * z2 + 7 * z1^2 + 5 * z1 * z2 + 6 * z2^2) // (1 + 7 * z1 + 8 * z2 + 10 * z1^2 + z1 * z2 + 9 * z2^2)
    @test cuyt_lee(R, t -> evaluate(f, t)) == f
    f = (3 + 2 * z1 + 4 * z2 + 7 * z1^2 + 5 * z1 * z2 + 6 * z2^2) // (z1 + z2 + 10 * z1^2 + z1 * z2 + 9 * z2^2)
    @test cuyt_lee(R, t -> evaluate(f, t)) == f
end

@testset "Interpolation -> Normal forms via Cuyt-Lee" begin
    R, (a, b, c) = polynomial_ring(QQ, [:a, :b, :c])
    _, (x,) = polynomial_ring(QQ, [:x])
    @test cuyt_lee(R, t -> coeff(divrem(x^3, [t[1] * x^2 + t[2] * x + t[3]])[2], 1)) == (b^2 - a * c) // a^2
end

@testset "Interpolation -> Cuyt-Lee (unlucky points)" begin
    R, (z1, z2) = polynomial_ring(QQ, [:z1, :z2])
    f = (3 + 2 * z1 + 4 * z2 + 7 * z1^2) // (1 + 7 * z1 + 8 * z2 + z1 * z2)
    # Every third evaluation of the black box is declared unlucky, so the
    # skipping logic is exercised regardless of the random points chosen.
    calls = Ref(0)
    hits = Ref(0)
    bb = function (t)
        calls[] += 1
        if calls[] % 3 == 0
            hits[] += 1
            throw(Interpolation.UnluckyPointError("unlucky point $t"))
        end
        evaluate(f, t)
    end
    @test cuyt_lee(R, bb) == f
    @test hits[] > 0
    # A black box that is degenerate everywhere must still fail, and terminate.
    @test_throws Interpolation.CuytLeeError cuyt_lee(R, t -> throw(Interpolation.UnluckyPointError("always unlucky")); retry=3)
    # Genuine errors are not mistaken for unlucky points.
    @test_throws ErrorException cuyt_lee(R, t -> error("genuine error"))
end

@testset "Interpolation -> Cuyt-Lee (simplex backtracking)" begin
    R, (a, b, c) = polynomial_ring(QQ, [:a, :b, :c])
    f = (1 + a + b * c + c^2) // (1 + a^2 + b^2 + c^2)

    function bb(t)
        x, y, z = t
        # The first slice accepts c = 1, then fails on three consecutive
        # directions. Its accepted sample must be discarded with the slice.
        if x == y && any(k -> z == k * x, 2:4)
            throw(Interpolation.UnluckyPointError("unlucky direction"))
        end
        return evaluate(f, t)
    end

    for nr_thrds in (1, 4)
        @test Interpolation.cuyt_lee_shifted(R, bb; retry=3, nr_thrds=nr_thrds) == f
        g = (a - b) // (1 + c^2)
        @test Interpolation.cuyt_lee_shifted(R, t -> evaluate(g, t); nr_thrds=nr_thrds) == g
    end
end
