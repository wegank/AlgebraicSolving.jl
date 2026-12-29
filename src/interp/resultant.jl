# TODO: remove this once the next version of Nemo is released
function _flint_discriminant(f::QQMPolyRingElem, i::Int)::QQMPolyRingElem
    R = parent(f)
    res = zero(R)
    @ccall Nemo.libflint.fmpq_mpoly_discriminant(res::Ref{QQMPolyRingElem}, f::Ref{QQMPolyRingElem}, (i - 1)::Int, R::Ref{QQMPolyRing})::Int
    return res
end

# TODO: remove this once the next version of Nemo is released
function _flint_resultant(f::QQMPolyRingElem, g::QQMPolyRingElem, i::Int)::QQMPolyRingElem
    R = parent(f)
    res = zero(R)
    @ccall Nemo.libflint.fmpq_mpoly_resultant(res::Ref{QQMPolyRingElem}, f::Ref{QQMPolyRingElem}, g::Ref{QQMPolyRingElem}, (i - 1)::Int, R::Ref{QQMPolyRing})::Int
    return res
end

# Specialize all but variable i and extract the univariate polynomial in that variable.
function _flint_specialize(
    R::QQPolyRing,
    f::QQMPolyRingElem,
    i::Int,
    vals::Vector{QQFieldElem}
)::QQPolyRingElem
    S = parent(f)
    @assert 1 <= i <= nvars(S) && length(vals) == nvars(S) - 1
    for (k, v) in enumerate(vals)
        j = k < i ? k : k + 1
        z = zero(S)
        ok = @ccall Nemo.libflint.fmpq_mpoly_evaluate_one_fmpq(z::Ref{QQMPolyRingElem}, f::Ref{QQMPolyRingElem}, (j - 1)::Int, v::Ref{QQFieldElem}, S::Ref{QQMPolyRing})::Cint
        @assert ok != 0 "fmpq_mpoly_evaluate_one_fmpq failed"
        f = z
    end
    p = zero(R)
    ok = @ccall Nemo.libflint.fmpq_mpoly_get_fmpq_poly(p::Ref{QQPolyRingElem}, f::Ref{QQMPolyRingElem}, (i - 1)::Int, S::Ref{QQMPolyRing})::Cint
    @assert ok != 0 "fmpq_mpoly_get_fmpq_poly failed"
    return p
end

function discriminant(
    f::QQMPolyRingElem,
    i::Int;
    nr_thrds::Int=1,
    show_progress::Bool=false,
    desc::String="Discriminant via interpolation"
)::QQMPolyRingElem
    R = parent(f)
    res = zero(R)
    n = degree(f, i)
    bb = if n > 0
        R_z, _ = polynomial_ring(QQ, :z; cached=false)
        sgn = isodd(div(n * (n - 1), 2)) ? -1 : 1
        function (v)
            p = _flint_specialize(R_z, f, i, v)
            @assert degree(p) == n
            return sgn * Nemo.resultant(p, derivative(p)) // leading_coefficient(p)
        end
    else
        vars = [gens(R)[1:i-1]; gens(R)[i+1:end]]
        v -> constant_coefficient(_flint_discriminant(evaluate(f, vars, v), i))
    end
    R′, _ = polynomial_ring(QQ, [symbols(R)[1:i-1]; symbols(R)[i+1:end]])
    deg_f = total_degree(f)
    # not tight, but should be good enough in practice
    d = fill(deg_f * deg_f, length(gens(R′)))
    lc = _change_ring(leading_coefficient(f, i), R′)
    res = newton(R′, bb, d, non_vanishing_poly=lc, nr_thrds=nr_thrds, show_progress=show_progress, desc=desc)
    @assert total_degree(res) <= deg_f * deg_f - deg_f
    res = _change_ring(res, R)
    return res
end

function resultant(
    f::QQMPolyRingElem,
    g::QQMPolyRingElem,
    i::Int;
    nr_thrds::Int=1,
    show_progress::Bool=false,
    desc::String="Resultant via interpolation"
)::QQMPolyRingElem
    @assert parent(f) == parent(g)
    R = parent(f)
    res = zero(R)
    bb = if degree(f, i) > 0 && degree(g, i) > 0
        R_z, _ = polynomial_ring(QQ, :z; cached=false)
        v -> Nemo.resultant(_flint_specialize(R_z, f, i, v), _flint_specialize(R_z, g, i, v))
    else
        vars = [gens(R)[1:i-1]; gens(R)[i+1:end]]
        function (v)
            f′ = evaluate(f, vars, v)
            g′ = evaluate(g, vars, v)
            return constant_coefficient(_flint_resultant(f′, g′, i))
        end
    end
    R′, _ = polynomial_ring(QQ, [symbols(R)[1:i-1]; symbols(R)[i+1:end]])
    deg_f = total_degree(f)
    deg_g = total_degree(g)
    # not tight, but should be good enough in practice
    d = fill(deg_f * deg_g + 1, length(gens(R′)))
    lc = _change_ring(leading_coefficient(f, i) * leading_coefficient(g, i), R′)
    res = newton(R′, bb, d, non_vanishing_poly=lc, nr_thrds=nr_thrds, show_progress=show_progress, desc=desc)
    @assert total_degree(res) <= deg_f * deg_g
    res = _change_ring(res, R)
    return res
end
