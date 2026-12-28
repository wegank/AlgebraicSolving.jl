mutable struct Atomic{T}
    @atomic x::T
end

@doc Markdown.doc"""
    _random_point(n::Int)

Generates a random point in $\mathbb{Z}^n$ with coordinates between 1 and 99.

**Note**: This is an internal function.
"""
function _random_point(n::Int)::Vector{Int}
    map(a -> 1 + abs(a) % 99, rand(Int, n))
end

@doc Markdown.doc"""
    _estimate_total_degree(R::QQMPolyRing, bb::Function; samples=5, retry=10, show_progress=false)

Estimate the total degree of the rational function corresponding to the black box function `bb` by evaluating it at random points and performing univariate Thiele interpolation.

**Note**: This is an internal function.
"""
function _estimate_total_degree(
    R::QQMPolyRing,
    bb::Function;
    samples::Int=5,
    retry::Int=10,
    show_progress::Bool=false
)::Tuple{Int,Int}
    t = length(gens(R))
    @assert t > 0
    R_z, _ = polynomial_ring(QQ, :z)
    total_degree_counts = Dict{Tuple{Int,Int},Int}()
    total = 0
    failures = 0
    while total < samples
        x = _random_point(t)
        try
            f = thiele(R_z, k -> bb(k .* x); retry=retry, show_progress=show_progress, offset=1)
            total_degree = (degree(denominator(f)), degree(numerator(f)))
            total_degree_counts[total_degree] = get(total_degree_counts, total_degree, 0) + 1
            total += 1
            failures = 0
            if findmax(total_degree_counts)[1] > samples ÷ 2
                break
            end
        catch e
            if isa(e, ThieleError)
                failures += 1
                if failures >= retry
                    throw(CuytLeeError("Failed to estimate the total degree: univariate interpolation failed on $(retry) consecutive random lines. Last error: $(sprint(showerror, e))"))
                end
                continue
            else
                rethrow(e)
            end
        end
    end
    return findmax(total_degree_counts)[2]
end

@doc Markdown.doc"""
    _homogenize(f::QQMPolyRingElem, d::Int)

Homogenize the given polynomial `f` to total degree `d` by multiplying each term by the appropriate power of the first variable.

**Note**: This is an internal function.
"""
function _homogenize(
    f::QQMPolyRingElem,
    d::Int
)::QQMPolyRingElem
    R = parent(f)
    C = MPolyBuildCtx(R)
    for i in 1:f.length
        exp = exponent_vector(f, i)
        @assert exp[1] == 0
        total_deg = sum(exp)
        exp[1] += d - total_deg
        @assert exp[1] >= 0
        push_term!(C, coeff(f, i), exp)
    end
    return finish(C)
end

@doc Markdown.doc"""
    cuyt_lee_shifted(R::QQMPolyRing, bb::Function; <keyword arguments>)

Compute the multivariate rational function corresponding to the black box function `bb` using Cuyt and Lee's interpolation algorithm.
This function assumes that a random shift has already been applied to the input of the black box function. It samples directions recursively using a total-degree simplex and retries unsuccessful directions within each prefix.

**Note**: This is an internal function. For a user-facing function that automatically applies random shifts, see `cuyt_lee`.
"""
function cuyt_lee_shifted(
    R::QQMPolyRing,
    bb::Function;
    retry::Int=10,
    nr_thrds::Int=1,
    show_progress::Bool=false,
    desc::String="Multivariate rational interpolation"
)::FracFieldElem{QQMPolyRingElem}
    # https://arxiv.org/pdf/1608.01902
    t = nvars(R)
    if t == 0
        return R(bb(QQFieldElem[])) // one(R)
    end
    R_z, _ = polynomial_ring(QQ, :z)
    d_den, d_num = _estimate_total_degree(R, bb; retry=retry, show_progress=show_progress)
    grid_degree = max(d_den, d_num)
    expected = binomial(grid_degree + t - 1, t - 1)
    max_attempts = retry * (t + 1) * expected
    attempts = Threads.Atomic{Int}(0)
    x = Vector{ZZRingElem}[]
    coeffs_den = Vector{QQFieldElem}[]
    coeffs_num = Vector{QQFieldElem}[]
    prog = ProgressBar(total=expected; desc=desc, enabled=show_progress)
    update!(prog, 0)

    function populate!(
        x::Vector{Vector{ZZRingElem}},
        coeffs_den::Vector{Vector{QQFieldElem}},
        coeffs_num::Vector{Vector{QQFieldElem}},
        prefix::Vector{ZZRingElem},
        axis::Int,
        degree::Int,
        offset::Int;
        workers::Int=1
    )::Bool
        if axis > t
            Threads.atomic_add!(attempts, 1) < max_attempts || return false
            f = try
                thiele(R_z, z -> bb(z .* prefix); retry=retry, show_progress=show_progress, offset=offset)
            catch e
                e isa ThieleError && return false
                rethrow()
            end
            p, q = numerator(f), denominator(f)
            if Nemo.degree(p) != d_num || Nemo.degree(q) != d_den
                return false
            end
            scale = constant_coefficient(q)
            iszero(scale) && return false
            push!(x, prefix)
            push!(coeffs_den, collect(coefficients(q)) ./ scale)
            push!(coeffs_num, collect(coefficients(p)) ./ scale)
            return true
        end

        start = length(x)
        candidate = 1
        remaining = degree
        failures = 0
        while remaining >= 0
            batch = min(workers, remaining + 1)
            if batch == 1
                if populate!(x, coeffs_den, coeffs_num, [prefix; ZZ(candidate)],
                    axis + 1, remaining, offset)
                    remaining -= 1
                    failures = 0
                else
                    failures += 1
                end
                candidate += 1
            else
                slices = [(empty(x), empty(coeffs_den), empty(coeffs_num)) for _ in 1:batch]
                accepted = fill(false, batch)
                Threads.@threads for j in 1:batch
                    accepted[j] = populate!(slices[j]..., [prefix; ZZ(candidate + j - 1)],
                        axis + 1, remaining - j + 1, j)
                end
                for j in 1:batch
                    candidate += 1
                    if !accepted[j]
                        # Later slices were tested with too small a degree budget.
                        failures += 1
                        break
                    end
                    slice_x, slice_den, slice_num = slices[j]
                    append!(x, slice_x)
                    append!(coeffs_den, slice_den)
                    append!(coeffs_num, slice_num)
                    remaining -= 1
                    failures = 0
                end
            end
            if axis == 2
                update!(prog, length(x))
            end
            if remaining >= 0 && (failures >= retry || attempts[] >= max_attempts)
                resize!(x, start)
                resize!(coeffs_den, start)
                resize!(coeffs_num, start)
                return false
            end
        end
        return true
    end

    try
        workers = clamp(nr_thrds, 1, Threads.nthreads())
        if !populate!(x, coeffs_den, coeffs_num, [ZZ(1)], 2, grid_degree, 1; workers=workers)
            throw(CuytLeeError("Failed to collect enough directions for simplex interpolation."))
        end
        @assert length(x) == length(coeffs_den) == length(coeffs_num) == expected
        update!(prog, expected)
    finally
        finish!(prog)
    end

    den = zero(R)
    num = zero(R)
    for i in 0:d_den
        y = [c[i+1] for c in coeffs_den]
        den += _homogenize(newton(R, x, y, i), i)
    end
    for i in 0:d_num
        y = [c[i+1] for c in coeffs_num]
        num += _homogenize(newton(R, x, y, i), i)
    end
    return num // den
end

@doc Markdown.doc"""
    cuyt_lee_with_shift(R::QQMPolyRing, bb::Function, shift::Vector{Int}; <keyword arguments>)

Compute the multivariate rational function corresponding to the black box function `bb` using Cuyt and Lee's interpolation algorithm,
with a given shift applied to the input of the black box function.

**Note**: This is an internal function. For a user-facing function that automatically applies random shifts, see `cuyt_lee`.
"""
function cuyt_lee_with_shift(
    R::QQMPolyRing,
    bb::Function,
    shift::Vector{Int};
    retry::Int=10,
    nr_thrds::Int=1,
    show_progress::Bool=false,
    desc::String="Multivariate rational interpolation"
)::FracFieldElem{QQMPolyRingElem}
    t = length(gens(R))
    if t == 0
        return R(bb(Vector{QQFieldElem}())) // one(R)
    end
    f_shifted = cuyt_lee_shifted(R, z -> bb(z .+ shift); retry=retry, nr_thrds=nr_thrds, show_progress=show_progress, desc=desc)
    x = gens(R) .- shift
    num = evaluate(numerator(f_shifted), x)
    den = evaluate(denominator(f_shifted), x)
    return num // den
end

@doc Markdown.doc"""
    cuyt_lee(R::QQMPolyRing, bb::Function; <keyword arguments>)

Compute the multivariate rational function corresponding to the black box function `bb` using Cuyt and Lee's interpolation algorithm.

# Arguments
- `R::QQMPolyRing`: the multivariate polynomial ring over the rationals.
- `bb::Function`: a black box function that takes a vector of rational numbers as input and returns a rational number as output.
- `initial_shift::Vector{Int}=_random_point(length(gens(R)))`: the initial shift to use for the interpolation.
- `retry::Int=10`: the maximum number of consecutive failures allowed when evaluating the black box function or interpolating the points.
- `nr_thrds::Int=1`: the number of threads to use when evaluating the black box function.
- `show_progress::Bool=false`: whether to show a progress bar while collecting points.
- `desc::String="Multivariate rational interpolation"`: the description to show in the progress bar.

# Example
```jldoctest
julia> using AlgebraicSolving

julia> using AlgebraicSolving.Interpolation

julia> R, _ = polynomial_ring(QQ, ["a", "b"]);

julia> f = t -> (t[1] + t[2])^2 / (t[1] - t[2])^2;

julia> cuyt_lee(R, f)
(a^2 + 2*a*b + b^2)//(a^2 - 2*a*b + b^2)
```
"""
function cuyt_lee(
    R::QQMPolyRing,
    bb::Function;
    initial_shift=_random_point(length(gens(R))),
    retry::Int=10,
    nr_thrds::Int=1,
    show_progress::Bool=false,
    desc::String="Multivariate rational interpolation"
)::FracFieldElem{QQMPolyRingElem}
    t = length(gens(R))
    if t == 0
        return R(bb(Vector{QQFieldElem}())) // one(R)
    end
    shift = initial_shift
    last_error = nothing
    for i in 1:retry
        try
            return cuyt_lee_with_shift(R, bb, shift; retry=retry, nr_thrds=nr_thrds, show_progress=show_progress, desc=desc)
        catch e
            if isa(e, CuytLeeError)
                last_error = e
                if show_progress
                    @warn "Interpolation failed, retrying with a different shift... Retries left: $(retry - i)"
                end
                shift = _random_point(t)
            else
                rethrow(e)
            end
        end
    end
    throw(CuytLeeError("Interpolation failed after maximum number of retries." *
                       (isnothing(last_error) ? "" : " Last error: $(last_error.msg)")))
end
