####################
# Public interface #
####################

"""
    SparseElementaryDivisors.DEFAULT_VALUE_TYPES

The sequence of integer types tried by `value_type = :auto`, in increasing width: `(Int32, Int64, Int128, BigInt)`. `Int32` comes first because it saves time and memory on large matrices: on the differentials of the dual braid monoid of G₃₇, in trivial coefficients, it saves 20% of the time and 17% of the peak memory compared with `Int64`. Its failed attempts cost little when the coefficients grow, since their overflow comes early.
"""
const DEFAULT_VALUE_TYPES = (Int32, Int64, Int128, BigInt)

# Tests whether T is a signed integer type of fixed width: those of Base, or wider ones such as Int256 of BitIntegers.jl (their *_with_overflow methods give the checked arithmetic)
_is_fixed_width(T) = T <: Signed && isbitstype(T)

# Returns the sequence of types given by the keyword value_type, after checking it (throws an ArgumentError otherwise)
function _value_types(value_type)
    types = value_type === :auto ? DEFAULT_VALUE_TYPES :
            value_type isa Type ? (value_type,) :
            value_type isa Union{Tuple, AbstractVector} ? Tuple(value_type) :
            throw(ArgumentError("value_type must be :auto, an integer type or a sequence of " * "integer types (got $(repr(value_type)))"))
    isempty(types) && throw(ArgumentError("value_type: empty sequence of types"))
    for (i, T) ∈ enumerate(types)
        (T isa Type && (T === BigInt || _is_fixed_width(T))) ||
            throw(ArgumentError("value_type: $(repr(T)) is neither a signed integer type of " * "fixed width (Int8 to Int128, or wider ones such as Int256 of " * "BitIntegers.jl) nor BigInt"))
        if i > 1
            P = types[i - 1]
            (P !== BigInt && (T === BigInt || sizeof(T) > sizeof(P))) ||
                throw(ArgumentError("value_type: the types must be of strictly increasing width, " * "BigInt last (got $P before $T)"))
        end
    end
    return types
end

# Tests whether every input entry fits in T, where ext holds the extreme entries returned by _check_rows
function _fits(::Type{T}, ext) where T
    (T === BigInt || ext === nothing) && return true
    return typemin(T) <= ext.lo[3] && ext.hi[3] <= typemax(T)
end

# Returns the error for an input entry that does not fit in T (one of the two extreme entries)
function _input_overflow(::Type{T}, ext) where T
    r, c, v = ext.hi[3] > typemax(T) ? ext.hi : ext.lo
    return CoefficientOverflowError(T, 0, (r, c, BigInt(v)))
end

# Checks the input given row by row, in one pass over the entries, before any construction, since DualSparseMatrix writes with @inbounds and its merges assume strictly increasing column indices in each row
# Stops at the first fault, with an ArgumentError in terms of the matrix (row, column), whatever the form of the input
# Returns the extreme nonzero entries, (lo = (row, column, value), hi = (row, column, value)), used for the first type of the widening, or nothing if there is no nonzero entry
function _check_rows(rows::RowsData{V}, m::Int, n::Int) where V<:Integer
    (m >= 0 && n >= 0) ||
        throw(ArgumentError("m and n must be nonnegative (got m = $m, n = $n)"))
    length(rows) == m ||
        throw(ArgumentError("rows has $(length(rows)) rows but m = $m"))
    found = false
    lo_r = lo_c = hi_r = hi_c = 0
    local lo_v::V, hi_v::V   # set at the first nonzero entry (V may be abstract: no zero(V))
    for r ∈ 1:m
        row = rows[r]
        prev = 0
        for k ∈ eachindex(row)
            c, v = row[k]
            1 <= c <= n ||
                throw(ArgumentError("row $r (entry $k): column $c is outside 1:$n"))
            if c <= prev
                what = c == prev ? "column $c appears twice" : "column $c after column $prev"
                throw(ArgumentError("row $r (entry $k): $what; the columns of each row must be " * "strictly increasing (sparse(I, J, V) sorts and sums duplicates)"))
            end
            prev = c
            iszero(v) && continue
            if !found || v < lo_v
                lo_v = v; lo_r = r; lo_c = c
            end
            if !found || v > hi_v
                hi_v = v; hi_r = r; hi_c = c
            end
            found = true
        end
    end
    return found ? (lo = (lo_r, lo_c, lo_v), hi = (hi_r, hi_c, hi_v)) : nothing
end

# Tests whether v fits in an Int
# The values of the rows are Int when every entry fits a machine word, and BigInt otherwise (the conversions below then pass the type to a function barrier)
_fits_int(v) = typemin(Int) <= v <= typemax(Int)

# Returns the rows of A as vectors of (column, value) pairs sorted by increasing column (conversion from CSC)
_rows_data(A::SparseMatrixCSC{<:Integer}) = _rows_data(A, all(_fits_int, nonzeros(A)) ? Int : BigInt)

function _rows_data(A::SparseMatrixCSC{<:Integer}, ::Type{V}) where V
    m, n = size(A)
    rows = [Tuple{Int,V}[] for _ ∈ 1:m]
    rv = rowvals(A)
    nz = nonzeros(A)
    for j ∈ 1:n, k ∈ nzrange(A, j)
        v = nz[k]
        iszero(v) && continue
        push!(rows[rv[k]], (j, V(v)))
    end
    return rows
end

# Returns the rows of a sparse matrix of Hecke
_rows_data(S::Hecke.SMat{Hecke.ZZRingElem}) =
    _rows_data(S, all(row -> all(_fits_int, row.values), S.rows) ? Int : BigInt)

function _rows_data(S::Hecke.SMat{Hecke.ZZRingElem}, ::Type{V}) where V
    rows = Vector{Vector{Tuple{Int,V}}}(undef, Hecke.nrows(S))
    for (i, row) ∈ enumerate(S.rows)
        r = Tuple{Int,V}[]
        sizehint!(r, length(row.pos))
        for (c, v) ∈ zip(row.pos, row.values)
            iszero(v) || push!(r, (Int(c), V(v)))
        end
        rows[i] = r
    end
    return rows
end

# Returns the rows of a dense matrix of Flint
function _rows_data(A::Hecke.ZZMatrix)
    m, n = Hecke.nrows(A), Hecke.ncols(A)
    V = all(_fits_int(A[i, j]) for i ∈ 1:m, j ∈ 1:n) ? Int : BigInt
    return _rows_data(A, V)
end

function _rows_data(A::Hecke.ZZMatrix, ::Type{V}) where V
    m, n = Hecke.nrows(A), Hecke.ncols(A)
    rows = Vector{Vector{Tuple{Int,V}}}(undef, m)
    for i ∈ 1:m
        r = Tuple{Int,V}[]
        for j ∈ 1:n
            v = A[i, j]
            iszero(v) || push!(r, (j, V(v)))
        end
        rows[i] = r
    end
    return rows
end

"""
    sparse_elementary_divisors(
        A;
        value_type = :auto,
        config::ReductionConfig = ReductionConfig(),
        stats::Union{ReductionStats,Nothing} = nothing,
        verbose::Bool = false,
        settings...
        )

    sparse_elementary_divisors(
        rows::RowsData{<:Integer},
        m::Int,
        n::Int;
        kwargs...
        )

    sparse_elementary_divisors(
        m::Int,
        n::Int,
        rows::RowsData{<:Integer};
        kwargs...
        )

    sparse_elementary_divisors(
        path::AbstractString;
        kwargs...
        )

Returns the elementary divisors of the integer matrix `A`, that is, the nonzero diagonal entries of its Smith normal form, in increasing order: a vector `d::Vector{BigInt}` such that each `d[i]` divides `d[i + 1]`.

The matrix can be given in the following forms:
- a `SparseMatrixCSC`, the fast path;
- any other `AbstractSparseMatrix` or `AbstractMatrix{<:Integer}`, which is converted;
- a Hecke matrix, `Hecke.SMat{ZZRingElem}` or `Hecke.ZZMatrix`;
- row by row: `rows[r]` is the vector of the `(column, value)` pairs of the row `r`, with columns in `1:n` and strictly increasing, for an `m × n` matrix; zero values are allowed and ignored, and the values can be of any integer type, entries beyond a machine word included;
- the name of a file in Matrix Market format (see [`read_matrix_market`](@ref)).

The input is checked before the computation: an `ArgumentError` names the first fault (column out of range, unsorted or repeated column, wrong number of rows). Unsorted triplets can go through `sparse(I, J, V)`, which sorts them and sums the duplicates.

The keyword arguments are the following:
- `value_type`: the integer type or types of the coefficients during the elimination, with checked arithmetic. With `:auto`, the default, the types of `SparseElementaryDivisors.DEFAULT_VALUE_TYPES`, `(Int32, Int64, Int128, BigInt)`, are tried in turn, starting with the first one that holds all the entries, and the computation restarts from the input with the next type after an overflow; each matrix is treated independently, and a failed attempt costs its time. A type (`value_type = Int64`) uses that type only, and a sequence (`value_type = (Int64, Int128)`) tries its types in turn. The accepted types are the signed integers of fixed width (`Int8` to `Int128`, or wider ones such as `Int256` of BitIntegers.jl), in strictly increasing width, with `BigInt` last. When the last type does not suffice, a [`CoefficientOverflowError`](@ref) is raised.
- `config`: the settings of the reduction, a [`ReductionConfig`](@ref) (pivot search, parallelism, format of the core, memory), the same for all the attempts of the widening.
- `settings...`: any field of `ReductionConfig`, given directly as a keyword, which takes precedence over `config`. The most common ones are `nworkers`, the number of parallel tasks (by default `Threads.nthreads()`; start Julia with `-t auto` or `-t N`; the result does not depend on it), and `core_format` (`:auto`, `:sparse` or `:dense`), the format of the core passed to Hecke. An unknown keyword raises an `ArgumentError`.
- `stats`: a [`ReductionStats`](@ref), reset then filled in place with the type retained, the failed attempts, the counters, the times and the core.
- `verbose`: if `true`, the attempts that overflowed, the type retained, and the size and format of the core are printed.

Two developer tools are also accepted as keywords: `trace`, a `SparseElementaryDivisors.ReductionTrace`, which receives the trajectory fingerprint of the attempt retained, and `probe`, a function of no argument called after each Markowitz pivot.

The method has three steps:
1. a structured elimination (LaMacchia and Odlyzko 1991) pivots on the rows and columns of degree one whose entry is ±1;
1. each following step pivots on an entry ±1 of small Markowitz score ``(r - 1)(c - 1)`` (Markowitz 1957), where ``r`` and ``c`` are the numbers of entries of its row and of its column, and the structured elimination runs again;
1. each pivot ±1 gives an elementary divisor 1, and the core that remains, with no entry ±1 left, goes to `Hecke.elementary_divisors` (Fieker, Hart, Hofmann and Johansson 2017; FLINT).

On the Smith normal form of large sparse integer matrices, in particular from homology, see Dumas, Saunders and Villard (2001). The references are in the bibliography of the documentation.
"""
function sparse_elementary_divisors(
    rows::RowsData{<:Integer},
    m::Int,
    n::Int;
    value_type = :auto,
    config::ReductionConfig = ReductionConfig(),
    stats::Union{Nothing, ReductionStats} = nothing,
    trace::Union{Nothing, ReductionTrace} = nothing,
    probe = nothing,
    verbose::Bool = false,
    settings...
    )

    stats === nothing || _reset!(stats)
    types = _value_types(value_type)
    cfg = _with_settings(config, settings)
    ext = _check_rows(rows, m, n)
    first_type = findfirst(T -> _fits(T, ext), types)
    first_type === nothing && throw(_input_overflow(last(types), ext))
    d = _reduce_and_divisors_widening(rows, m, n, types[first_type:end]; config = cfg, trace, stats, probe, verbose)
    return BigInt.(d)
end

# Form (m, n, rows), with the same order of objects as in the saved test files
sparse_elementary_divisors(m::Int, n::Int, rows::RowsData{<:Integer}; kwargs...) =
    sparse_elementary_divisors(rows, m, n; kwargs...)

function sparse_elementary_divisors(A::SparseMatrixCSC{<:Integer}; kwargs...)
    m, n = size(A)
    return sparse_elementary_divisors(_rows_data(A), m, n; kwargs...)
end

# Other types of sparse matrices (from other packages), converted to SparseMatrixCSC
sparse_elementary_divisors(A::AbstractSparseMatrix{<:Integer}; kwargs...) =
    sparse_elementary_divisors(SparseMatrixCSC(A); kwargs...)

# Dense matrices and wrappers (Adjoint, Transpose, views, …), converted to sparse matrices
sparse_elementary_divisors(A::AbstractMatrix{<:Integer}; kwargs...) =
    sparse_elementary_divisors(sparse(A); kwargs...)

# Matrices of Hecke
function sparse_elementary_divisors(S::Union{Hecke.SMat{Hecke.ZZRingElem},Hecke.ZZMatrix}; kwargs...)
    return sparse_elementary_divisors(_rows_data(S), Hecke.nrows(S), Hecke.ncols(S); kwargs...)
end

# Files in Matrix Market format
sparse_elementary_divisors(path::AbstractString; kwargs...) =
    sparse_elementary_divisors(read_matrix_market(path); kwargs...)
