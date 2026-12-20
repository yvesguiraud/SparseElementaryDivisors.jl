# User guide

```@meta
CurrentModule = SparseElementaryDivisors
```

This page explains how to use the function [`sparse_elementary_divisors`](@ref). The complete descriptions are in the [Reference manual](reference_manual.md).

## Input

The basic usage is

```julia
sparse_elementary_divisors(A)
```

where `A` is an integer matrix given in one of the following formats:
- a `SparseMatrixCSC` with integer entries (the fastest path);
- any other `AbstractSparseMatrix` or `AbstractMatrix{<:Integer}` (including dense matrices, adjoints and views), which the package first converts to a `SparseMatrixCSC` (which is less efficient);
- a matrix in a format provided by the Hecke package: `Hecke.SMat{ZZRingElem}` or `Hecke.ZZMatrix`;
- rows given one by one, as in `rows[r] = [(column, value), …]` with the columns strictly increasing, together with the size of the matrix, as in `sparse_elementary_divisors(rows, m, n)` or `sparse_elementary_divisors(m, n, rows)` (see [`RowsData`](@ref SparseElementaryDivisors.RowsData));
- the name of a file in Matrix Market format (see [Matrix Market files](@ref matrix-market) below).

Entries of any integer type are accepted, including `BigInt` and `ZZRingElem`. Rows given one by one are checked before the computation: an `ArgumentError` names the first fault (column out of range, unsorted or repeated column, wrong number of rows).

## Result

```julia
using SparseElementaryDivisors, SparseArrays

A = sparse([2 0 0; 0 3 0; 0 0 0])
sparse_elementary_divisors(A)    # BigInt[1, 6]
```

The result is the vector of the elementary divisors of `A`, in increasing order, each one dividing the next. In the example, this is `[1, 6]`, so that the Smith normal form of `A` is the diagonal matrix with entries ``1``, ``6`` and ``0``. The length of the returned vector is the rank of the matrix.

Elementary divisors are used for example to compute the homology of chain complexes of free abelian groups of finite rank. Consider such a complex

```math
\cdots \longrightarrow C_{n+1} \xrightarrow{d_n} C_n \xrightarrow{d_{n-1}} C_{n-1} \longrightarrow \cdots
```

whose differentials are given by their matrices in some bases. If ``c_n`` is the rank of ``C_n`` and ``e_1, \dots, e_{k_n}`` are the elementary divisors of ``d_n`` (so that ``k_n`` is the rank of ``d_n``), the homology in degree ``n`` is

```math
H_n(C_\bullet) = \ker d_{n-1} / \operatorname{im} d_n \;\cong\; \mathbb{Z}^{\,c_n - k_{n-1} - k_n} \oplus \bigoplus_{i=1}^{k_n} \mathbb{Z}/e_i\mathbb{Z}.
```

Note that the elementary divisors equal to ``1`` give trivial summands in the torsion part of the homology (but they are counted in the rank ``k_n``).

## Method

The matrix is stored both by rows and by columns, and reduced in three steps:
1. a structured elimination pivots on the rows and columns that have a single entry, when this entry is ``±1`` [LO91];
1. each following step chooses an entry ``±1`` of small Markowitz score ``(r - 1)(c - 1)`` [Mar57], where ``r`` and ``c`` are the numbers of entries of the corresponding row and column, then eliminates the row and the column, and runs the structured elimination again;
1. when no entry ``±1`` is left, the remaining matrix, called the *core*, is passed to `Hecke.elementary_divisors`, either as a sparse or a dense matrix.

Each encountered pivot ``±1`` gives an elementary divisor ``1``. The method suits matrices with many entries ``±1`` and few entries per row and column, such as the differentials of chain complexes coming from algebraic topology or group homology, where the core is small. When few pivots ``±1`` are available, most of the work is done by Hecke on a large core, and the package then brings little over Hecke alone.

The references are listed in the [Bibliography](bibliography.md).

## Integer types

During the elimination, the coefficients use machine integers (such as `Int32`s) or `BigInt`s. In the case of machine integers, the operations on them use checked arithmetic to avoid silent overflows that would lead to wrong results (this never happens with `BigInt`s). The keyword argument `value_type` can be used to specify the types of integers to be tried:

```julia
sparse_elementary_divisors(A; value_type = Int64)             # Int64 only
sparse_elementary_divisors(A; value_type = (Int64, Int128))   # Int64, then Int128
sparse_elementary_divisors(A; value_type = :auto)             # the default: Int32, Int64, Int128, BigInt
```

The integer types are tried in turn, in the order given, starting with the first one that is big enough for all the entries of the matrix. In case of an overflow, the computation restarts from the original input with the next type. Wider types cost more time and memory, and `BigInt` is much more expensive than `Int128`.

A [`CoefficientOverflowError`](@ref) is raised when the last type does not suffice (which cannot occur if the last type is `BigInt`). Signed integers of fixed width beyond `Int128`, such as `Int256` of [BitIntegers.jl](https://github.com/rfourquet/BitIntegers.jl), are accepted as well.

## Threads

The pivot search and the application of the pivots run in parallel when Julia is started with several threads, using `julia -t auto` or `julia -t N` where `N` is a specified number of threads.

The keyword `nworkers` of `sparse_elementary_divisors` sets the number of parallel tasks used, including the calling thread (`Threads.nthreads()`, by default); it can be lowered for example on small matrices, where the parallel steps do not bring much speed-up. The pivots are guaranteed to be chosen in the same order whatever the number of workers.

## Settings

The settings of the reduction are gathered in a value of type [`ReductionConfig`](@ref):

```julia
cfg = ReductionConfig(nworkers = 4, core_format = :sparse)
sparse_elementary_divisors(A; config = cfg)
sparse_elementary_divisors(A; config = cfg, nworkers = 1)     # nworkers = 1 wins
```

A `ReductionConfig` is an immutable value that can be kept and reused, for instance for all the differentials of a complex. Each of its fields can also be given directly as a keyword of `sparse_elementary_divisors`, which takes precedence over a configuration; an unknown keyword raises an `ArgumentError`.

The parameters of the pivot search change the order of the pivots, hence the time, the fill-in and the size of the coefficients; the other settings only change how the work is done.

The default values come from measurements on matrices like those of the [Benchmarks](benchmarks.md). Besides `nworkers`, the setting most often useful is `core_format`, fixing the format of the core matrix passed to Hecke: `:sparse`, `:dense`, or `:auto` (which chooses between sparse and dense, depending on the density and the size of the core).

## Statistics

To gather statistics on the reduction, use the keyword `stats` with a value of type [`ReductionStats`](@ref):

```julia
st = ReductionStats()
sparse_elementary_divisors(A; stats = st, verbose = true)
st.value_type          # the type retained
st.failed_attempts     # the attempts that overflowed: (type, unit pivots, seconds)
st.unit_pivots, st.core_size, st.core_format
```

The [`ReductionStats`](@ref) passed is filled in place with the following information:
- the integer type retained and the attempts that overflowed;
- the numbers of unit pivots and of pivot searches;
- the duration of each phase (structured elimination, pivot search, pivot application, core);
- the size and format of the core.

The keyword argument `verbose = true` displays the attempts that overflowed, the type retained and the size and format of the core.

## [Matrix Market files](@id matrix-market)

```julia
write_matrix_market("A.mtx", A; comment = "a small example")
B = read_matrix_market("A.mtx")
```

The method `sparse_elementary_divisors(path)` reads the file `path` with [`read_matrix_market`](@ref), which accepts the [Matrix Market](https://math.nist.gov/MatrixMarket/formats.html) formats `coordinate` and `array`, of type `integer` or `pattern` (and `real` when all the values are integers), `general`, `symmetric` or `skew-symmetric`.

The function [`write_matrix_market`](@ref) writes a matrix in the format `coordinate integer general`, entries sorted by row, then by column.

The values are read as `Int`: an entry beyond a machine word can be written, but not read back yet.

## Comparison with Magma

```julia
divs = magma_elementary_divisors(A; ssh_host = "myserver")      # or locally: magma_elementary_divisors(A)
divs, t = timed_magma_elementary_divisors(A; ssh_host = "myserver")
```

When Magma is available, locally or on a machine reachable by `ssh`, [`magma_elementary_divisors`](@ref) can be used to compute the elementary divisors of a matrix with Magma's function `ElementaryDivisors`. This can be useful for comparisons, or for some matrices that are still too large for the package.

The variant [`timed_magma_elementary_divisors`](@ref) also returns the time that Magma measures for that call.
