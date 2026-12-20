"""
    SparseElementaryDivisors

Computation of elementary divisors (i.e. the nonzero diagonal entries of the Smith normal form) of large sparse integer matrices.

The matrix is first reduced by exact sparse elimination (unit pivots with a Markowitz-style ordering, parallel pivot search and fill-in), and the remaining core is then passed to the function `elementary_divisors` of Hecke.

The methods come from the following references, detailed in the bibliography of the documentation:
- [Mar57] for the pivot score;
- [LO91] for the structured elimination;
- [DSV01] on the Smith normal form of large sparse integer matrices;
- [FHHJ17, FLI25] for Hecke and FLINT.

The main function is [`sparse_elementary_divisors`](@ref).

The settings of the computation can be adjusted through a [`ReductionConfig`](@ref) object, and the statistics of the computation can be stored in a [`ReductionStats`](@ref) object.

Matrices in Matrix Market format can be read and written with the [`read_matrix_market`](@ref) and [`write_matrix_market`](@ref) functions, respectively.

For comparison purposes, the computation of elementary divisors can be handed to a Magma installation, if available, through the function [`magma_elementary_divisors`](@ref).
"""
module SparseElementaryDivisors

using SparseArrays
import Hecke

export sparse_elementary_divisors, ReductionConfig, ReductionStats, CoefficientOverflowError, read_matrix_market, write_matrix_market, magma_elementary_divisors, timed_magma_elementary_divisors

# Public without being exported
# `public` was introduced in Julia 1.11, and the package supports Julia 1.10 (hence the following conditional)
@static if VERSION >= v"1.11.0-DEV.469"
    eval(Expr(:public, :DEFAULT_VALUE_TYPES, :ReductionTrace, :RowsData))
end

include("errors.jl")        # dedicated error (overflow of the coefficients)
include("solver.jl")        # core reduction
include("matrixmarket.jl")  # Matrix Market reader and writer
include("api.jl")           # public interface
include("magma.jl")         # comparison with Magma
include("diagnostics.jl")   # consistency checks and diagnostics

end # module
