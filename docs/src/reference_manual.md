# Reference manual

```@meta
CurrentModule = SparseElementaryDivisors
```

```@docs
SparseElementaryDivisors
```

```@index
Pages = ["reference_manual.md"]
```

## The `sparse_elementary_divisors` function

```@docs
sparse_elementary_divisors
```

## Integer types and overflow

```@docs
SparseElementaryDivisors.DEFAULT_VALUE_TYPES
CoefficientOverflowError
```

## Settings and statistics

```@docs
ReductionConfig
ReductionStats
```

## Matrix Market files

```@docs
read_matrix_market
write_matrix_market
```

## Comparison with Magma

```@docs
magma_elementary_divisors
timed_magma_elementary_divisors
```

## Developer tools

Public names that are not exported: they are reached as `SparseElementaryDivisors.ReductionTrace` and `SparseElementaryDivisors.RowsData`.

```@docs
SparseElementaryDivisors.ReductionTrace
SparseElementaryDivisors.RowsData
```
