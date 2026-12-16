\ Degenerate bound x1 >= +inf; LightRat computed 0 * inf and, once that was
\ defined, other operations on the sentinel, which threw.
\ Before: GMP "optimal" | LightRat crashed: uncaught std::domain_error
\         "zero * infinity in LightRat::operator*="
\ Fix: arithmetic involving the sentinel gives the exact GMP result.
\ Expected: GMP "optimal" | LightRat "optimal"
\ NOTE: this input violates SoPlex preconditions; Debug builds assert for both
\ backends. The outcomes above are those of Release builds (assertions off).
Minimize
 obj: - 1 x3
Subject To
 c0: + 2 x1 + 1073741824 x3 <= 0.5
Bounds
 x1 >= +inf
 -inf <= x3 <= -2/7
End
