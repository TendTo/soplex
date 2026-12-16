\ Degenerate bound x2 >= +inf. GMP treats +inf as the number 1e100 and solves;
\ LightRat performed arithmetic with the sentinel in
\ _storeRealSolutionAsRational, which threw.
\ Before: GMP "optimal" | LightRat crashed: uncaught std::domain_error
\         "Operation involving infinity or negative infinity in LightRat."
\ Fix: arithmetic involving the sentinel gives the exact GMP result.
\ Expected: GMP "optimal" | LightRat "optimal"
\ NOTE: this input violates SoPlex preconditions; Debug builds assert for both
\ backends. The outcomes above are those of Release builds (assertions off).
Minimize
 obj: + 2 x2
Subject To
 c0: - 1.25 x1 + 2147483648 x2 <= 2
Bounds
 x2 >= +inf
End
