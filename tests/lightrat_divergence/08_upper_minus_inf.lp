\ Degenerate bound x1 <= -inf; LightRat computed inf - inf, which threw.
\ Before: GMP "unbounded" | LightRat crashed: uncaught std::domain_error
\         "infinity minus infinity in LightRat::operator-="
\ Fix: arithmetic involving the sentinel gives the exact GMP result
\ (inf - inf = 0).
\ Expected: GMP "unbounded" | LightRat "unbounded"
\ NOTE: this input violates SoPlex preconditions; Debug builds assert for both
\ backends. The outcomes above are those of Release builds (assertions off).
Maximize
 obj: + 123456789012 x0
Subject To
 c0: - 2/7 x1 - 1.25 x2 <= 1
Bounds
 2147483648 <= x1 <= -inf
End
