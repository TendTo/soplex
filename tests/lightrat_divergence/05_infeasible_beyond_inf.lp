\ x <= 1e101 and x >= 2e101: the row's lower side lies beyond +infinity.
\ LightRat first treated 1e101 as a finite bound ("infeasible"); once values
\ beyond 1e100 compared as infinite, it computed infinity * 0 and threw.
\ Before: GMP "error [unspecified]" | LightRat "infeasible", then a crash:
\         uncaught std::domain_error "infinity * zero in LightRat::operator*="
\ Fix: comparisons treat values beyond 1e100 as infinite; infinity * 0 = 0.
\ Expected: GMP "error [unspecified]" | LightRat "error [unspecified]"
\ NOTE: this input violates SoPlex preconditions; Debug builds assert for both
\ backends. The outcomes above are those of Release builds (assertions off).
Minimize
 obj: x
Subject To
 c1: x >= 2e101
Bounds
 0 <= x <= 1e101
End
