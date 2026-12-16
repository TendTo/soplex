\ Valid LP: x0 >= -1e99 and the row activity reaches ~1073741823 * -1e99,
\ beyond -1e100. As in 09, the finite double became the infinity sentinel, and
\ arithmetic on it threw.
\ Before: GMP "unbounded" | LightRat crashed: uncaught std::domain_error
\         "Operation involving infinity or negative infinity in LightRat."
\         (Debug: assertion x > R(-infinity) in SPxSolverBase::computeFrhs)
\ Fix: finite doubles beyond 1e100 stay exact; arithmetic involving the
\ sentinel gives the exact GMP result.
\ Expected: GMP "unbounded" | LightRat "unbounded"
Maximize
 obj: - 1 x0 + 7 x2
Subject To
 c0: + 1073741823 x0 - 3 x2 + 1 x3 <= 1
Bounds
 x0 >= -1e99
 x2 free
End
