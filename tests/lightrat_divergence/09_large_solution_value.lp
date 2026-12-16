\ Valid LP whose solution has a value beyond 1e100: x1 >= 1e99 forces
\ x2 >= 1073741825e99 ~ 1.07e108. When the floating-point solution was stored
\ as rationals, LightRat::operator=(double) turned 1.07e108 into the infinity
\ sentinel (GMP keeps the exact finite value), and computing the objective
\ (sol._primal * maxObj with a zero objective coefficient) evaluated inf * 0.
\ Before: GMP "unbounded" | LightRat crashed: uncaught std::domain_error
\         "infinity * zero in LightRat::operator*="
\ Fix: infinity * 0 = 0; finite doubles beyond 1e100 stay exact.
\ Expected: GMP "unbounded" | LightRat "unbounded"
Minimize
 obj: - 1 x3
Subject To
 c1: - 1073741825 x1 + 1 x2 >= 1e99
Bounds
 1e99 <= x1 <= 1e101
End
