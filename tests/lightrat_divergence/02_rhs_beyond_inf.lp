\ Same issue as 01 for a right-hand side: 2e100 was finite for LightRat,
\ infinite for GMP.
\ Before: GMP "unbounded" | LightRat "error [unspecified]"
\ Fix: comparisons treat values at or beyond +-1e100 as infinite.
\ Expected: GMP "unbounded" | LightRat "unbounded"
Maximize
 obj: + 1 x0
Subject To
 c0: + 1073741824 x0 <= 2e100
 c1: + 1 x0 >= 1
Bounds
End
