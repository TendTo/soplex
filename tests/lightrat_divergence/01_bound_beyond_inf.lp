\ Upper bound 2e100 lies beyond the infinity threshold (1e100) but is not the
\ infinity value itself. GMP compares 2e100 >= 1e100 and treats the bound as
\ infinite; LightRat compared 2e100 < +inf sentinel and treated it as finite, so
\ its rational LP and floating-point LP disagreed on the bound type.
\ Before: GMP "unbounded" | LightRat "unknown" (Debug: assertion areLPsInSync)
\ Fix: comparisons treat values at or beyond +-1e100 as infinite.
\ Expected: GMP "unbounded" | LightRat "unbounded"
Minimize
 obj: - 1 x1
Subject To
Bounds
 -1 <= x1 <= 2e100
End
