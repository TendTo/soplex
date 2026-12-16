\ The lower bound is the exact rational value of the double -1e100, i.e. exactly
\ -infinity for GMP. LightRat stored it as a finite GMP rational, which was not
\ equal to the -inf sentinel, so the bound counted as finite.
\ Before: GMP "unbounded" | LightRat "optimal" with x3 = -1e100
\ Fix: comparisons treat values at or beyond +-1e100 as infinite.
\ Expected: GMP "unbounded" | LightRat "unbounded"
Maximize
 obj: - 3 x3
Subject To
Bounds
 -10000000000000000159028911097599180468360808563945281389781327557747838772170381060813469985856815104 <= x3 <= -3
End
