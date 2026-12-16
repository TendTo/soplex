\ Left-hand side equal to the exact rational value of -1e100 (see 03); LightRat
\ then performed arithmetic between this value and the infinity sentinel.
\ Before: GMP "unbounded" | LightRat crashed: uncaught std::domain_error
\         "Operation involving infinity or negative infinity in LightRat."
\ Fix: comparisons treat values at or beyond +-1e100 as infinite.
\ Expected: GMP "unbounded" | LightRat "unbounded"
Maximize
 obj: + 2 x0
Subject To
 c0: - 3 x0 >= -10000000000000000159028911097599180468360808563945281389781327557747838772170381060813469985856815104
 c1: - 1 x0 <= 1
 c2: + 1073741823 x0 >= 1073741823
Bounds
End
