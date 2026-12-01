from fractions import Fraction as F
from observer_replay import nongrazing,select,read_hits
assert nongrazing((0,0,1),(0,0,1))
assert not nongrazing((0,0,1),(1,0,0))
assert not nongrazing((0,0,1),(4,0,1))
assert nongrazing((0,0,1),(3,0,1))
assert nongrazing((0,0,-7),(30,0,10))
# Equality case: n=(1,1,1,...) is not needed; exact threshold tested via rational squared products.
hits=[((F(10000),F(10010)),0),((F(10100),F(10110)),1),((F(11000),F(11010)),2)]
assert select(hits,{0:False,1:True,2:True})==([hits[1]],(2,1,1))
assert select(hits,{0:False,1:False,2:True})==(hits[:2],(2,0,2))
assert select([], {})==([],(0,0,0))
rec={"pixel":0,"overflow":False,"patch_intervals":[[12,["10000","10010"],["10005","10005"]]],"unions":{"square_zero":[["10005","10005"]],"square_band":[["10000","10010"]]}}
assert read_hits(rec,{12:0},0)["square_zero"]==[((F(10005),F(10005)),0)]
rec["unions"]["square_zero"]=[["10006","10006"]]
try:read_hits(rec,{12:0},0)
except ValueError:pass
else:raise AssertionError("bad union accepted")
print("Step18 incidence and history controls passed (not physical qualification).")
