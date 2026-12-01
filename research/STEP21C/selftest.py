from fractions import Fraction as F
from chart_holdout import solve
b=(0,0,10000);axes=(0,1,2);uv=[(300,300),(700,700)]
assert solve((300,300,0),1,(0,0,1),1,b,axes,(0,0,100,1),800,uv)==[((F(10100),F(10100)),0)]
assert solve((300,300,0),1,(0,0,1),1,b,axes,(1,2,100,1),800,uv)==[((F(11000),F(11000)),0)]
assert solve((50,50,0),1,(0,0,1),1,b,axes,(0,0,0,1),800,uv)==[]
assert solve((900,900,0),1,(0,0,1),1,b,axes,(0,0,0,1),800,uv)==[]
b=(6000,0,10000)
assert solve((0,300,10000),1,(1,0,0),1,b,axes,(0,0,0,1),800,uv)==[((F(6100),F(6500)),0)]
assert solve((0,300,10001),1,(1,0,0),1,b,axes,(0,0,0,1),800,uv)==[]
assert solve((600,600,0),2,(0,0,2),2,(0,0,10000),axes,(1,0,1,2),800,uv)==[((F(20301,2),F(20301,2)),0)]
print("Step21C exact graph/support controls passed (not physical qualification).")
