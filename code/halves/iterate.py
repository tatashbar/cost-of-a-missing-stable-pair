"""Check uniform short-record losses used in the doubling theorem."""
from fractions import Fraction as Q
m, previous, I, D = 8, 10, 268, 20
losses = [51,84]
while m < 128:
    losses = [I**2-(I-L)**2 for L in losses]
    m, previous, I, D = 2*m, I, 3*I**2-2*previous**4, I*D
bounds = [Q(L*(I-2*L),m*D*I) for L in losses]
if not (bounds[0]>Q(2289,10000) and bounds[1]>Q(3135,10000)):
    raise ArithmeticError(bounds)
print('Tail bounds, rounded down to millionths:', [int(10**6*r) for r in bounds])
