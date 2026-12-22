"""Exact scalar bounds for the q42 two-law and F-synthetic arguments."""
from fractions import Fraction as F
a=F(293,500)
d=4*a-2; W=(2+3*a)*(4-2/a)
J=3*a*a+(W-3*a)**2
p=1/a-F(3,2); delta=2-3*a; g=2-2*a*a
ell=F(1,2)+a*a/(4*g)
S=2-(F(1,2)+3*a*a/(4*g))*J
tau=F(49,100); j=F(111,100)
assert S>0 and j*j>J and 3*a**3/(4*g)<1
assert [(2*a-1)/t-a+2*a*t for t in (p,F(1,2))]==[F(7396,15125),F(43,125)]
assert F(7396,15125)<tau
margin=2-2*d*d/g-(tau+2*d*j/g)**2/(2*S)-a*a*ell-3*a*a/S
contr=2-a*a/2-3*a*a/(2-J/2)-3*a**4/(4*delta)
assert margin==F(21760985277909381591273081,97937165151362282954000000)>0
assert contr==F(215363492670733183121,299626788026500000000)>0
print('q42 strict contrast margin',margin,'omitted live-B contradiction margin',contr)
