#!/usr/bin/env python3
"""Exact rational margins for the E35 Gram, contact and swap bounds."""
from fractions import Fraction as F

a=F(293,500); alo=F(117,200); q=a*a; p=2-3*a
k=F(207,1000); z=F(1207,1000)
assert (2-a)**2<2<(2-alo)**2 and (2+F(17,20))**2>8
assert F(707,500)**2<2 and 2*q<1 and 3*q<F(121,100)
assert 3*(a+q)/4+F(1,2)<z and q/(2*p)<F(3,4)
J=a**3/(4-q); M=3*q/2+2*q/(4-q); g=(4*a-5*q)/2-J
assert M<1 and g>J*M/(2-M) and g>(4*J*M+2*J*M*M)/(4-4*M)
assert 2-3*q/2-F(2,13)>1 and a+F(8,13)*F(11,10)/2<1
assert F(3,10)>q/2 and 5-8*a>F(3,10)
assert 2-6*q*F(8,13)-q-q*q/2>0
assert (2*a/(2-a)+3*q/2)/(2-2*q)<F(11,10)
assert 2*q/(2-5*q/2)<F(61,100) and p>F(11,10)*q/2

def bounds(h):
    T=15*a-4*z-(2*(2-a)+(2+3*alo)*p)*h
    QR=(5*a-4*k-(2+alo)*p*h)**2+2*(5*a-2-(2+alo)*p*h)**2
    QC=3*a*T; N=4-a*T
    Pc=2-q*(F(5,2)+QR/(2*N)); Pe=2-q*(2+QC/(2*N))
    assert N>0 and Pc>0 and Pe>0
    return N,QR,Pc,Pe

_,_,Pc,Pe=bounds(F(0))
assert Pc*Pe>q*q/4
margins=[]
for i,m in enumerate((879,864,850,836,822,809,796,783,771)):
    l=F(i,100); u=min(F(i+1,100),F(43,500)); rho=u/k
    N,QR,Pc,Pe=bounds(l); omega=F(m,1000)
    assert (omega*N)**2>3*q*q*QR and omega>Pe*rho
    margin=Pc-q*q/(4*Pe)+Pe*rho*rho-2*omega*rho
    assert margin>0
    margins.append(margin)
print("E35 ALL RATIONAL GRAM/CONTACT/SWAP SLABS PASS",len(margins),min(margins))
