"""Exact arithmetic regression examples for the donor proposition (not its proof)."""
from fractions import Fraction as F

def psd(matrix):
    m = [list(map(F, row)) for row in matrix]
    for i in range(len(m)):
        x = m[i][i]
        if x < 0 or (x == 0 and any(m[i][j] for j in range(i+1, len(m)))):
            return False
        if x:
            for j in range(i+1, len(m)):
                for k in range(i+1, len(m)):
                    m[j][k] -= m[j][i]*m[i][k]/x
    return True

def check(p, q, r, s, w, p0, q0):
    a, b = p0-r, q0-w
    assert a >= 0 and b >= 0 and a+b >= s >= 1
    alpha = F(a,a+b)
    n = p+q+r+s+w
    labels = [j for j, size in enumerate((p,q,r,s,w)) for _ in range(size)]
    donor_p, donor_q = set(range(p0)), set(range(p,p+q0))
    raw = [[F(2*int(i==j)) for j in range(n)] for i in range(n)]
    for j in range(p+q,n):
        x = F(1) if labels[j]==2 else F(0) if labels[j]==4 else alpha
        for i in donor_p:
            raw[i][j]=raw[j][i]=2*x/p0
        for i in donor_q:
            raw[i][j]=raw[j][i]=2*(1-x)/q0
        assert sum(raw[i][j] for i in range(p+q))==2
    for i in range(n):
        for j in range(i):
            if (labels[i]-labels[j])%5 in (0,1,4) or (
              i not in donor_p|donor_q and j not in donor_p|donor_q):
                assert raw[i][j] == 0
    t = F(2,p+q)
    assert psd([[x-t for x in row] for row in raw])

if __name__ == "__main__":
    # Includes both zero-slack orientations and the exact saturation boundary.
    cases = ((6,6,2,3,2,4,4), (8,8,1,1,1,7,7),
             (2,4,1,2,1,1,3), (4,2,1,2,1,3,1), (4,4,2,2,2,3,3))
    for case in cases:
        check(*case)
    print(f"PASS {len(cases)} full rational PSD regression examples")
