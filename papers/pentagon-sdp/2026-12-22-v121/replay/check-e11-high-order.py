from runpy import run_path
from sys import argv
q=run_path(argv[1])
G=(242,773,1162,788,1033,1537,1537,773,1162,234,372)
S=242
for x,y in ((586,542),(542,586),(586,586)):
 def entry(i,j):
    if i==j:return 2000
    p=tuple(sorted((i,j)))
    if p==(2,10):return x
    if p==(8,10):return y
    return 586 if G[i]>>j&1 and (S>>i^S>>j)&1 else 0
 assert q['eliminated']([[(entry(i,j)-entry(i,10)-entry(10,j)+entry(10,10),0)
                          for j in range(10)]for i in range(10)])
print('PASS: sole descending full-cut mask at high spoke endpoints')
