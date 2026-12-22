"""E15 degree-legal support census and prior/final partition."""
I=tuple(range(11))
groups=((0,10),(1,5,6,7),(2,8,9),(3,),(4,))
assert sorted(sum(groups,()))==list(I)
G=tuple(sum(1<<j for j in groups[(k-1)%5]+groups[(k+1)%5])
        for i in I for k in range(5) if i in groups[k])
assert G==(242,1797,234,788,1033,1797,1797,1797,234,234,242)
masks=tuple(sum(1<<j for j in g) for g in groups)
def profile(o):return tuple((o&m).bit_count() for m in masks)
supports=[o for o in range(2048) if 2<=o.bit_count()<=5
          and all((G[i]&~o).bit_count()>=4 for i in I if o>>i&1)]
canon={}
for o in supports:canon.setdefault(profile(o),o)
old=(3,6,9,10,11,34,42,98,106,226,234,1025,1029,1033)
end=(5,260,261,772,773,1285,1797)
assert len(supports)==83 and len(canon)==21
assert set(canon.values())==set(old+end)
print('E15:',len(supports),'labeled masks;',len(canon),'profiles;',old,'+',end)
