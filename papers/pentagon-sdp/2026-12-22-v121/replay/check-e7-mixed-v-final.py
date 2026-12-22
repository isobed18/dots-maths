from importlib import import_module
q=import_module('eleven-cut-screen')
G=(242,773,1034,276,1545,1793,1793,1793,234,242,244)
I=list(range(11))
V=(1<<5)|(1<<6)|(1<<7)
S=(1,4)
B=[s for s in range(1024) if not q.eliminated(q.basis(q.cut(G,s),I))]
mixed=[s for s in B if 0<(s&V).bit_count()<3]
assert len(B)==50 and mixed==[114,118,122,126,178,182,186,190,210,214,218,222]
assert all(all(((s>>i)&1)==int((s&V).bit_count()==2) for i in S) for s in mixed)
print('PASS E7 final mixed-V',len(B),len(mixed),mixed)
