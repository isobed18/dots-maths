#!/usr/bin/env python3
"""Exact A-max q257 checks for the twelve-site A4-B4-P-J2-Q pentagon."""
import base64,gzip,hashlib,json,runpy,sys
from collections import Counter
from itertools import combinations,product
from math import lcm
from pathlib import Path
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("check-base.py")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="bb6f2e1c8b6f4b0cf506f1203cb946d39cd3719b52c805376a74fa7e2d4e0342"
z=runpy.run_path(str(p))
globals().update({k:z[k] for k in ("A","B","P","J","Q","I","G","E","N","full","bits","mark","xedge","matrix","tangent","pd","canonical","floors","legal","orient","aggs","sign","a","F")})

def records(q,source=None):
    """B filled in both laws; P=8 automatically filled in a distinct x."""
    qs=set(bits(q))
    bins=[tuple(i for i in g if (i in qs)==b and i!=source)
          for g in G for b in (False,True)]
    if source is not None: bins += [(source,)]
    for m in orient:
        if m&q or not canonical(m,bins):continue
        if source is not None and not m&mark(N[source]):continue
        gg=[tuple(i for i in g if bool(m>>i&1)==b)for g in bins for b in (False,True)]
        avail=[range(len(g)+1) if g and g[0] not in B
               and g[0]!=8
               and ((g[0] not in qs)==bool(m>>g[0]&1)) else range(1) for g in gg]
        for counts in product(*avail):
            xs={i for g,k in zip(gg,counts) for i in g[:k]}
            if not legal(xs):continue
            zz=mark(qs&xs); d=bits(full^zz)
            if not all(mark(g)&~zz&(m if v>0 else m^full)for g,v in zip(aggs,sign)):continue
            ff=floors(qs)|floors(xs)
            if pd(tangent(matrix(m,floors=ff),d)):continue
            key=(mark(xs),m)
            if source is None:
                yield key,[],[]
                continue
            sig=lambda j:1 if m>>j&1 else -1
            anchor=d[-1]
            def basis(fn):return tuple(fn(j)-fn(anchor)for j in d[:-1])
            R=[basis(lambda j:1000*int(i==j)*sig(j))for i in d]
            R.extend(basis(lambda j:1000*v*(j in g))for g,v in zip(aggs,sign))
            for i in I:
                def c(j,upper):
                    if j==i:return 2000
                    if j not in N[i]:return 0
                    return 586 if (sig(j)>0)==upper else 242*((i,j) in ff or (j,i) in ff)
                if i not in xs or i==source:R.append(basis(lambda j:c(j,True)))
                if i not in qs:R.append(basis(lambda j:-c(j,False)))
            yield key,sorted(set(r for r in R if any(r))),basis(lambda j:-int(j in A))

CERT64="H4sIAAAAAAACA8VXS3bkMAjcz1m04CvQWfrl/tcYZLX1sR13el4mSTbIbaugChB6PDihUEJC2P7S44FJN/MjPUoSLrqZCCkTinK1MbmV9grSsInGp8S7/RGrfIFiQm07fRNFJ5Q82TYj2nfGNX06YqwoKN8ZmEwwl0FukPqdkcEEgzMMgZTEWjyRUEeCJ268IGMXG099mKyJ1FRs24/bZhl07EUK+1fdLMPEktCxbAGEo4TF9OlotytIs5vTCg3nE0Vwihcn2nDKXPTEmQvk5kLnM1zoNndpn7DYYBU9I7iMCAuDCtWXkioJIG9kDDsyKMe/+55ewTxkpdKKaFqxJNGsPIrqFCr971DtTka7VDRAuowBMmScJI3QVhml4XAEbPGLDi3jRyua3fZ8QSKPZcltK4TTk5yKQQGxTFBap0CUWhxBbQvY4xVm699QOTwID7NjhmdYz+K/E6BMPH+mhU38+1S6kxZV9cF/VP+NAPlSi0AZAvggfRaDeRWgFj94TsYmqNgTmivxprYlMSkqt0Xol82DU+GWJeM9Xz7S5OpSdg65wXQKdxzdV9sG86osq8YUR5IYtpxiBKNdVnxyB2sqjyZX+8WFA3vLOMh3UPBQUD3dZ4/CwcUjeOkRNo9IDKFo7Qt752WNblpkayZUkznSd+MwZ4/cFN2EsMxRIAVzaydhstjeTqZVrTnyzbHeTy6ooN+iwr6QGnaTKO+hy1kIaQ5wbGJZ89KDQAstPQgi/2npQeuTCAQIsoHj1IQIsJSpCTkzWVQV9SakkRBgTndN6KVqh5q519BW2nyhrXemT2ir/emlavlGw/fg+QAf0yzmQEdDW/GFSvDRUVJwzOrT3IShM3H43acnBI7znAo7YOOp97g+Cx62iQo7PonzQfKI8DkNf9HLyI+YJroL+k9e6smnfHpipyfl7Lf9LLunbS74trOXdSb/SXrl5NRXCL9IizrZ/yS/cHIKrxw/urkNB9HK6qQKEkf5GHej5in8fM67MftnbGXM8yKOKHIwE/WWVNNXvqz6FWLU9wa8Tz/rALROnut1ok8LsZ/E/WmfFlA1JjDSHv5Y9qvFMi1c4MeBbTFy5k79AonrktalLw7VG8/sELx0CJ9KsBSMUSx3JTDojQPKNyWm+eA4LGCRYs7UysuLx7C23UuilU2ri2Hhggn6LSbsdV7YTZa8By5nGaThzzeBqgHkGNZbwe634shAB9qnhGHn6fZV5/Ux/dty2L9k/ZDx9xrYGrcvgR5oOMUd/eol6/lGg/fQeUH/+PMX4wKGqLsSAAA="
dat=gzip.decompress(base64.b64decode(CERT64,validate=True))
assert hashlib.sha256(dat).hexdigest()=="dadbc3e73b973767418f0a2fe3a673d9820d6d890b5be85ac139715b7a289b92"
raw={(x,m):(R,g)for (x,m),R,g in records(257,0)}
assert len(raw)==42
used=set(); nn=0
for x,m,den,rr in json.loads(dat):
    k=(x,m); assert k in raw and k not in used and type(den)==int and den>0
    R,g=raw[k]
    assert len({i for i,_ in rr})==len(rr)
    assert all(type(i)==type(v)==int and 0<=i<len(R) and v>0 for i,v in rr)
    assert all(sum(v*R[i][j]for i,v in rr)==den*c for j,c in enumerate(g))
    used.add(k); nn+=len(rr)
assert set(raw)-used=={(k,1678)for k in (3,6,7,14,15)} and nn==276
print("q257: 37 exact marked duals; 276 positive integer multipliers; five mask-1678 scalar closures")

assert bits(1678)==(1,2,3,7,9,10)
K=a/(2-a*a/2)
L=(2-a*a-a*K)/(a*a)
D0=((2-a*a)/a-1)*L-1-a-a*K/2
gap=(2-3*a)*min(L,D0/3)-a*K
assert (2-a*a)/a>1 and L>0 and D0>0
assert gap==F(10589680972636147,34491498172960500)>0
print("q257 mask-1678 strict scalar margin",gap)
