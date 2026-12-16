"""Direct enumeration from the coefficient-tail criterion, independent of
the envelope, path, saturation and closed-form endpoint algorithms."""
from itertools import combinations_with_replacement, product
from random import Random
from collections import Counter
from Profiles import Model, coranks, endpoints, group, horizon

if not __debug__:
    raise RuntimeError("Enable assertions")


def partitions(n, top):
    if n==0:
        yield ()
    for i in range(1,min(top,n)+1):
        for e in partitions(n-i,i):
            yield (i,)+e


def tailok(d,v,c,e):
    if not d and 2*sum(e)!=v[0]:
        return False
    return all(z is None or 2*sum(e[(d+2*i-c)//2:])<=z
               for i,z in enumerate(v))


def lists(d,v,c,J):
    # At d>0 the first tail inequality bounds the number beyond
    # (d-c)/2 by floor(v[0]/2). Finite lengths may be cut at J.
    if d:
        for i in range(1+(d-c)//2+v[0]//2):
            for e in combinations_with_replacement(range(J,0,-1),i):
                if tailok(d,v,c,e):
                    yield e
    else:
        for e in partitions(v[0]//2,v[0]//2):
            if tailok(d,v,c,e):
                yield e


def pattern(c,e,J):
    return tuple(c*t+2*sum(min(t,z) for z in e) for t in range(J+1))


def delta(l,b,a):
    return l[b]-l[b-a]


def accept(l, obs):
    for b,a,low,high in obs:
        y = delta(l,b,a)
        if (low is not None and low>y) or (high is not None and high<y):
            return False
    return True


def conditioned(m, rows, obs, w, counts):
    good = [l for l in rows if accept(l,obs)]
    least = m.least(obs)
    if not good:
        assert least is None and not m.spectrum(*w,obs)
        counts["inconsistent"]+=1
        return
    counts["consistent"]+=1
    assert least==tuple(map(min,zip(*good))) and least in good
    witness = m.representatives(least)
    assert tailok(m.d,m.v,m.c,witness) and pattern(m.c,witness,m.J)==least
    assert set(m.spectrum(*w,obs))=={delta(l,*w) for l in good}


def test(d,v,c,J,rng,counts):
    m = Model(d,v,c,J)
    rows = {pattern(c,e,J):e for e in lists(d,v,c,J)}
    assert rows
    # For every t up to J-1 compare the criterion with injectivity to
    # level t on all profiles through J. Below the threshold there are
    # always witnesses which already differ at t+1.
    h = horizon(d, v, c)
    if c == coranks(d)[0]:
        assert horizon(d, v) == h
    for t in range(J):
        caps = {l[:t+1] for l in rows}
        separate = len(caps) == len(rows)
        assert separate == (h is not None and h<=t)
        if not separate:
            assert len({l[:t+2] for l in rows}) > len(caps)
        counts["horizons"] += 1
    counts["models"]+=1
    counts["profiles"]+=len(rows)
    if c==d:
        assert m.M in rows and all(all(x<=y for x,y in zip(l,m.M)) for l in rows)
    # Test every witness by direct tails, including extension past J.
    for l in rows:
        obs = [(b,b,k,k) for b,k in enumerate(l) if b]
        assert m.least(obs)==l
        e = m.representatives(l)
        assert tailok(d,v,c,e) and pattern(c,e,J)==l
    windows = [(b,a) for b in range(1,J+1) for a in range(1,b+1)]
    for b,a in windows:
        actual = {delta(l,b,a) for l in rows}
        low,high = endpoints(d,v,c,b,a)
        assert actual==set(range(low,high+1,2))==set(m.spectrum(b,a))
        counts["unconditional"]+=1
        # For a sample profile compare the image factors directly.
        l = rng.choice(sorted(rows))
        factors = [a]*c+[min(a,h-(b-a)) for h in rows[l] if h>b-a]*2
        obs = group(b,a,factors)
        assert accept(l,obs)
        conditioned(m,rows,obs,rng.choice(windows),counts)
    for _ in range(30):
        obs = []
        l = rng.choice(sorted(rows))
        for _ in range(rng.randint(1,4)):
            b,a = rng.choice(windows)
            center = delta(l,b,a)
            low = center+rng.randrange(-3,3)
            high = center+rng.randrange(-2,4)
            obs.append((b,a,low if rng.randrange(3) else None,
                        high if rng.randrange(3) else None))
        conditioned(m,rows,obs,rng.choice(windows),counts)
    if J==3:
        # All pairs of exact observed window sizes chosen among their
        # separate marginal sets, conditioned output at EVERY window.
        marks = [(b,a,k,k) for b,a in windows
                 for k in sorted({delta(l,b,a) for l in rows})]
        for pair in combinations_with_replacement(marks,2):
            for w in windows:
                conditioned(m,rows,pair,w,counts)
                counts["two_marks"]+=1
    if J==4:
        # Shortest variation path, including every ordered pair.
        for x,y in product(sorted(rows),repeat=2):
            u,vv = zip(*[(i-j,j-i) for i,j in zip(x,y)])
            a,b = max(u)//2,max(vv)//2
            def clamps(xx,yy,r):
                return [tuple(min(i,j+2*k) for i,j in zip(xx,yy)) for k in range(r+1)]
            path = clamps(x,y,a)[::-1]+clamps(y,x,b)[1:]
            assert path[0]==x and path[-1]==y
            assert len(path)==1+(max(u)-min(u))//2
            for z,t in zip(path,path[1:]):
                diff = [i-j for i,j in zip(z,t)]
                assert max(diff)-min(diff)==2 and t in rows
            counts["paths"]+=1


def main():
    rng = Random(247750)
    counts = Counter()
    seen = set()
    for J in [3,4,5]:
        for d in range(7):
            for v0 in ([0,2,4,6,8,10,12] if not d else [0,1,2,3,4]):
                tails = [(None,None,0),(None,),(1,0),(2,1,0),(0,)]
                if J==3:
                    tails = [(None,None,0),(1,0)]
                if J==4:
                    tails = [(None,None,0),(2,1,0)]
                for tail in tails:
                    v = (v0,)+tail
                    for c in coranks(d):
                        key = d,v,c,J
                        assert key not in seen
                        seen.add(key)
                        test(d,v,c,J,rng,counts)
    print("counts",sorted(counts.items()))
    m = Model(6,[0],2,4)
    a,b = (2,2,10,10),(4,4,20,20)
    assert m.least([a]) and m.least([b]) and m.least([a,b]) is None
    print("real relaxation example",m.least([a]),m.least([b]),m.least([a,b]))
    # Negative inputs. Odd v0, invalid constant, inadmissible c,
    # zero target, impossible list type, conflicting endpoints.
    for call in (lambda: Model(0,[3,0],0,1), lambda: Model(1,[None],1,1),
                 lambda: Model(2,[1],0,1), lambda: m.least([(1,0,None,1)]),
                 lambda: group(2,1,[2])):
        try:
            call()
            raise AssertionError("malformed input accepted")
        except ValueError:
            pass
    assert m.least([(1,1,3,2)]) is None
    print("negative controls",6)


if __name__=="__main__":
    main()
