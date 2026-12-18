"""Signature of a punctual configuration (all boxes at the origin): per colour, its scheme type and tangent form,
with forms compared across colours (projectively)."""
def vec(M): return [x for r in M for x in r]
def mm(A,B,p): n=len(A); return [[sum(A[i][k]*B[k][j] for k in range(n))%p for j in range(n)] for i in range(n)]
def rank(rows,p):
    M=[r[:] for r in rows]; r=0
    for c in range(len(M[0]) if M else 0):
        piv=next((i for i in range(r,len(M)) if M[i][c]%p),None)
        if piv is None: continue
        M[r],M[piv]=M[piv],M[r]; iv=pow(M[r][c],p-2,p); M[r]=[x*iv%p for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]%p:
                f=M[i][c]; M[i]=[(a-f*b)%p for a,b in zip(M[i],M[r])]
        r+=1
    return r
def norm(f,p):
    a,b=f[0]%p,f[1]%p
    if a: iv=pow(a,p-2,p); return (1,b*iv%p)
    return (0,1)
def colour_sig(X,Y,p):
    n=len(X)
    if n==1: return ('pt',None)
    S=[vec(mm(X,X,p)),vec(mm(X,Y,p)),vec(mm(Y,Y,p))]
    base=rank(S,p)
    forms=[(a,b) for a in range(p) for b in range(p) if (a,b)!=(0,0) and (a==1 or (a==0 and b==1))]
    rel=[f for f in forms if rank(S+[[ (f[0]*x+f[1]*y)%p for x,y in zip(vec(X),vec(Y))]],p)==base]
    if n==2:
        assert len(rel)==1; return ('d2',norm(rel[0],p))
    if n==3:
        if not rel: return ('fat3',None)
        assert len(rel)==1; return ('curv3',norm(rel[0],p))
    if n==4:
        if not rel: return ('n4nc',None)
        return ('curv4' if len(rel)==1 else 'n4?',norm(rel[0],p))
def signature(mats,cols,p):
    """mats: list of (X,Y) per slot; cols: colour index per slot"""
    ids={}; out=[]
    for c,(X,Y) in zip(cols,mats):
        k,f=colour_sig(X,Y,p)
        if f is not None:
            if f not in ids: ids[f]=len(ids)
            out.append((c,k,ids[f]))
        else: out.append((c,k,None))
    return tuple(out)
def parse(line):
    t=[int(x) for x in line.split()[1:]]; mats=[]; i=0
    while i<len(t):
        n=t[i]; i+=1
        X=[t[i+r*n:i+r*n+n] for r in range(n)]; i+=n*n
        Y=[t[i+r*n:i+r*n+n] for r in range(n)]; i+=n*n
        mats.append((X,Y))
    return mats
