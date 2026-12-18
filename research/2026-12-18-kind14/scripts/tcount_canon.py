def canon(line):
    pat,w,pu=line.rsplit(' ',2); slots=pat.split(','); prof={}
    for i,sl in enumerate(slots):
        for t in sl.split('.'):
            if not t: continue
            if t not in prof: prof[t]=[0]*len(slots)
            prof[t][i]+=1
    key=sorted(((('r' if t[0]=='r' else 'q%d'%(t.count('_')-1)),)+tuple(v) for t,v in prof.items()))
    return ' '.join(''.join(map(str,k)) for k in key)+' '+w+' '+pu
