"""D_n(Phi) for a nilpotent Phi on k^4 of given Jordan type, via dcount.c (orbit-reduced count
of n-dim quotient modules of F_q[x,y] (x) V with z acting by Phi).  Usage: dcount.py p n type..."""
import subprocess, sys, os
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))

def cent(n, name, q):
    GL = {1: q - 1, 2: (q*q - 1)*(q*q - q), 3: (q**3 - 1)*(q**3 - q)*(q**3 - q*q)}[n]
    return {'0': GL, '2': q*(q - 1), '21': q**3*(q - 1)**2, '3': q*q*(q - 1)}[name]

def D(p, n, jt):
    out = subprocess.run([os.environ.get('DCOUNT', os.path.expanduser('~/bin/dcount')), str(p), str(n)] + [str(b) for b in jt],
                         capture_output=True, text=True, check=True).stdout.split('\n')
    tot = Fr(0)
    for line in out:
        w = line.split()
        if not w:
            continue
        if w[2] == 'Ysum':
            tot += Fr(int(w[3]), cent(n, w[1], p))
        elif w[3] != '0' and w[4] == 'Zsum':
            tot += Fr(int(w[5]), cent(n, w[3], p))
        else:
            tot += Fr(int(w[7]), cent(n, w[5], p))
    return tot

if __name__ == '__main__':
    p, n = int(sys.argv[1]), int(sys.argv[2])
    print(p, n, sys.argv[3:], D(p, n, [int(b) for b in sys.argv[3:]]))
