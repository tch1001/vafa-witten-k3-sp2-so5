import json, os, sys
from dcount import D
F = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out', 'dvalues.json')
def load():
    return json.load(open(F)) if os.path.exists(F) else {}
if __name__ == '__main__':
    d = load()
    for p in map(int, sys.argv[1].split(',')):
        for jt in ('2 1 1', '2 2', '4'):
            for n in (1, 2, 3):
                key = f'{p}|{n}|{jt}'
                if key not in d:
                    v = D(p, n, [int(b) for b in jt.split()])
                    assert v.denominator == 1
                    d[key] = int(v)
                    json.dump(d, open(F, 'w'), indent=0)
        print(p, 'done', flush=True)
