import zipfile,re,pathlib
o=pathlib.Path('outputs')
files=['strict-rank-one.html','k3-nonzero-flux.html','k3-complex-charge-one.html','k3-model-test.html',
       'su2-reproduction-and-sp2-audit.html','sp2-so5-first-test.html','K3FirstTest.lean','k3-model-test.json','k3-model-test.py',
       'k3-charge-one-check.py','k3-field-check.py','sp2-so5-first-test.py','su2-joyce-song-audit.py','su2-joyce-song-audit.json']
p=o/'k3-counting-test.zip'
intro="""K3 counting test, 14 December 2026

Open k3-model-test.html in a browser first. The four research pages link to one another. The earlier SU(2) audit and modular proof are included for reference. The numbers are candidate mathematical counts and have no established physical interpretation. The proof of the local geometry and the comparisons between compactifications need independent review.

The following commands require Python 3.9 or later with its standard library.

python3 k3-model-test.py
python3 k3-charge-one-check.py
python3 k3-field-check.py
python3 sp2-so5-first-test.py

For the integer and rational identities use Lean 4.33.1 with its standard library.

lean +leanprover/lean4:v4.33.1 K3FirstTest.lean

The scripts verify arithmetic consequences of geometric inputs. They cannot decide which counting rule matches localization.
"""
with zipfile.ZipFile(p,'w',zipfile.ZIP_DEFLATED) as z:
 z.writestr('READ-ME.txt',intro)
 for f in files:
  s=(o/f).read_text()
  if f=='sp2-so5-first-test.html':
   s=s.replace('<a href="sp2-hall-sector-research.html">provisional model in §5</a>', 'earlier provisional model discussed in <a href="k3-model-test.html">the counting test, §7</a>')
  if f.endswith('.html'):
   for link in re.findall(r'href="(.*?)"',s):
    if link.startswith('https:'): continue
    page, _, target=link.partition('#')
    assert page in files,(f,link)
    if target: assert f'id="{target}"' in (o/page).read_text()
  z.writestr(f,s)
with zipfile.ZipFile(p) as z:
 assert z.testzip() is None
 print(len(z.namelist()),'files, local links and archive verified')
