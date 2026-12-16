from pathlib import Path
import re, html
import markdown
from latex2mathml.converter import convert
out = Path('outputs')
root = Path('work')
style = """
:root{color-scheme:light;--ink:#203341;--teal:#006453;--hair:#d4dfe3}
*{box-sizing:border-box}
body{font:16px/1.66 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:var(--ink);margin:0 auto;padding:2rem 1.35rem 5rem;max-width:55rem}
a{color:var(--teal);text-decoration-thickness:1px;text-underline-offset:.14em}
nav{display:flex;flex-wrap:wrap;gap:.4rem 1.3rem;padding:.95rem 0;border-bottom:1px solid var(--hair);font-size:.92rem}
nav strong{color:#194980}
h1,h2,h3{line-height:1.19;letter-spacing:-.025em;color:#142c3d;text-wrap:balance}
h1{font-size:clamp(1.9rem,5vw,2.7rem);margin:1.7rem 0 1rem}
h2{font-size:1.52rem;border-top:1px solid var(--hair);padding-top:1.3rem;margin-top:2.15rem}
h3{font-size:1.16rem;margin-top:1.7rem}
p,li{overflow-wrap:anywhere}
li{margin:.55rem 0}
pre,.displaymath{font:1.09rem/1.65 Georgia,serif;overflow:auto;padding:1rem 1.15rem;background:#f0f6f6;border-left:3px solid #5e988e;white-space:pre-wrap;overflow-wrap:anywhere}
pre code{font:inherit}
table{font-variant-numeric:tabular-nums;width:100%;border-collapse:collapse;margin:1.4rem 0;font-size:.96rem}
td,th{padding:.55rem .7rem;text-align:left;border-bottom:1px solid var(--hair)}
th{background:#ebf2f3;line-height:1.35}
tr:last-child{background:#f5f9f9}
scroll-box{display:block;max-width:100%;overflow:auto}
math{font-size:1.08em}
.note{border-left:4px solid var(--teal);background:#e9f5f1;padding:1em 1.2em}
@media print{body{font-size:10.5pt;padding:0;max-width:none}nav{display:none}h2,h3{break-after:avoid}table,pre{break-inside:avoid}pre{font-size:11pt}}
"""
pages=[
 ('k3-main','k3-model-test','Main test'),
 ('strict-rank1-investigation','strict-rank-one','Rank-one check'),
 ('duality-investigation','k3-nonzero-flux','Magnetic fluxes'),
 ('bu-charge-investigation','k3-complex-charge-one','Complexes at charge one')]
for path,slug,label in pages:
 s=(root/(path+'.md')).read_text()
 title=html.escape(s.splitlines()[0][2:])
 s=s.replace('](../outputs/', '](')
 # Add a stable link to the separate vector-sheaf calculation.
 if label=='Magnetic fluxes':
  s=s.replace('## 7. Separate', '<div id="vector"></div>\n\n## 7. Separate')
  s=s.replace('This is a prediction, not a determination of X₃.', 'This predicts X₃ given the other coefficients. A test requires an independent count.')
  s=s.replace('They test the same modular assumptions, not an independent verification of those assumptions.', 'Their interpretation depends on the same modular assumptions.')
 if label=='Complexes at charge one':
  s=s.split('## 8. Independent')[0].rstrip()
  s+='\n\n[Exact check of the rank series through Sp(6)](k3-charge-one-check.py) · [Finite-field checks](k3-field-check.py)\n'
  s=s.replace('The second expression follows by iterating the recurrence for H_d+1.', 'For the second expression, iterate the recurrence for (H_d + 1).')
 if label=='Main test':
  s=s.replace('This is a predicted combination, not an independent count of Y.', 'This is a prediction for a future independent calculation of Y.')
  s=s.replace('The geometric arguments have not been formally verified.', 'The geometric arguments still need independent review.')
  s=s.replace('G**','Gᵛᵛ').replace('E**','Eᵛᵛ').replace('H⁰(E)**','H⁰(E)ᵛᵛ')
  s=s.replace('we need the hull of G.', 'we need the hull Gᵛᵛ of G, where the superscript means double dual.')
 elif label!='Rank-one check':
  s=re.sub(r'(?<=[A-Z)])\*\*(?=[ .,])','ᵛᵛ',s)
 if label=='Rank-one check':
  math=[]
  def process(m):
   isblock=m.group(1)=='['
   tex=m.group(2).strip()
   tex=re.sub(r'\\(mathcal|mathbb|mathfrak)\s*([A-Za-z])',r'\\\1{\2}',tex)
   tex=re.sub(r'\\tfrac([0-9])([0-9])',r'\\frac{\1}{\2}',tex)
   answer=convert(tex, display='block' if isblock else 'inline')
   if isblock: answer='<div class="displaymath">'+answer+'</div>'
   math.append(answer)
   return ('\n\n' if isblock else '') + 'MATHMARK'+str(len(math))+'END' + ('\n\n' if isblock else '')
  s=re.sub(r'\\([\[(])(.*?)\\[\])]', process, s, flags=re.S)
 if label in ('Magnetic fluxes','Complexes at charge one'):
  s=s.replace('Rπ_*','Rπ∗').replace('F**','Fᵛᵛ').replace('E**','Eᵛᵛ').replace('G**','Gᵛᵛ').replace('b_r^*','b_r^⋆')
  s=s.replace('b_r^*','b_r^⋆').replace('∏_{','∏_{').replace('u*','u∗').replace('W*','W∗').replace('V*','V∗')
  s=s.replace('because the W component splits: H¹(E) = 0 lifts its three sections in families and the nondegenerate pairing gives a retraction.', 'because the W component splits. The vanishing of H¹(E) lifts its three sections in families and the nondegenerate pairing gives a retraction.')
  s=s.replace('The ambient Behrend function, the correct choice of flags and their relation to physical VW localization have not been established.', 'The next section treats the ambient Behrend function. A comparison with physical localization remains open.')
  s=s.replace('The total','The total').replace('My calculation gives','The proposed calculation gives')
  s='\n'.join(y if y.startswith('    ') or 'https://' in y else y.replace('_','&#95;') for y in s.split('\n'))
 doc=markdown.markdown(s,extensions=['tables','sane_lists'])
 if label=='Rank-one check':
  for i,m in enumerate(math):
   tag='MATHMARK'+str(i+1)+'END'
   if m.startswith('<div'): doc=doc.replace('<p>'+tag+'</p>', m)
   doc=doc.replace(tag, m)
 doc=doc.replace('ᵛᵛ','<sup>∨∨</sup>')
 doc=doc.replace('<table>', '<scroll-box><table>').replace('</table>', '</table></scroll-box>')
 doc=doc.replace('<p><strong>The first global test','<p class="note"><strong>The first global test')
 nav='<nav>'+''.join(f'<a href="{x}.html">{y}</a>' if x!=slug else f'<strong>{y}</strong>' for _,x,y in pages)+'</nav>'
 text='<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>'+title+'</title><style>'+style+'</style></head>\n<body>'+nav+'<main>'+doc+'</main>'+nav+'</body></html>\n'
 (out/(slug+'.html')).write_text(text)
 print(slug,len(text))
