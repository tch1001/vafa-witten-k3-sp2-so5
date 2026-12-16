"""Reproduce SU(2), c2=2 from the Joyce-Song pair strata.
Inputs: e(K3)=24; TT Lemma 5.19, pair-stratum geometry, Behrend signs,
and the Joyce-Song extraction identity (5.18). No eta coefficients input.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
EULER=24

def count(m):
    strata={
        'distinct_points_split':m*m*(EULER*EULER-EULER)//2,
        'same_point_split':EULER*comb(m,2),
        'horizontal_nonsplit_extensions':2*EULER*m,
        'vertical_nilpotent_Higgs_extensions':EULER*m,
    }
    pair=sum(strata.values())
    disconnected=F(m*m*EULER*EULER,2)
    extracted=(pair-disconnected)/(2*m)
    # Independent coefficient extraction from the Maulik-Thomas -log identity.
    primitive_pairs=(-1)**m*m*EULER
    virtual_pairs=-pair+F(primitive_pairs**2,2)
    virtual_extracted=virtual_pairs/(-2*m)
    assert pair==288*m*m+60*m
    assert extracted==virtual_extracted==30
    # Deliberately omitted stratum makes the check fail, returning 18.
    no_vertical=(pair-strata['vertical_nilpotent_Higgs_extensions']-disconnected)/(2*m)
    assert no_vertical==18
    # The same pair prescription at rank 2, c2=0, NOT Sp(2).
    zero_pair=comb(m,2)+m
    zero_extracted=(F(zero_pair)-F(m*m,2))/(2*m)
    assert zero_extracted==F(1,4)
    return {'m':m,'strata':strata,'pair_count':pair,
            'semistable_subtraction':str(disconnected),'SU2_c2_2':str(extracted),
            'virtual_pair_count_via_minus_log':str(virtual_pairs),
            'virtual_SU2_c2_2':str(virtual_extracted),
            'if_vertical_Higgs_stratum_omitted':str(no_vertical),
            'SU2_c2_0_same_prescription':str(zero_extracted)}
rows=[count(m) for m in [2,3,5,10,101]]
result={
 'status':'Reproduced published SU(2) Joyce-Song calculation; no Sp(2) coefficient computed.',
 'normalization':'Tanaka-Thomas positive vw/VW convention, no q^-2 shift; original physics partition-function normalization is not silently identified.',
 'sources':{
  'TT':'https://arxiv.org/pdf/1702.08488#page=22',
  'GS_stability_and_stack_warning':'https://arxiv.org/html/math/0103150#S5',
  'MT_virtual_comparison':'https://arxiv.org/pdf/1806.02657#page=19'},
 'pair_polynomial':'288*m^2+60*m',
 'extraction':'(P_2 - (1/2)*(24*m)^2)/(2*m) = 30',
 'virtual_comparison':'P_2_perp = -P_2 + (1/2)*P_1^2 = -60*m; VW_2=P_2_perp/(-2*m)=30',
 'audit_findings':[
  'GS tensor isomorphisms allow scaling the pairing; strict form-preserving isomorphisms are a different stack (GS Remark 5.3).',
  'TT fixed determinant retains scalar automorphisms (Remark 5.10); do not replace its integration by a bare SL2 quotient.',
  'The prior product value 15/2 has no established transport of the counting measure.',
  'The smooth-bundle index mismatch is not a disproof of a singular-boundary invariant.'
 ],
 'checks':rows,
 'scope':'Arithmetic is checked exactly. Published classification, signs and comparison theorems remain mathematical inputs, not machine-proved results.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
