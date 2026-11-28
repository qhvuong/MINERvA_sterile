"""Parent/daughter observations independent of the production fate-decision code.

Kinematic consistency checks cannot recover an omitted GENIE RescatterCode.
"""

import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))

import math

LINEAGE_FIELDS=['parent_status','parent_mother','parent_E_MeV','daughter_count_range',
 'first_daughter_pdg','first_daughter_status','first_daughter_mother','first_daughter_E_MeV',
 'first_daughter_px_MeV','first_daughter_py_MeV','first_daughter_pz_MeV',
 'daughter_backlink_matches','same_pdg','energy_difference_MeV','QE_offset_MeV',
 'energy_residual_MeV','momentum_difference_MeV','deflection_rad','lineage_check']


def observations(record,vectors,int_type,target_a,energy_tol=1e-4,angle_tol=1e-5):
    ids,status,fd,ld,mother,px,py,pz,energy=vectors
    n=len(ids);i=record['record_index']
    if any(len(v)!=n for v in vectors):raise RuntimeError('Lineage vector length mismatch')
    if not 0<=i<n:raise RuntimeError('Invalid lineage parent index')
    out={k:'' for k in LINEAGE_FIELDS}
    out.update(parent_status=int(status[i]),parent_mother=int(mother[i]),parent_E_MeV=float(energy[i]))
    f,l=int(fd[i]),int(ld[i]);out['daughter_count_range']=l-f+1 if 0<=f<=l<n else 0
    if not 0<=f<=l<n:
        out['lineage_check']='invalid_daughter_range';return out
    j=f
    out.update(first_daughter_pdg=int(ids[j]),first_daughter_status=int(status[j]),first_daughter_mother=int(mother[j]),
      first_daughter_E_MeV=float(energy[j]),first_daughter_px_MeV=float(px[j]),first_daughter_py_MeV=float(py[j]),first_daughter_pz_MeV=float(pz[j]),
      daughter_backlink_matches=int(mother[j])==i,same_pdg=int(ids[j])==int(ids[i]))
    a=[float(v[i]) for v in (px,py,pz)];b=[float(v[j]) for v in (px,py,pz)]
    if not all(math.isfinite(v) for v in a+b+[out['parent_E_MeV'],out['first_daughter_E_MeV']]):raise RuntimeError('Nonfinite lineage kinematics')
    de=float(energy[i])-float(energy[j]);dp=math.sqrt(sum((x-y)**2 for x,y in zip(a,b)))
    p=math.sqrt(sum(x*x for x in a));q=math.sqrt(sum(x*x for x in b))
    # atan2 is stable for nearly parallel vectors, unlike acos(dot/(pq)).
    cross=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    angle=math.atan2(math.sqrt(sum(x*x for x in cross)),sum(x*y for x,y in zip(a,b))) if p and q else ''
    offset=25. if int_type==1 and target_a==12 else 0. if int_type!=1 else None
    residual=de-offset if offset is not None else ''
    out.update(energy_difference_MeV=de,QE_offset_MeV=offset if offset is not None else '',energy_residual_MeV=residual,
      momentum_difference_MeV=dp,deflection_rad=angle)
    if f!=l:check='multiple_daughters'
    elif not out['daughter_backlink_matches']:check='daughter_backlink_mismatch'
    elif not out['same_pdg']:check='different_daughter_species'
    elif residual=='':check='QE_offset_not_assumed_for_this_target'
    elif abs(residual)>=energy_tol:check='energy_changed'
    elif angle=='':check='energy_compatible_direction_undefined'
    elif angle>angle_tol:check='energy_compatible_but_direction_changed'
    else:check='energy_and_direction_compatible'
    out['lineage_check']=check
    return out


def serialize_event(integers,vectors,positions,baseline,standard):
    # Preserve the complete indexed record for later independent classifier checks.
    names=('pdg','status','first_daughter','last_daughter','mother','px_MeV','py_MeV','pz_MeV','E_MeV')
    result={k:[int(x) if j<5 else float(x) for x in v] for j,(k,v) in enumerate(zip(names,vectors))}
    result.update({axis+'_fm':[float(x) for x in v] for axis,v in zip(('x','y','z'),positions)})
    result.update(incoming=integers[0],interaction_type=integers[3],targetA=integers[4],targetZ=integers[5],resID=integers[6],nPart=integers[7],baseline=baseline,elastic_weight=standard)
    return result
