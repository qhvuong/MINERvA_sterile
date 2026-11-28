#!/usr/bin/env python3
"""Make shape, group and tail plots from the exported CSV; ROOT is not needed."""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,csv,gzip,json,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 p=argparse.ArgumentParser();p.add_argument('directory',type=Path);p.add_argument('--max-eavail',type=float,default=10.);p.add_argument('--bins',type=int,default=100)
 a=p.parse_args()
 if a.max_eavail<=0 or a.bins<1:p.error('Positive plotting limits required')
 out=a.directory/'plots';out.mkdir(exist_ok=True)
 rows=list(csv.DictReader(gzip.open(a.directory/'events.csv.gz','rt')))
 loose=[r for r in rows if 'all_other_cuts' in r['stages'].split(';')]
 if not loose:raise RuntimeError('No all-other-cuts DIS events')
 edges=np.linspace(0,a.max_eavail,a.bins+1);results=[]
 for scope,predicate in [('all_DIS',lambda r:True),('right_sign_CC',lambda r:r['right_sign_CC']=='1'),('right_sign_CC_truth_fiducial',lambda r:r['right_sign_CC']=='1' and r['truth_fiducial']=='1')]:
  rs=[r for r in loose if predicate(r)]
  if not rs:continue
  x=np.array([float(r['Eavail_GeV']) for r in rs]);w=np.array([float(r['elastic']) for r in rs]);passes=np.array([r['passes_Eavail']=='1' for r in rs]);groups=np.array([r['weight_group'] for r in rs])
  for basis,b in [('unit',np.ones(len(rs))),('production430',np.array([float(r['baseline430']) for r in rs]))]:
   before=np.histogram(x,edges,weights=b)[0];after=np.histogram(x,edges,weights=b*w)[0]
   ratio=np.divide(after,before,out=np.full_like(after,np.nan),where=before!=0)
   fig,(ax,ar)=plt.subplots(2,1,figsize=(8,6),sharex=True,gridspec_kw={'height_ratios':[3,1]},layout='constrained')
   ax.stairs(before,edges,label='Before elastic FSI');ax.stairs(after,edges,label='After elastic FSI');ax.set_ylabel('Weighted events / bin');ax.legend();ax.set_title(f'DIS: all cuts except Eavail\n{scope}; {basis}')
   # Shade cut-failing contribution, rather than assuming a numerical cut threshold.
   fail=np.histogram(x[~passes],edges,weights=b[~passes])[0];ax.stairs(fail,edges,fill=True,alpha=.15,label='Fails Eavail (before)');ax.legend()
   ar.stairs(ratio,edges);ar.axhline(1,color='gray',ls='--');ar.set_ylabel('After / before');ar.set_xlabel('Reconstructed Eavail (GeV)');fig.savefig(out/f'{scope}_{basis}_shape.png',dpi=170);plt.close(fig)
   fig,axs=plt.subplots(2,1,figsize=(8,7),sharex=True,layout='constrained')
   for g in ['increased','zero','decreased_nonzero','unchanged']:
    mask=groups==g
    for ax,wt in zip(axs,[b,b*w]):ax.stairs(np.histogram(x[mask],edges,weights=wt[mask])[0],edges,label=g)
   for ax,title in zip(axs,['Before elastic FSI','After elastic FSI']):ax.set_ylabel('Weighted events / bin');ax.set_title(title);ax.legend()
   axs[-1].set_xlabel('Reconstructed Eavail (GeV)');fig.savefig(out/f'{scope}_{basis}_groups.png',dpi=170);plt.close(fig)
   for i in range(len(before)):
    results.append(dict(scope=scope,basis=basis,low_GeV=edges[i],high_GeV=edges[i+1],before=before[i],after=after[i],ratio=ratio[i]))
   flow=dict(scope=scope,basis=basis,range_GeV=[0,a.max_eavail],events=len(rs),underflow_events=int(sum(x<0)),overflow_events=int(sum(x>=a.max_eavail)),before_total=float(sum(b)),after_total=float(sum(b*w)),underflow_before=float(sum(b[x<0])),underflow_after=float(sum((b*w)[x<0])),overflow_before=float(sum(b[x>=a.max_eavail])),overflow_after=float(sum((b*w)[x>=a.max_eavail])))
   (out/f'{scope}_{basis}_flows.json').write_text(json.dumps(flow,indent=2)+'\n')
  fig,ax=plt.subplots(figsize=(7,4),layout='constrained');ax.hist(w,bins=np.r_[0,.001,.5,1,1.1,1.5,2,3,5,10,20,50,100,200],histtype='step');ax.set_yscale('log');ax.set_xlabel('Event elastic-FSI factor');ax.set_ylabel('Events');fig.savefig(out/f'{scope}_weight_distribution.png',dpi=170);plt.close(fig)
  for basis,b in [('unit',np.ones(len(rs))),('production430',np.array([float(r['baseline430']) for r in rs]))]:
   delta=b*(w-1);order=np.argsort(np.maximum(delta,0))[::-1];gain=sum(np.maximum(delta,0));fig,ax=plt.subplots(figsize=(7,4),layout='constrained')
   if gain:ax.plot(np.arange(1,len(rs)+1),np.cumsum(np.maximum(delta[order],0))/gain)
   ax.set_xscale('log');ax.set_xlabel('Number of largest positive contributors');ax.set_ylabel('Fraction of total positive gain');fig.savefig(out/f'{scope}_{basis}_tail_contribution.png',dpi=170);plt.close(fig)
 with (out/'eavail_bins.csv').open('w',newline='') as f:
  cw=csv.DictWriter(f,fieldnames=list(results[0]));cw.writeheader();cw.writerows(results)
 print('Plots:',out)
if __name__=='__main__':main()
