"""ROOT-free normalized flux-prior scale and nested-mode diagnostics.

Fixed nonflux covariance and fixed CV universe response. No diagonal jitter,
normalization fit, sample exclusions, or mode normalization inferred from data.
"""
import math
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar


def finite_array(value, ndim, name):
    out = np.asarray(value, dtype=float)
    if out.ndim != ndim or not np.isfinite(out).all():
        raise ValueError('Invalid '+name)
    return out


def sample_ranges(config, n, active=None):
    """Validate exhaustive disjoint active ranges; no name/channel assumptions."""
    if not isinstance(config, dict) or not config:
        raise ValueError('Histogram JSON must be a nonempty sample mapping')
    result = []
    for name, info in config.items():
        if not isinstance(info, dict) or type(info.get('start')) is not int or type(info.get('end')) is not int:
            raise ValueError('Invalid sample range: '+str(name))
        lo, hi = info['start'], info['end']
        if lo < 0 or hi < lo-1 or hi >= n:
            raise ValueError('Invalid sample range: '+str(name))
        result.append(dict(name=name, start=lo, end=hi, bins=hi-lo+1))
    result.sort(key=lambda s: (s['start'], s['end']))
    cursor = 0
    for item in result:
        if item['start'] != cursor:
            raise ValueError('Gap/overlap in sample mapping: '+item['name'])
        cursor = item['end']+1
    if cursor != n:
        raise ValueError('Sample JSON does not cover every stitched bin')
    if active is not None and [s['name'] for s in result if s['bins']] != [s for s in active if config.get(s,{}).get('end',-1)>=config.get(s,{}).get('start',0)]:
        raise ValueError('ROOT active sample order differs from JSON')
    return result


class FluxStudy:
    """One SVD defines all nested K values; all scored bins also solve pulls."""
    def __init__(self, nonflux, shifts):
        self.C = finite_array(nonflux, 2, 'nonflux covariance')
        shifts = finite_array(shifts, 2, 'universe shifts')
        if self.C.shape[0] != self.C.shape[1] or not self.C.shape[0] or shifts.shape[1] != len(self.C) or len(shifts)<2:
            raise ValueError('Covariance/universe dimensions do not agree')
        if not np.allclose(self.C,self.C.T,rtol=1e-12,atol=1e-12):
            raise ValueError('Nonflux covariance is not symmetric')
        self.C = (self.C+self.C.T)/2
        self.L = np.linalg.cholesky(self.C)  # fail instead of silently regularizing
        self.n = len(self.C);self.n_universes = len(shifts)
        self.mean_shift = shifts.mean(axis=0)
        self.B = (shifts-self.mean_shift).T/np.sqrt(self.n_universes)
        self.F = self.B@self.B.T
        white = self.whiten(self.B)
        u,s,vh = np.linalg.svd(white,full_matrices=False)
        self.threshold = float(np.finfo(float).eps*max(white.shape)*(s[0] if len(s) else 0.))
        self.rank = int(np.count_nonzero(s>self.threshold))
        self.U = u[:,:self.rank];self.singular = s[:self.rank]
        self.d = self.singular**2
        self.modes = self.L@(self.U*self.singular)
        self.logdetC = float(2*np.log(np.diag(self.L)).sum())

    def whiten(self, vector):
        return solve_triangular(self.L, vector, lower=True, check_finite=False)

    def check_closure(self, target):
        target=finite_array(target,2,'target flux covariance')
        if target.shape!=self.C.shape:raise ValueError('Target covariance shape mismatch')
        diff=self.whiten(target-self.F)
        diff=self.whiten(diff.T).T
        error=float(np.max(np.abs(diff)))
        if error>1e-8:raise ValueError('Centered universe covariance does not close to ROOT: '+str(error))
        return error

    def coordinates(self, residual):
        r=finite_array(residual,1,'residual')
        if len(r)!=self.n:raise ValueError('Residual size mismatch')
        y=self.whiten(r);z=self.U.T@y
        # Explicit orthogonal remainder avoids subtractive cancellation at large s.
        orth=y-self.U@z
        return y,z,float(orth@orth)

    def evaluate(self, residual, k=None, scale=1., details=False):
        if k is None:k=self.rank
        if type(k) is not int or not 0<=k<=self.rank:raise ValueError('Invalid K')
        if not math.isfinite(scale) or scale<0:raise ValueError('Invalid scale')
        y,z,orth=self.coordinates(residual)
        d=self.d[:k];z0=z[:k];q=scale**2*d;den=1+q
        rest=orth+float(z[k:]@z[k:])
        residual_chi2=rest+float(np.sum((z0/den)**2))
        pulls=scale*self.singular[:k]*z0/den
        penalty=float(pulls@pulls)
        total=rest+float(np.sum(z0**2/den))
        logdet=float(np.log1p(q).sum())
        result=dict(k=k,scale=float(scale),lambda_effective=(1/scale**2 if scale else None),
            chi2=total,residual_chi2=residual_chi2,pull_penalty=penalty,
            residual_norm=math.sqrt(max(0.,residual_chi2)),
            # Coefficients in the fixed unscaled basis B_K: a=s*standardized_pull.
            base_pull_norm=scale*math.sqrt(max(0.,penalty)),
            standardized_pull_norm=math.sqrt(max(0.,penalty)),
            effective_flux_dof=float(np.sum(q/den)),logdet_ratio=logdet,
            marginal_objective=total+logdet)
        if details:
            correction=self.modes[:,:k]@(scale*pulls)
            after_y=self.whiten(residual-correction)
            np.testing.assert_allclose(total,residual_chi2+penalty,rtol=1e-10,atol=1e-9)
            np.testing.assert_allclose(after_y@after_y,residual_chi2,rtol=1e-9,atol=1e-8)
            inverse_residual=solve_triangular(self.L.T,y-self.U[:,:k]@(q/den*z0),lower=False)
            result.update(correction=correction,base_pulls=scale*pulls,
                standardized_pulls=pulls,inverse_residual=inverse_residual,
                bin_chi2_contributions=np.asarray(residual)*inverse_residual)
        return result

    def scan(self, residual, ks, scales):
        return [self.evaluate(residual,int(k),float(s)) for k,s in zip(ks,scales)]

    def select_scale(self, residual, scales, k=None):
        """Global grid search plus bounded refinement of every local minimum.

        Includes the exact zero-scale model. An upper-bound optimum is reported,
        never silently interpreted as a measured finite scale.
        """
        if k is None:k=self.rank
        scales=np.asarray(sorted(set([0.,1.]+list(map(float,scales)))))
        if not np.isfinite(scales).all() or np.any(scales<0):raise ValueError('Invalid scale grid')
        if self.rank==0 or k==0:
            return dict(scale=None,identified=False,reason='No retained flux response',candidates=[])
        vals=np.array([self.evaluate(residual,k,float(s))['marginal_objective'] for s in scales])
        candidates=[(float(scales[i]),float(vals[i])) for i in (0,len(scales)-1)]
        near_zero=minimize_scalar(lambda s:self.evaluate(residual,k,float(s))['marginal_objective'],
            bounds=(0.,scales[1]),method='bounded',options={'xatol':1e-10})
        candidates.append((float(near_zero.x),float(near_zero.fun)))
        for i in range(1,len(scales)-1):
            if vals[i]<=vals[i-1] and vals[i]<=vals[i+1]:
                result=minimize_scalar(lambda s:self.evaluate(residual,k,float(s))['marginal_objective'],
                    bounds=(scales[i-1],scales[i+1]),method='bounded',options={'xatol':1e-9})
                candidates.append((float(result.x),float(result.fun)))
        i=int(vals.argmin());candidates.append((float(scales[i]),float(vals[i])))
        scale,score=min(candidates,key=lambda v:v[1])
        upper=bool(scale>=scales[-1]*(1-1e-6))
        return dict(scale=scale,marginal_objective=score,identified=not upper,
            upper_boundary=upper,zero_boundary=scale==0.,grid_min=float(scales[0]),grid_max=float(scales[-1]),
            candidates=[dict(scale=s,marginal_objective=v) for s,v in sorted(candidates)])


def lcurve(rows):
    """Descriptive curvature diagnostic, not a calibrated choice of K or s.

    Curvature on log residual-norm versus log unscaled coefficient-norm;
    K=0/zero norm and nearly stationary segments are omitted. Discrete K scans
    need not form an L. Endpoint and competing peaks are explicitly reported.
    """
    indices=[i for i,r in enumerate(rows) if r['residual_norm']>0 and r['base_pull_norm']>0]
    if len(indices)<5:return dict(candidate=None,reason='Fewer than five nonzero curve points',curvature=[])
    x=np.log([rows[i]['residual_norm'] for i in indices])
    y=np.log([rows[i]['base_pull_norm'] for i in indices])
    ds=np.hypot(np.diff(x),np.diff(y))
    # Work in arc length, skip repeated numerical points.
    keep=np.r_[True,ds>1e-10];indices=np.asarray(indices)[keep]
    x=x[keep];y=y[keep]
    if len(x)<5:return dict(candidate=None,reason='Curve is numerically flat',curvature=[])
    t=np.r_[0.,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
    dx=np.gradient(x,t);dy=np.gradient(y,t)
    ddx=np.gradient(dx,t);ddy=np.gradient(dy,t)
    curvature=np.abs(dx*ddy-dy*ddx)/np.maximum((dx*dx+dy*dy)**1.5,1e-30)
    candidates=[j for j in range(2,len(x)-2) if curvature[j]>=curvature[j-1] and curvature[j]>=curvature[j+1]]
    if not candidates:return dict(candidate=None,reason='No interior curvature maximum',curvature=curvature.tolist())
    candidates.sort(key=lambda j:curvature[j],reverse=True)
    def point(j):
        r=rows[int(indices[j])]
        return dict(index=int(indices[j]),k=r['k'],scale=r['scale'],curvature=float(curvature[j]))
    return dict(candidate=point(candidates[0]),competing_peaks=[point(j) for j in candidates[:5]],
        warning='Heuristic only; inspect the curve, endpoints, grid stability and model dependence.',
        curvature=[dict(index=int(i),value=float(c)) for i,c in zip(indices,curvature)])


def conditional_sample_scan(study, residual, groups, scales):
    """Leave-one-sample-out predictive densities, preserving cross covariance.

    The full fixed response is retained, not re-ranked on each training subset.
    Uses log p(all)-log p(training). Prediction parameters remain fixed.
    """
    full=study.modes
    sub=[]
    for group in groups:
        hold=np.arange(group['start'],group['end']+1)
        train=np.setdiff1d(np.arange(study.n),hold)
        if not len(hold) or not len(train):continue
        throws=(np.vstack((full[train].T,-full[train].T))*np.sqrt(full.shape[1])
                if full.shape[1] else np.zeros((2,len(train))))
        engine=FluxStudy(study.C[np.ix_(train,train)],throws)
        # Direct eigensystem for B_train; no recentering/draw normalization ambiguity.
        np.testing.assert_allclose(engine.F,(full@full.T)[np.ix_(train,train)],rtol=1e-9,atol=1e-9)
        sub.append((group['name'],engine,np.asarray(residual)[train]))
    out=[]
    for s in scales:
        all_value=study.evaluate(residual,scale=float(s))
        all_nll=all_value['marginal_objective']+study.logdetC
        row=dict(scale=float(s),conditional_objective=0.,samples={})
        for name,engine,r in sub:
            v=engine.evaluate(r,scale=float(s))
            value=all_nll-(v['marginal_objective']+engine.logdetC)
            row['samples'][name]=value;row['conditional_objective']+=value
        out.append(row)
    return out
