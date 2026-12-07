"""Shared flux-to-electron integration matrices; no ROOT dependency.

Rows are electron-energy bins; columns are source neutrino-energy bins.
Both modes integrate d sigma/dT_e over the electron bins and include dE_nu.
bin-center reproduces the legacy LE midpoint prescription; kernel is the
existing threshold-split Gaussian rule used for ME.
"""
import math

def kernel(enu_edges, electron_edges, dsigma, me, ne_order, ee_order, np):
    """Integral dEnu dEe dsigma/dTe for unit flux density in each input bin."""
    xe,we = np.polynomial.legendre.leggauss(ne_order)
    xt,wt = np.polynomial.legendre.leggauss(ee_order)
    result = np.zeros((len(electron_edges)-1,len(enu_edges)-1))
    for j,(lo,hi) in enumerate(zip(enu_edges[:-1],enu_edges[1:])):
        # Split where the electron-energy integration limits change branch.
        # This avoids integrating threshold kinks with one Gaussian rule.
        thresholds=[]
        for edge in electron_edges:
            t=max(0.,float(edge)-me)
            threshold=(t+math.sqrt(t*t+2*me*t))/2
            if lo < threshold < hi:
                thresholds.append(threshold)
        breaks=sorted(set([float(lo),float(hi)]+thresholds))
        nodes=[]
        for left,right in zip(breaks[:-1],breaks[1:]):
            nodes.extend(zip((left+right)/2+(right-left)/2*xe,we*(right-left)/2))
        for enu,weight in nodes:
            if enu <= 0:
                continue
            tmax = 2*enu*enu/(me+2*enu)
            for i,(elow,ehigh) in enumerate(zip(electron_edges[:-1],electron_edges[1:])):
                tlow,thigh = max(0.,elow-me),min(tmax,ehigh-me)
                if thigh <= tlow:
                    continue
                ts=(tlow+thigh)/2+(thigh-tlow)/2*xt
                integral=sum(float(w)*dsigma(float(enu),float(t)) for w,t in zip(wt,ts))*(thigh-tlow)/2
                if not math.isfinite(integral) or integral < 0:
                    raise ValueError("Invalid integrated cross section at Enu={}".format(enu))
                result[i,j] += weight*integral
    return result


def bin_center_kernel(edges,ee,dsigma,me,np):
    """Exactly retain LE's Enu-midpoint/Ee-midpoint integration recipe."""
    result=np.zeros((len(ee)-1,len(edges)-1))
    for j,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
        enu=(lo+hi)/2
        if enu<=0:continue
        tmax=2*enu*enu/(me+2*enu)
        for i,(a,b) in enumerate(zip(ee[:-1],ee[1:])):
            n=max(20,int((b-a)/.05));step=(b-a)/n
            values=[]
            for k in range(n):
                t=a+(k+.5)*step-me
                if 0<t<=tmax:values.append(dsigma(enu,t))
            result[i,j]=sum(values)*step*(hi-lo)
    return result


def integration_kernel(edges, electron_edges, dsigma, me, method,
                       enu_order=8, electron_order=32, np=None):
    if np is None:
        import numpy as np
    if method == 'bin-center':
        return bin_center_kernel(edges,electron_edges,dsigma,me,np)
    if method == 'gauss':
        return kernel(edges,electron_edges,dsigma,me,enu_order,electron_order,np)
    raise ValueError('Unknown integration method: '+str(method))
