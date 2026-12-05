#!/usr/bin/env python3
"""Small numerical checks of aggregation and covariance normalization."""
import numpy as np
from compare_flux_outputs import rebin_matrix,common_edges,metrics,ratio
old=np.array([0.,1.,2.,4.]);new=np.array([0.,2.,4.])
f=np.array([1.,3.,2.]);A=rebin_matrix(old,new,True)
assert np.allclose(A@f,[2.,2.])
assert np.isclose(np.diff(new)@(A@f),np.diff(old)@f)
assert np.allclose(rebin_matrix(old,new,False)@f,[4.,2.])
assert np.allclose(common_edges(old,np.array([0.,2.,3.,4.])),[0.,2.,4.])
C=.04*np.outer(f,f);m=metrics(f,C,np.diff(old))
assert np.isclose(m['integral_sigma']/m['integral'],.2)
assert np.nanmax(abs(m['shape_fractional_error']))<1e-8
assert np.isnan(ratio(np.array([1.]),np.array([0.]))[0])
try:rebin_matrix(old,np.array([0.,1.5,4.]),True)
except ValueError:pass
else:raise AssertionError('A split input bin was accepted')
print('PASS: exact rebinning, integral preservation, normalization covariance removal, zero-bin masking.')
