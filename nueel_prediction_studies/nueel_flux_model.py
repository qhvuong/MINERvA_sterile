"""ROOT-free evaluation of flux-based nu+e oscillation models.

Each block retains one INITIAL flavor's flux, conditional baseline PDF,
and kernels for the FINAL electron/muon scattering flavors. Tau scattering
uses the muon kernel as an explicit approximation (irrelevant for u_tau=0).
Energies: GeV; L/E: km/GeV; dm2: eV^2; u_* are |U_*4|^2.
"""
import json
from pathlib import Path
import numpy as np

FLAVORS=('nue','nuebar','numu','numubar')


def oscillation_moment(edges, dm2):
    if not np.isfinite(dm2) or dm2<0:
        raise ValueError('dm2 must be finite and nonnegative')
    # Match the existing tools.Helper.sin_average convention exactly.
    a=1.27*dm2
    return .5*(1-np.cos(a*(edges[1:]+edges[:-1]))*
               np.sinc(a*np.diff(edges)/np.pi))


def normalize_shapes(counts, sumw2, empty_policy='error'):
    """Return row-normalized PDFs and explicit donor indices for empty rows.

    nearest is an experimental fallback in ENERGY BIN INDEX, not a physical
    interpolation. Its prediction-weighted importance must be inspected.
    """
    c=np.asarray(counts,float); v=np.asarray(sumw2,float)
    if c.ndim!=2 or c.shape!=v.shape or not np.isfinite(c).all() or not np.isfinite(v).all() or np.any(c<0) or np.any(v<0):
        raise ValueError('Invalid template counts/sumw2')
    totals=c.sum(axis=1); occupied=np.flatnonzero(totals>0)
    if len(occupied)==0: raise ValueError('Entire flavor template is empty')
    donors=np.arange(len(c))
    for i in np.flatnonzero(totals==0):
        if empty_policy=='error':
            # Keep empty rows zero; caller checks whether they contribute.
            continue
        if empty_policy!='nearest': raise ValueError('Unknown empty policy')
        donors[i]=occupied[np.argmin(np.abs(occupied-i))]
    d=c[donors]; den=d.sum(axis=1)
    pdf=np.divide(d,den[:,None],out=np.zeros_like(d),where=den[:,None]>0)
    vs=v.sum(axis=1)
    neff=np.divide(totals**2,vs,out=np.zeros_like(totals),where=vs>0)
    return pdf,donors,totals,neff


class FluxModel:
    def __init__(self, metadata, arrays):
        self.metadata=metadata
        self.arrays=arrays

    @classmethod
    def load(cls,path):
        with np.load(path,allow_pickle=False) as z:
            meta=json.loads(str(z['metadata_json']))
            if meta.get('schema')!='nueel-flux-model-v1':
                raise ValueError('Unsupported model schema')
            return cls(meta,{k:z[k].copy() for k in z.files if k!='metadata_json'})

    def predict(self,dm2=0.,u_e=0.,u_mu=0.,u_tau=0.,universes=False):
        u=np.asarray([u_e,u_mu,u_tau],float)
        if not np.isfinite(u).all() or np.any(u<0) or u.sum()>1+1e-12:
            raise ValueError('Mixings must be nonnegative with sum <=1')
        n=len(self.arrays['electron_edges'])-1
        shape=(self.metadata['n_universes'],n) if universes else (n,)
        result=np.zeros(shape)
        components={}
        for block in self.metadata['blocks']:
            key=block['key']; initial=block['initial_flavor']
            ai=0 if initial.startswith('nue') else 1
            flux=self.arrays[key+('_flux_u' if universes else '_flux_cv')]
            p=self.arrays[key+'_pdf']
            moment=p@oscillation_moment(self.arrays['loe_edges'],dm2)
            for bi,final in enumerate(('e','mu','tau')):
                probability=(1-4*u[ai]*(1-u[ai])*moment if ai==bi
                             else 4*u[ai]*u[bi]*moment)
                k=self.arrays[key+('_kernel_e' if bi==0 else '_kernel_mu')]
                value=(flux*probability)@k.T if universes else k@(flux*probability)
                result+=value
                name=initial+'_to_'+final+('bar' if initial.endswith('bar') else '')
                components[name]=components.get(name,0)+value
        if not np.isfinite(result).all(): raise ValueError('Nonfinite prediction')
        return result,components


def self_test():
    edges=np.array([0.,.15,.6])
    np.testing.assert_allclose(oscillation_moment(edges,0),0,atol=1e-15)
    # Two source energies, two baseline bins, two electron bins.
    arrays={'electron_edges':np.array([0.,1.,2.]),'loe_edges':edges}
    blocks=[]
    for i,initial in enumerate(('nue','numu')):
        key='b'+str(i);blocks.append(dict(key=key,initial_flavor=initial))
        arrays[key+'_pdf']=np.array([[.75,.25],[.1,.9]])
        arrays[key+'_flux_cv']=np.array([2.,3.])*(i+1)
        arrays[key+'_flux_u']=np.array([[2.,3.],[2.2,2.7]])*(i+1)
        arrays[key+'_kernel_e']=np.array([[5.,2.],[1.,3.]])
        arrays[key+'_kernel_mu']=np.array([[1.,.5],[.2,1.]])
    model=FluxModel(dict(n_universes=2,blocks=blocks),arrays)
    null,_=model.predict()
    expected=arrays['b0_kernel_e']@arrays['b0_flux_cv']+arrays['b1_kernel_mu']@arrays['b1_flux_cv']
    np.testing.assert_allclose(null,expected)
    np.testing.assert_allclose(model.predict(universes=True)[0][0],null)
    np.testing.assert_allclose(model.predict(dm2=40)[0],null)
    # Independent direct sum over source energy, L/E, and final flavor.
    ue,um,ut,dm=.04,.03,.02,7.
    actual,components=model.predict(dm,ue,um,ut)
    direct=np.zeros(2);mix=[ue,um,ut]
    for b in blocks:
        key=b['key'];ai=0 if b['initial_flavor']=='nue' else 1
        for j in range(2):
            for q,s in enumerate(oscillation_moment(edges,dm)):
                for bi in range(3):
                    prob=1-4*mix[ai]*(1-mix[ai])*s if ai==bi else 4*mix[ai]*mix[bi]*s
                    k=arrays[key+('_kernel_e' if bi==0 else '_kernel_mu')]
                    direct+=arrays[key+'_flux_cv'][j]*arrays[key+'_pdf'][j,q]*prob*k[:,j]
    np.testing.assert_allclose(actual,direct,rtol=1e-13)
    # Equal active cross sections conserve rate when sterile mixing is zero.
    equal={k:v.copy() for k,v in arrays.items()}
    for b in blocks:equal[b['key']+'_kernel_e']=equal[b['key']+'_kernel_mu'].copy()
    m=FluxModel(model.metadata,equal)
    np.testing.assert_allclose(m.predict(7,.4,.6,0)[0],m.predict()[0],rtol=1e-13)
    p,d,_,_=normalize_shapes([[1,0],[0,0],[0,2]],[[1,0],[0,0],[0,2]],'nearest')
    np.testing.assert_allclose(p.sum(axis=1),1)
    assert d[1]==0
    print('PASS: null closure, paired universes, no-mixing limit, independent channel sum, active-rate conservation, explicit empty-row handling.')


def main():
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('model',nargs='?',type=Path)
    ap.add_argument('--dm2',type=float,default=0.)
    ap.add_argument('--ue',type=float,default=0.)
    ap.add_argument('--umu',type=float,default=0.)
    ap.add_argument('--utau',type=float,default=0.)
    ap.add_argument('--self-test',action='store_true')
    args=ap.parse_args()
    if args.self_test:self_test();return
    if args.model is None:ap.error('Supply a model.npz')
    m=FluxModel.load(args.model)
    pred,c=m.predict(args.dm2,args.ue,args.umu,args.utau)
    null,_=m.predict()
    print(json.dumps(dict(null=null.tolist(),oscillated=pred.tolist(),
                         components={k:v.tolist() for k,v in c.items()}),indent=2))


if __name__=='__main__':main()
