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

# Integration code below uses ROOT only at the histogram/I/O boundary.
import base64
import copy
import io


class IntegratedFluxModel(FluxModel):
    """Portable model with cached CV channel integrals; no external NPZ at fit time."""

    def __init__(self, metadata, arrays):
        super().__init__(metadata, arrays)
        if metadata.get('schema') != 'nueel-flux-model-v1':
            raise ValueError('Unsupported embedded flux model')
        if metadata.get('status') != 'ready_for_fixed_point_validation':
            raise ValueError('Model has not passed reference closure')
        if metadata.get('phase_coefficient') != 1.27:
            raise ValueError('Unexpected oscillation phase convention')
        self._cv_channels = {}
        self._last = {}
        n = len(arrays['electron_edges']) - 1
        q = len(arrays['loe_edges']) - 1
        for b in metadata['blocks']:
            key, initial = b['key'], b['initial_flavor']
            if initial not in FLAVORS:
                raise ValueError('Unknown initial flavor')
            pdf, flux, univ = (arrays[key + s] for s in ('_pdf', '_flux_cv', '_flux_u'))
            if pdf.shape != (len(flux), q) or univ.shape != (metadata['n_universes'], len(flux)):
                raise ValueError('Inconsistent model dimensions')
            if not all(np.isfinite(a).all() for a in (pdf, flux, univ)) or np.any(pdf < 0) or np.any(flux < 0):
                raise ValueError('Invalid model PDF/CV flux')
            for final in ('e', 'mu'):
                kernel = arrays[key + '_kernel_' + final]
                if kernel.shape != (n, len(flux)) or not np.isfinite(kernel).all() or np.any(kernel < 0):
                    raise ValueError('Invalid cross-section kernel')
                # q-bin weighted differential rates. Original PDFs stay embedded.
                value = (kernel * flux[None, :]) @ pdf
                channel = initial, final
                self._cv_channels[channel] = self._cv_channels.get(channel, 0.) + value

    def scaled(self, factor):
        if not np.isfinite(factor) or factor <= 0:
            raise ValueError('Invalid model scale')
        arrays = {k: v.copy() for k, v in self.arrays.items()}
        for b in self.metadata['blocks']:
            for final in ('e', 'mu'):
                arrays[b['key'] + '_kernel_' + final] *= factor
        metadata = copy.deepcopy(self.metadata)
        metadata['stitch_prediction_scale'] = float(factor)
        return type(self)(metadata, arrays)

    def predict(self, dm2=0., u_e=0., u_mu=0., u_tau=0., universes=False):
        parameters = tuple(float(x) for x in (dm2, u_e, u_mu, u_tau))
        if universes:
            if self._last.get('parameters') != parameters:
                self._last = dict(parameters=parameters, result=super().predict(*parameters, universes=True))
            return self._last['result']
        u = np.asarray(parameters[1:])
        if not np.isfinite(u).all() or np.any(u < 0) or u.sum() > 1 + 1e-12:
            raise ValueError('Mixings must be nonnegative with sum <=1')
        moment = oscillation_moment(self.arrays['loe_edges'], parameters[0])
        result = np.zeros(len(self.arrays['electron_edges']) - 1)
        components = {}
        for initial in FLAVORS:
            ai = 0 if initial.startswith('nue') else 1
            for bi, final in enumerate(('e', 'mu', 'tau')):
                rates = self._cv_channels[initial, 'e' if bi == 0 else 'mu']
                oscillating = rates @ moment
                value = (rates.sum(axis=1) - 4*u[ai]*(1-u[ai])*oscillating
                         if ai == bi else 4*u[ai]*u[bi]*oscillating)
                name = initial + '_to_' + final + ('bar' if initial.endswith('bar') else '')
                components[name] = value
                result += value
        if not np.isfinite(result).all():
            raise ValueError('Nonfinite oscillated prediction')
        return result, components

    def to_text(self):
        stream = io.BytesIO()
        np.savez_compressed(stream, metadata_json=json.dumps(self.metadata, allow_nan=False), **self.arrays)
        return base64.b64encode(stream.getvalue()).decode('ascii')

    @classmethod
    def from_text(cls, text):
        with np.load(io.BytesIO(base64.b64decode(text, validate=True)), allow_pickle=False) as data:
            return cls(json.loads(str(data['metadata_json'])),
                       {k: data[k].copy() for k in data.files if k != 'metadata_json'})


def histogram_values(hist):
    return np.array([hist.GetBinContent(i) for i in range(1, hist.GetNbinsX()+1)])


def validate_model_histogram(model, hist):
    edges = [hist.GetXaxis().GetBinLowEdge(i) for i in range(1, hist.GetNbinsX()+2)]
    np.testing.assert_allclose(edges, model.arrays['electron_edges'], rtol=0, atol=1e-10)
    np.testing.assert_allclose(histogram_values(hist), model.predict()[0], rtol=1e-10, atol=1e-9)
    band = hist.GetVertErrorBand('Flux')
    if not band or band.GetNHists() != model.metadata['n_universes']:
        raise RuntimeError('Elastic model/Flux universe count mismatch')
    expected = model.predict(universes=True)[0]
    actual = np.array([histogram_values(band.GetHist(i)) for i in range(band.GetNHists())])
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-9)
    # This model adds only Flux uncertainties. Published measurement errors
    # remain in the external covariance; no extra MC statistical term.
    np.testing.assert_allclose([hist.GetBinError(i) for i in range(1, hist.GetNbinsX()+1)], 0, atol=1e-12)
    if list(hist.GetLatErrorBandNames()):
        raise RuntimeError('Elastic flux model cannot replace detector lateral variations')
    cv = histogram_values(hist)
    for name in hist.GetVertErrorBandNames():
        if str(name) == 'Flux':
            continue
        other = hist.GetVertErrorBand(name)
        for i in range(other.GetNHists()):
            np.testing.assert_allclose(histogram_values(other.GetHist(i)), cv, rtol=1e-10, atol=1e-9)


def set_prediction_bins(hist, bins, cv, universes):
    """Replace just mapped bins, including error-band centers and paired universes."""
    for global_bin, local_bin in bins:
        value = float(cv[local_bin-1])
        hist.SetBinContent(global_bin, value)
        hist.SetBinError(global_bin, 0.)
        for name in hist.GetVertErrorBandNames():
            band = hist.GetVertErrorBand(name)
            band.SetBinContent(global_bin, value)
            band.SetBinError(global_bin, 0.)
            if str(name) == 'Flux' and band.GetNHists() != len(universes):
                raise RuntimeError('Oscillated Flux universe count differs from model')
            for j in range(band.GetNHists()):
                h = band.GetHist(j)
                h.SetBinContent(global_bin, float(universes[j, local_bin-1]) if str(name) == 'Flux' else value)
                h.SetBinError(global_bin, 0.)
        for name in hist.GetLatErrorBandNames():
            band = hist.GetLatErrorBand(name)
            band.SetBinContent(global_bin, value)
            band.SetBinError(global_bin, 0.)
            for j in range(band.GetNHists()):
                band.GetHist(j).SetBinContent(global_bin, value)
                band.GetHist(j).SetBinError(global_bin, 0.)


def compatibility_templates(model, predictions, loe_edges, sample):
    """Legacy file-layout scaffolding only; never used to oscillate these samples.

    The existing stitched container requires identical CC/elastic template axes.
    The authoritative inclusive PDFs are retained in the embedded flux model.
    """
    import ROOT
    from array import array
    if loe_edges is None:
        raise ValueError('Need existing CC L/E axis for legacy container scaffolding')
    result = {}
    for flavor, pred in predictions.items():
        h = ROOT.TH2D(sample+'_compat_'+flavor,
                      'Compatibility only: oscillate with embedded inclusive flux model',
                      len(loe_edges)-1, array('d', loe_edges),
                      len(model.arrays['electron_edges'])-1, array('d', model.arrays['electron_edges']))
        h.SetDirectory(0)
        for i, value in enumerate(histogram_values(pred), 1):
            h.SetBinContent(1, i, float(value))
        result[flavor] = h
    return result


class ElasticFluxMixin:
    def AddElasticFluxModel(self, sample, model):
        if 'elastic' not in sample or sample not in self.mc_hists:
            raise ValueError('Flux model must attach to an existing elastic sample')
        validate_model_histogram(model, self.mc_hists[sample])
        if model.metadata['n_universes'] != self.n_flux_universes:
            raise ValueError('Use matching 1000-universe stitch inputs')
        self.elastic_flux_models[sample] = model

    def _ElasticFluxBinMap(self):
        if self.bin_dictionary:
            return {s: [(i, int(v['bin'])) for i, v in self.bin_dictionary.items()
                        if v['sample'] == s] for s in self.elastic_flux_models if s in self.stitchKeys}
        return {s: bins for s, bins in getattr(self, '_elastic_flux_bins', {}).items()
                if s in self.elastic_flux_models and s in self.stitchKeys}

    def WriteElasticFluxModels(self):
        import ROOT
        mapping = self._ElasticFluxBinMap()
        if not mapping:
            return
        payload = dict(schema='stitched-elastic-flux-v1', bins=mapping,
                       models={s: self.elastic_flux_models[s].to_text() for s in mapping})
        ROOT.TObjString(json.dumps(payload)).Write('elastic_flux_models_json')

    def LoadElasticFluxModels(self, root_file):
        self.elastic_flux_models = {}
        self._elastic_flux_bins = {}
        obj = root_file.Get('elastic_flux_models_json')
        if not obj:
            return  # Existing files retain the existing implementation.
        payload = json.loads(str(obj.GetString()))
        if payload.get('schema') != 'stitched-elastic-flux-v1':
            raise ValueError('Unsupported stitched flux model schema')
        if set(payload['models']) != set(payload['bins']):
            raise ValueError('Embedded flux model/bin map mismatch')
        used = set()
        for sample, text in payload['models'].items():
            if sample not in self.mc_hists or 'elastic' not in sample:
                raise ValueError('Missing embedded elastic sample')
            model = IntegratedFluxModel.from_text(text)
            validate_model_histogram(model, self.mc_hists[sample])
            bins = payload['bins'][sample]
            locals_seen = set()
            for i, j in bins:
                if (not isinstance(i, int) or not isinstance(j, int) or i in used or j in locals_seen
                        or not 1 <= i <= self.mc_hist.GetNbinsX()
                        or not 1 <= j <= self.mc_hists[sample].GetNbinsX()):
                    raise ValueError('Invalid embedded model bin mapping')
                if self.elastic_id.GetBinContent(i) != 1 or self.ratio_id.GetBinContent(i) != 0:
                    raise ValueError('Embedded model maps onto a non-elastic/ratio bin')
                np.testing.assert_allclose(self.mc_hist.GetBinContent(i),
                                           self.mc_hists[sample].GetBinContent(j), rtol=1e-10, atol=1e-9)
                used.add(i)
                locals_seen.add(j)
            self.elastic_flux_models[sample] = model
            self._elastic_flux_bins[sample] = bins

    def ApplyElasticFluxOscillation(self, hist, m, ue, um, ut):
        for sample, bins in self._ElasticFluxBinMap().items():
            model = self.elastic_flux_models[sample]
            cv = model.predict(m, ue, um, ut)[0]
            univ = model.predict(m, ue, um, ut, universes=True)[0]
            set_prediction_bins(hist, bins, cv, univ)

    def OscillateElasticFluxSubHistogram(self, sample, m, ue, um, ut):
        import ROOT
        model = self.elastic_flux_models[sample]
        total_cv, cv = model.predict(m, ue, um, ut)
        total_u, univ = model.predict(m, ue, um, ut, universes=True)
        groups = [
            ('electron survival', ['nue_to_e','nuebar_to_ebar'], ROOT.kRed),
            ('muon survival', ['numu_to_mu','numubar_to_mubar'], ROOT.kBlue),
            ('muon to electron', ['numu_to_e','numubar_to_ebar'], ROOT.kOrange+1),
            ('electron to muon', ['nue_to_mu','nuebar_to_mubar'], ROOT.kGreen+2),
            ('appearance to tau', ['nue_to_tau','nuebar_to_taubar','numu_to_tau','numubar_to_taubar'], ROOT.kGray),
        ]
        bins = [(i, i) for i in range(1, self.mc_hists[sample].GetNbinsX()+1)]
        parts = []
        for label, keys, color in groups:
            h = self.mc_hists[sample].Clone(sample+'_osc_'+label.replace(' ', '_'))
            h.Reset()
            set_prediction_bins(h, bins, sum(cv[k] for k in keys), sum(univ[k] for k in keys))
            h.SetTitle(label)
            h.SetFillColor(color)
            h.SetLineColor(color)
            h.SetFillStyle(1001)
            parts.append(h)
        total = self.mc_hists[sample].Clone(sample+'_osc_total')
        total.Reset()
        set_prediction_bins(total, bins, total_cv, total_u)
        return parts, total
