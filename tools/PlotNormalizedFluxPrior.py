"""Old-style ROOT stitched spectrum/ratio plots, split into ME and LE rows."""
from pathlib import Path
from array import array
import numpy as np


def fit_plot_values(prior, data, null_pred, best_pred):
    null_result = prior.evaluate(data - null_pred)
    best_result = prior.evaluate(data - best_pred)
    return dict(null=np.asarray(null_pred).copy(),null_profiled=null_pred+null_result[3],
        best_profiled=best_pred+best_result[3],null_result=null_result,best_result=best_result,
        nonflux_sigma=np.sqrt(np.sum(prior.L**2,axis=1)))


def PlotNormalizedFluxPrior(histogram, prior, data, null_pred, best_pred, params,
                     hist_config, output_dir, plot_tag, ntuple_tag, flux_source,
                     flux_scale, null_only=False, *, saved_values=None):
    """Preserve the old ROOT styling and bin contents; separate only the eras.

    One shared spectrum axis and one shared ratio axis per era. Channel slots
    align across the two rows; energy labels annotate real analysis-bin edges,
    as in the old plot. There is no physical-x remapping or events/GeV scaling.
    """
    import ROOT
    from tools.StitchedPlotLayout import physical_samples, stitched_era_rows
    data=np.asarray(data,dtype=float)
    values=(fit_plot_values(prior,data,np.asarray(null_pred),np.asarray(best_pred))
            if saved_values is None else saved_values)
    parent=histogram.GetDataHistogram()
    errors=np.array([parent.GetBinError(i) for i in range(1,len(data)+1)])
    if any(np.asarray(v).shape!=data.shape or not np.isfinite(v).all()
           for v in (data,errors,values['null'],values['null_profiled'],values['best_profiled'])):
        raise ValueError('Invalid fitted spectra for plotting')
    samples=physical_samples(hist_config,histogram.mc_hists,len(data))
    span,slots,rows=stitched_era_rows(samples)
    output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=True)
    canvas=ROOT.TCanvas('normalized_prior_fit_rows','Normalized flux-prior fit',1800,1250)
    objects=[canvas,parent]
    legend_hists={}
    colors=dict(raw=ROOT.kRed+1,null=ROOT.kGreen+2,best=ROOT.kBlue+1)
    ratio_mode=any(s['kind']=='ratio' for s in samples)

    def text(pad,x,y,label,size=.05,align=22,font=42,color=None):
        pad.cd()
        obj=ROOT.TLatex();obj.SetNDC(True);obj.SetTextAlign(align)
        obj.SetTextFont(font);obj.SetTextSize(size)
        if color is not None:obj.SetTextColor(color)
        drawn=obj.DrawLatex(x,y,label);objects.extend([obj,drawn])

    def xpos(pad,x):
        return pad.GetLeftMargin()+x/span*(1-pad.GetLeftMargin()-pad.GetRightMargin())

    def blank(pad,slot,label=''):
        obj=ROOT.TPaveText(xpos(pad,slot['xlow']),pad.GetBottomMargin(),
            xpos(pad,slot['xhigh']),1-pad.GetTopMargin(),'NDC')
        obj.SetFillColor(ROOT.kWhite);obj.SetFillStyle(1001);obj.SetBorderSize(0)
        obj.SetTextColor(ROOT.kGray+2);obj.SetTextFont(42);obj.SetTextSize(.045)
        if label:obj.AddText(label)
        obj.Draw();objects.append(obj)

    def separators(pad):
        for slot in slots[1:]:
            obj=ROOT.TLine(xpos(pad,slot['xlow']),pad.GetBottomMargin(),
                          xpos(pad,slot['xlow']),1-pad.GetTopMargin())
            obj.SetNDC(True);obj.SetLineColor(ROOT.kGray+2);obj.SetLineStyle(2)
            obj.SetLineWidth(2);obj.Draw();objects.append(obj)

    def ndc_line(pad,x1,y1,x2,y2,width=1):
        pad.cd()
        obj=ROOT.TLine(x1,y1,x2,y2)
        obj.SetNDC(True);obj.SetLineColor(ROOT.kBlack)
        obj.SetLineStyle(1);obj.SetLineWidth(width);obj.Draw();objects.append(obj)

    def frame_border(pad):
        # Draw after white masks: empty slots must not erase the surrounding box.
        left,right=pad.GetLeftMargin(),1-pad.GetRightMargin()
        low,high=pad.GetBottomMargin(),1-pad.GetTopMargin()
        for coords in ((left,low,right,low),(left,high,right,high),
                       (left,low,left,high),(right,low,right,high)):
            ndc_line(pad,*coords)

    def top_bin_axis(pad,row_samples,height):
        # Actual retained analysis-bin edges, in the existing stitched display.
        # Missing samples receive the frame line only; no fictitious bins.
        high=1-pad.GetTopMargin()
        guides={s['col']:s for s in rows[0]}
        guides.update({s['col']:s for s in rows[1]})
        ticks=sorted(set(float(x) for s in guides.values()
                         for x,label in s['energy_ticks']))
        for x in ticks:
            ndc_line(pad,xpos(pad,x),high,xpos(pad,x),high-.004/height)

    def make_hist(name,sample,contents,color,with_errors=False):
        hist=ROOT.TH1D(name,'',len(contents),array('d',sample['xedges']))
        hist.SetDirectory(0);hist.SetStats(False);hist.SetLineColor(color)
        hist.SetLineWidth(3);hist.SetFillStyle(0);hist.SetMarkerStyle(0)
        for i,value in enumerate(contents,1):
            hist.SetBinContent(i,float(value));hist.SetBinError(i,0.)
        if with_errors:
            hist.SetMarkerStyle(20);hist.SetMarkerSize(.65);hist.SetMarkerColor(ROOT.kBlack)
            for i,error in enumerate(errors[sample['start']:sample['end']+1],1):
                hist.SetBinError(i,float(error))
        objects.append(hist)
        return hist

    for row,era in [(0,'ME'),(1,'LE')]:
        canvas.cd()
        top_rect=(0.,.675,1.,.925) if row==0 else (0.,.175,1.,.535)
        bottom_rect=(0.,.535,1.,.675) if row==0 else (0.,.03,1.,.175)
        top=ROOT.TPad('normalized_prior_'+era+'_spectrum','',*top_rect)
        bottom=ROOT.TPad('normalized_prior_'+era+'_ratio','',*bottom_rect)
        for pad in (top,bottom):pad.SetLeftMargin(.075);pad.SetRightMargin(.025)
        top.SetTopMargin(.17 if row==0 else 0.);top.SetBottomMargin(0.)
        bottom.SetTopMargin(0.);bottom.SetBottomMargin(0. if row==0 else .34)
        top.Draw();bottom.Draw();objects.extend([top,bottom]);top.cd()
        indices=np.array([i for s in rows[row] for i in range(s['start'],s['end']+1)],dtype=int)
        plotted=(np.concatenate([np.asarray(v)[indices] for v in
                 (data,values['null'],values['null_profiled'],values['best_profiled'])])
                 if len(indices) else np.array([1.]))
        log_y=bool(np.all(plotted>0));top.SetLogy(log_y)
        ymax=max(float(np.max(plotted)),float(np.max((data+errors)[indices])) if len(indices) else 1.)
        ymin=min(float(np.min(plotted)),float(np.min((data-errors)[indices])) if len(indices) else 0.)
        frame=ROOT.TH1D('normalized_prior_'+era+'_frame','',int(span),0.,span)
        frame.SetDirectory(0);frame.SetStats(False)
        frame.SetMinimum(float(np.min(plotted))*.08 if log_y else min(0.,ymin)-.05*max(ymax-ymin,1.))
        frame.SetMaximum(ymax*(4. if log_y else 1.35))
        frame.GetYaxis().SetTitle('Stitched-bin content')
        frame.GetYaxis().SetTitleSize(.060);frame.GetYaxis().SetTitleOffset(.65)
        frame.GetYaxis().SetLabelSize(.055)
        frame.GetXaxis().SetTitle('');frame.GetXaxis().SetLabelSize(0.);frame.GetXaxis().SetTickLength(0.)
        frame.Draw('AXIS');objects.append(frame)
        for sample in rows[row]:
            sl=slice(sample['start'],sample['end']+1)
            for key,color,label in [('null',colors['raw'],'raw'),('null_profiled',colors['null'],'null'),
                                   ('best_profiled',colors['best'],'best')]:
                if null_only and label=='best':continue
                hist=make_hist(era+'_'+sample['name']+'_'+label,sample,np.asarray(values[key])[sl],color)
                hist.Draw('HIST SAME');legend_hists.setdefault(label,hist)
            hist=make_hist(era+'_'+sample['name']+'_data',sample,data[sl],ROOT.kBlack,True)
            hist.Draw('E1 SAME');legend_hists.setdefault('data',hist)
        occupied={s['col'] for s in rows[row]}
        for slot in slots:
            if slot['col'] not in occupied:
                label=('No LE RHC #nu+e input' if row==1 and slot['col']==1 else
                       'ME CC electron input pending' if row==0 and slot['kind']=='electron' else 'No input')
                blank(top,slot,label)
            if slot['kind']=='elastic':channel='#nu+e'
            elif slot['kind']=='muon':channel='CC #nu_{#mu}' if slot['beam']=='FHC' else 'CC #bar{#nu}_{#mu}'
            elif ratio_mode:channel='CC #nu_{#mu}/#nu_{e}' if slot['beam']=='FHC' else 'CC #bar{#nu}_{#mu}/#bar{#nu}_{e}'
            else:channel='CC #nu_{e}' if slot['beam']=='FHC' else 'CC #bar{#nu}_{e}'
            if row==0:
                text(top,xpos(top,slot['center']),.91,'#splitline{'+slot['beam']+'}{'+channel+'}',size=.065,font=62)
        # Era labels sit in the left margin, never between the two frames.
        text(top,.015,.94 if row==0 else .97,era,size=.070,align=12,font=62)
        separators(top)
        frame_border(top)
        top_bin_axis(top,rows[row],top_rect[3]-top_rect[1])
        bottom.cd()
        ratio_frame=ROOT.TH1D('normalized_prior_'+era+'_ratio_frame','',int(span),0.,span)
        ratio_frame.SetDirectory(0);ratio_frame.SetStats(False)
        ratio_frame.SetMinimum(.5);ratio_frame.SetMaximum(1.5)
        ratio_frame.GetYaxis().SetTitle('Ratio to raw null')
        ratio_frame.GetYaxis().SetTitleSize(.10);ratio_frame.GetYaxis().SetTitleOffset(.40)
        ratio_frame.GetYaxis().SetLabelSize(.080);ratio_frame.GetYaxis().SetNdivisions(505)
        ratio_frame.GetXaxis().SetLabelSize(0.);ratio_frame.GetXaxis().SetTickLength(0.)
        ratio_frame.Draw('AXIS');objects.append(ratio_frame)
        for sample in rows[row]:
            sl=slice(sample['start'],sample['end']+1)
            edges=np.asarray(sample['xedges']);centers=(edges[:-1]+edges[1:])/2.
            raw=np.asarray(values['null'])[sl];valid=np.flatnonzero(raw!=0.)
            baseline=ROOT.TLine(edges[0],1.,edges[-1],1.)
            baseline.SetLineColor(colors['raw']);baseline.SetLineWidth(2);baseline.Draw();objects.append(baseline)
            series=[(values['null_profiled'],colors['null'],False)]
            if not null_only:series.append((values['best_profiled'],colors['best'],False))
            series.append((data,ROOT.kBlack,True))
            for vector,color,is_data in series:
                graph=ROOT.TGraphErrors(len(valid));graph.SetLineColor(color);graph.SetLineWidth(2)
                graph.SetMarkerColor(color);graph.SetMarkerStyle(20);graph.SetMarkerSize(.55)
                local=np.asarray(vector)[sl]
                for j,i in enumerate(valid):
                    graph.SetPoint(j,float(centers[i]),float(local[i]/raw[i]))
                    graph.SetPointError(j,0.,float(errors[sl][i]/abs(raw[i])) if is_data else 0.)
                graph.Draw('P SAME' if is_data else 'LP SAME');objects.append(graph)
        if row==1:
            label_samples={s['col']:s for s in rows[0]}
            label_samples.update({s['col']:s for s in rows[1]})
            for sample in sorted(label_samples.values(),key=lambda s:s['col']):
                edges=np.asarray(sample['xedges'])
                y1,y2,number_y=.285,.255,.205
                bar=ROOT.TLine(xpos(bottom,edges[0]),y1,xpos(bottom,edges[-1]),y1)
                bar.SetNDC(True);bar.SetLineColor(ROOT.kBlack);bar.Draw();objects.append(bar)
                for x,label in sample['energy_ticks']:
                    tick=ROOT.TLine(xpos(bottom,x),y1,xpos(bottom,x),y2)
                    tick.SetNDC(True);tick.SetLineColor(ROOT.kBlack);tick.Draw();objects.append(tick)
                    align=(13 if abs(x-edges[0])<1e-9 else
                           (33 if abs(x-edges[-1])<1e-9 else 23))
                    text(bottom,xpos(bottom,x),number_y,label,size=.10,align=align,font=62)
        for slot in slots:
            if slot['col'] not in occupied:blank(bottom,slot)
        separators(bottom)
        frame_border(bottom)
    canvas.cd()
    text(canvas,.525,.022,'Energy (GeV)',size=.018,align=22)
    null_q,null_res,null_pen,_=values['null_result']
    best_q,best_res,best_pen,_=values['best_result']
    text(canvas,.075,.994,f'{ntuple_tag}: '+getattr(prior,'plot_label',f'normalized {flux_source} prior, K={prior.K}, s={flux_scale:g}'),
         size=.021,align=13,font=62)
    stats=('#chi^{2}_{null}=%.3f'%null_q)
    if not null_only:stats+='; #chi^{2}_{best}=%.3f; #Delta#chi^{2}=%.3f'%(best_q,null_q-best_q)
    text(canvas,.52,.994,stats,size=.0205,align=13,font=62)
    text(canvas,.52,.968,'Null: residual=%.3f; penalty=%.3f'%(null_res,null_pen),
         size=.0195,align=13,font=62)
    if not null_only:
        text(canvas,.075,.968,'#Delta m^{2}=%.3f eV^{2}, |U_{e4}|^{2}=%.4f, |U_{#mu4}|^{2}=%.4f, |U_{#tau4}|^{2}=%.4f'%
             tuple(params[k] for k in ('m','ue4','umu4','utau4')),size=.021,align=13,font=62)
    legend=ROOT.TLegend(.075,.925,.975,.945);legend.SetBorderSize(0);legend.SetFillStyle(0)
    legend.SetTextFont(62);legend.SetTextSize(.018);legend.SetNColumns(4 if not null_only else 3)
    if 'data' in legend_hists:legend.AddEntry(legend_hists['data'],'Data (bin errors)','lep')
    for key,label in [('raw','Raw null'),('null','Profiled null'),('best','Profiled best fit')]:
        if key in legend_hists:legend.AddEntry(legend_hists[key],label,'l')
    legend.Draw();objects.append(legend)
    canvas.Update()
    scale_tag=format(flux_scale,'g').replace('.','p').replace('-','m')
    name=(f'{ntuple_tag}_stitched_rows_{plot_tag}_'+getattr(prior,'plot_file_tag',f'normalizedFluxPrior_{flux_source}')
          +f'_K{prior.K}_s{scale_tag}_{params["m"]:.3f}_{params["ue4"]:.4f}'
          f'_{params["umu4"]:.4f}_{params["utau4"]:.4f}.png')
    path=output_dir/name
    canvas.SaveAs(str(path));canvas.SaveAs(str(path.with_suffix('.pdf')))
    canvas.Close()
    for file in (path,path.with_suffix('.pdf')):
        if not file.is_file() or file.stat().st_size==0:raise RuntimeError('Plot was not created: '+str(file))
    print('Saved old-style ME/LE stitched fit plot:',path)
    return path


def saved_fit_plot_values(report):
    """Validate and recover already fitted curves; no prior solve or optimizer."""
    data = np.asarray(report['data'], dtype=float)
    errors = np.asarray(report['data_bin_errors'], dtype=float)
    cov = np.asarray(report['nonflux_residual_covariance'], dtype=float)
    if data.ndim != 1 or not len(data) or errors.shape != data.shape or cov.shape != (len(data),len(data)):
        raise ValueError('Saved fit has inconsistent spectrum/covariance dimensions')
    if not np.isfinite(data).all() or not np.isfinite(errors).all() or np.any(errors<0) or not np.isfinite(cov).all():
        raise ValueError('Saved fit has invalid data/errors/covariance')
    def snapshot(value):
        pred = np.asarray(value['prediction'], dtype=float)
        shift = np.asarray(value['flux_correction'], dtype=float)
        profiled = np.asarray(value['profiled'], dtype=float)
        if any(v.shape!=data.shape or not np.isfinite(v).all() for v in (pred,shift,profiled)):
            raise ValueError('Saved fitted spectrum has invalid dimensions/values')
        np.testing.assert_allclose(profiled,pred+shift,rtol=1e-11,atol=1e-9)
        total,residual,penalty = (float(value[k]) for k in ('chi2','residual_chi2','pull_penalty'))
        if not np.isfinite([total,residual,penalty]).all():
            raise ValueError('Saved objective is not finite')
        np.testing.assert_allclose(total,residual+penalty,rtol=1e-10,atol=1e-7)
        return pred,profiled,(total,residual,penalty,shift)
    null,null_profiled,null_result = snapshot(report['null'])
    best,best_profiled,best_result = snapshot(report.get('best',report['null']))
    values=dict(null=null,null_profiled=null_profiled,best_profiled=best_profiled,
                null_result=null_result,best_result=best_result,
                nonflux_sigma=np.sqrt(np.maximum(np.diag(cov),0.)))
    return data,errors,null,best,values


def ReplotNormalizedFluxPrior(summary, output_dir=None, expected_tag=None, ntuple_tag='MAD', root_file=None):
    """Redraw saved JSON results, using ROOT only for original axes/stat errors."""
    import json
    from types import SimpleNamespace
    report = json.loads(Path(summary).read_text())
    tag = report['hist_config_tag']
    if expected_tag is not None and tag != expected_tag:
        raise ValueError('Saved fit tag differs from --hist-config-tag')
    data,errors,null,best,values = saved_fit_plot_values(report)
    config = report.get('hist_config_contents')
    if config is None:
        raise ValueError('Saved JSON lacks hist_config_contents; provide the current saved fit summary')
    source = Path(root_file or report['root_file'])
    if not source.is_file():
        raise FileNotFoundError(source)
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    f = ROOT.TFile.Open(str(source),'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError('Invalid/recovered stitched file: '+str(source))
    try:
        mc,dh = f.Get('sample_mc'),f.Get('sample_data')
        if not mc or not dh:
            raise RuntimeError('Missing combined spectra in stitched file')
        def vector(h):
            return np.array([h.GetBinContent(i) for i in range(1,h.GetNbinsX()+1)])
        np.testing.assert_allclose(vector(mc),null,rtol=1e-10,atol=1e-8,err_msg='ROOT prediction differs from saved fit')
        np.testing.assert_allclose(vector(dh),data,rtol=1e-10,atol=1e-8,err_msg='ROOT data differ from saved fit')
        np.testing.assert_allclose([dh.GetBinError(i) for i in range(1,len(data)+1)],errors,rtol=1e-10,atol=1e-8)
        local={name:f.Get('mc_'+name) for name in config}
        if any(not h for h in local.values()):
            raise RuntimeError('Missing source spectra for physical energy labels')
        histogram=SimpleNamespace(mc_hists=local,GetMCHistogram=lambda:mc,GetDataHistogram=lambda:dh)
        p=report['parameters']
        params=dict(m=p['dm2'],ue4=p['ue4_sq'],umu4=p['umu4_sq'],utau4=p['utau4_sq'])
        null_only = 'best' not in report
        mode = 'ratios_dropped' if report.get('exclude_ratios_from_profiling',False) else 'all_bins'
        if null_only: mode += '_null'
        destination = Path(output_dir) if output_dir is not None else Path(summary).resolve().parent/'readable'
        print('Redrawing saved fit; no optimization or flux profiling is repeated.')
        print('Saved chi2 null:',values['null_result'][0],'best:',values['best_result'][0])
        return PlotNormalizedFluxPrior(histogram,SimpleNamespace(K=report['k']),data,null,best,
            params,config,destination,tag+'_'+mode,ntuple_tag,report['flux_source'],report['flux_scale'],
            null_only=null_only,saved_values=values)
    finally:
        f.Close()
