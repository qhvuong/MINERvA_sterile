"""Physical-bin selection and ME/LE plot layout; never changes fitted values."""
from pathlib import Path
import json
import math
import re

SAMPLE = re.compile(r'^(fhc|rhc)_(elastic|nue_selection|ratio|numu_selection)(_me)?$')


def grid_cell(name):
    match = SAMPLE.fullmatch(name)
    if not match:
        raise ValueError('Unsupported stitched plot sample: '+name)
    beam,channel,suffix = match.groups()
    row = 0 if suffix else 1  # ME above LE.
    group = 0 if channel=='elastic' else (2 if channel=='numu_selection' else 1)
    return row,2*group+(beam=='rhc')


def physical_samples(hist_config, source_hists, total_bins, min_content=1.):
    """Recover actual selected source bins, including holes in the bin map."""
    config = (hist_config if isinstance(hist_config,dict)
              else json.loads(Path(hist_config).read_text()))
    samples=[];next_bin=0;cells=set()
    for name,info in sorted(config.items(),key=lambda item:item[1]['start']):
        start,end = int(info['start']),int(info['end'])
        if start!=next_bin or end<start-1:
            raise ValueError('Noncontiguous or invalid stitched mapping for '+name)
        n=end-start+1
        if n==0:
            continue
        hist=source_hists.get(name)
        if hist is None:
            raise ValueError('Missing source histogram for physical energy labels: '+name)
        kept=[i for i in range(1,hist.GetNbinsX()+1) if hist.GetBinContent(i)>min_content]
        if len(kept)!=n:
            raise ValueError('{}: {} stitched bins but {} selected source bins'.format(name,n,len(kept)))
        edges=[float(hist.GetBinLowEdge(i)) for i in range(1,hist.GetNbinsX()+2)]
        if any(not math.isfinite(x) for x in edges) or any(b<=a for a,b in zip(edges,edges[1:])):
            raise ValueError('Invalid source energy edges: '+name)
        row,col=grid_cell(name)
        if (row,col) in cells:
            raise ValueError('More than one active sample maps to plot cell '+str((row,col)))
        cells.add((row,col))
        samples.append(dict(name=name,start=start,end=end,row=row,col=col,
            kind='elastic' if 'elastic' in name else ('ratio' if 'ratio' in name else 'cc'),
            source_bins=kept,edges=edges,
            energy_bins=[(edges[i-1],edges[i]) for i in kept]))
        next_bin=end+1
    if next_bin!=total_bins or not samples:
        raise ValueError('Physical sample map does not cover the stitched vector')
    return samples


def stitched_era_rows(samples):
    """Two old-style stitched rows with aligned channel/beam slots.

    These are display coordinates, not a physical energy axis. Each sample's
    bins retain equal display width; energy labels annotate positions within their real analysis bins.
    No fitted values are interpolated, rebinned or divided by bin width.
    """
    weights=[6.,6.,12.,12.,12.,12.]
    boundaries=[0.]
    for weight in weights:boundaries.append(boundaries[-1]+weight)
    slots=[]
    for col in range(6):
        kind=('elastic','electron','muon')[col//2]
        slots.append(dict(col=col,kind=kind,beam='FHC' if col%2==0 else 'RHC',
                          xlow=boundaries[col],xhigh=boundaries[col+1],
                          center=(boundaries[col]+boundaries[col+1])/2.))
    rows={0:[],1:[]}
    for sample in samples:
        slot=slots[sample['col']]
        n=sample['end']-sample['start']+1
        edges=[slot['xlow']+(slot['xhigh']-slot['xlow'])*i/n for i in range(n+1)]
        targets=(.8,3.,6.,9.) if sample['kind']=='elastic' else (3.,5.5,10.,20.)
        candidates=[]
        for i,(lo,hi) in enumerate(sample['energy_bins']):
            candidates += [(lo,edges[i]),(hi,edges[i+1])]
        ticks=[]
        for target in targets:
            match=[x for e,x in candidates if math.isclose(e,target,rel_tol=0.,abs_tol=1e-9)]
            # For an interior tick (6 GeV lies inside the 5--7 GeV bin),
            # interpolate only within that actual retained physical bin.
            # No data or model contents are interpolated or rebinned.
            if not match:
                for i,(lo,hi) in enumerate(sample['energy_bins']):
                    if lo < target < hi:
                        match=[edges[i]+(target-lo)/(hi-lo)*(edges[i+1]-edges[i])]
                        break
            if match and not any(math.isclose(match[0],x,rel_tol=0.,abs_tol=1e-9) for x,label in ticks):
                label = (format(target,'.1f') if sample['kind']=='elastic' else format(target,'g'))
                ticks.append((match[0],label))
        rows[sample['row']].append(dict(sample,xedges=edges,energy_ticks=ticks))
    for row in rows:rows[row].sort(key=lambda sample:sample['col'])
    return boundaries[-1],slots,rows
