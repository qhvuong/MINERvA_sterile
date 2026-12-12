"""ROOT-free sample discovery and naming for JSON-driven stitching."""
import re

INPUT_NAME = re.compile(r'^(fhc|rhc)_(ccnuebar|ccnue|ccnumubar|ccnumu|elastic)(?:_(le|me))?$')
RATIO_NAME = re.compile(r'^(fhc|rhc)_ratio(_me)?$')
PATH_FIELDS = ('data', 'mc', 'bkgfit', 'swap_mc', 'prediction',
               'flux_oscillation_model', 'measurement_file', 'measurement_json',
               'prediction_template_2d')


def ratio_sources(name):
    match = RATIO_NAME.fullmatch(name)
    if not match:
        return None
    beam, suffix = match.group(1), match.group(2) or ''
    return beam+'_numu_selection'+suffix, beam+'_nue_selection'+suffix


def discover_samples(section, elastic_era=None):
    """Infer type/beam/era, reject typos/duplicates, retain JSON sample order.

    Unsuffixed CC keys denote LE. _me denotes ME. An explicit era may be
    supplied on an unsuffixed entry. Historical elastic_era=ME selects ME for
    unsuffixed elastic keys; BOTH means unsuffixed elastic keys denote LE.
    """
    if not isinstance(section, dict):
        raise ValueError('Input set must be an object')
    settings = section.get('_stitch', {})
    if not isinstance(settings, dict):
        raise ValueError('_stitch must be an object')
    unknown = set(settings)-{'order', 'n_flux_universes', 'remove_error_bands'}
    if unknown:
        raise ValueError('Unknown _stitch settings: '+str(sorted(unknown)))
    hint = str(elastic_era or section.get('elastic_era', 'LE')).upper()
    if hint not in ('LE', 'ME', 'BOTH'):
        raise ValueError('elastic_era must be LE, ME or BOTH')
    specs, seen = [], set()
    for key, cfg in section.items():
        if key in ('elastic_era', '_stitch'):
            continue
        match = INPUT_NAME.fullmatch(key)
        if not match:
            raise ValueError('Unknown sample key: '+key)
        if not isinstance(cfg, dict):
            raise ValueError('Sample configuration must be an object: '+key)
        if not isinstance(cfg.get('enabled', True), bool):
            raise ValueError('enabled must be true or false: '+key)
        if not cfg.get('enabled', True):
            continue
        beam, channel, suffix = match.groups()
        kind = 'elastic' if channel == 'elastic' else ('electron' if channel.startswith('ccnue') else 'muon')
        default = suffix.upper() if suffix else ('ME' if kind == 'elastic' and hint == 'ME' else 'LE')
        era = str(cfg.get('era', default)).upper()
        if era not in ('LE', 'ME') or (suffix and era != suffix.upper()):
            raise ValueError('Invalid/conflicting era for '+key)
        if kind == 'elastic' and era == 'LE' and beam != 'fhc':
            raise ValueError('No LE RHC elastic measurement is configured by the current loader')
        stem = 'elastic' if kind == 'elastic' else ('nue_selection' if kind == 'electron' else 'numu_selection')
        name = beam+'_'+stem+('_me' if era == 'ME' else '')
        if name in seen:
            raise ValueError('Duplicate beam/era/channel resolves to '+name)
        seen.add(name)
        required = ['prediction'] if kind == 'elastic' else ['data', 'mc']
        if kind == 'electron':
            required += ['bkgfit', 'swap_mc']
        if kind == 'elastic' and not cfg.get('flux_oscillation_model'):
            required += ['prediction_template_2d']
        for field in required:
            if not isinstance(cfg.get(field), str) or not cfg[field].strip():
                raise ValueError('{} requires {}'.format(key, field))
        specs.append(dict(key=key, name=name, beam=beam, era=era, kind=kind,
                          title='{} {} {}'.format(era, beam.upper(),
                              '#nu+e' if kind == 'elastic' else ('CC electron' if kind == 'electron' else 'CC muon')),
                          config=cfg))
    if not specs:
        raise ValueError('No enabled samples in input set')
    return specs


def planned_order(specs, ratio_mode=False, requested=None):
    """Keep elastic first, then LE/ME electron-or-ratio and muon samples."""
    by_name = {s['name']:s for s in specs}
    pairs = []
    if ratio_mode:
        for era in ('LE', 'ME'):
            suffix = '_me' if era == 'ME' else ''
            for beam in ('fhc', 'rhc'):
                ratio = beam+'_ratio'+suffix
                numerator, denominator = ratio_sources(ratio)
                if numerator in by_name and denominator in by_name:
                    pairs.append(dict(name=ratio, numerator=numerator, denominator=denominator,
                                      beam=beam, era=era))
    replaced = {p['denominator']:p['name'] for p in pairs}
    rank = {'elastic':0, 'electron':1, 'muon':2}
    ordered = sorted(specs, key=lambda s:(0 if s['kind']=='elastic' else 1,
                         s['era']=='ME', rank[s['kind']], s['beam']=='rhc'))
    names = [replaced.get(s['name'], s['name']) for s in ordered]
    if requested is not None:
        if not isinstance(requested, list) or len(set(requested)) != len(requested) or set(requested) != set(names):
            raise ValueError('_stitch.order must list each output sample exactly once: '+str(names))
        names = requested
    return names, pairs
