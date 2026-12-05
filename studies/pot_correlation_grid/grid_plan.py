"""Portable task configuration. No ROOT, grid commands or implicit BigGENIE."""
import re

SPECIES = {'numu': ('mu', -1), 'numubar': ('mu', 1),
           'nue': ('e', -1), 'nuebar': ('e', 1)}


def sample_config(label):
    playlist, species = label.split(':')
    playlist = playlist.upper()
    if species not in SPECIES:
        raise ValueError('Unsupported species: ' + species)
    if playlist in ('LE1', 'LE13C'):
        era, beam, offset = 'LE', 'FHC', 509
    elif playlist == 'LE5':
        era, beam, offset = 'LE', 'RHC', 811
    elif re.fullmatch(r'ME1[A-Z]', playlist):
        era, beam, offset = 'ME', 'FHC', 0
    elif re.fullmatch(r'ME[56][A-Z]', playlist):
        era, beam, offset = 'ME', 'RHC', 677
    else:
        raise ValueError('Unsupported playlist: ' + playlist)
    right_sign = ('numu', 'nue') if beam == 'FHC' else ('numubar', 'nuebar')
    flat = era == 'LE' and species not in right_sign
    flavor, helicity = SPECIES[species]
    response = era == 'LE' and species in ('nue', 'nuebar') and not flat
    return dict(playlist=playlist, species=species, era=era, beam=beam,
                offset=offset, flavor=flavor, helicity=helicity,
                response_file='assets/LE_BeamFocus_universes_nue.root' if response else None,
                flat_file='assets/flat_beamfocus_'+beam+'.csv' if flat else None,
                source_csv='assets/LE_pulls.csv' if era == 'LE' and not flat else 'assets/ME_pulls.csv',
                target_csv='assets/ME_pulls.csv',
                source_response=.02, target_response=.02,
                source_kind='flat_native_ME_average' if flat else ('regenerated_LE_electron' if response else 'native_tuple'),
                dataset='standard p8; BigGENIE normalization is not enabled')
