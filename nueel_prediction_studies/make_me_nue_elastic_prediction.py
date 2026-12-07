#!/usr/bin/env python3
"""Compatibility entry point. Use make_nue_elastic_prediction.py for new work."""
import sys
from make_nue_elastic_prediction import *
from make_nue_elastic_prediction import main as unified_main


def main(argv=None):
    args=list(sys.argv[1:] if argv is None else argv)
    # Preserve old ME command defaults; explicit arguments later in the list win.
    defaults=['--era','ME','--filename-pattern','{playlist}_{flavor}.root',
              '--flux-dir','/exp/minerva/data/users/qvuong/flux_studies/producedFluxes_p8_ME_offsetPPFX']
    return unified_main(defaults+args)


if __name__=='__main__':
    raise SystemExit(main())
