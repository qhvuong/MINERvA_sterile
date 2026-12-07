"""Shared LO and existing effective-coupling/radiatively-corrected Tomalak model.

Tomalak retains the existing temporary muon-flavor factors (1.018 and 0.982).
LO uses tree-level couplings without radiative or temporary scale factors.
ROOT is imported only when fitting the frozen Tomalak correction CSVs.
"""
from array import array
import math
from pathlib import Path

FLAVORS = {"nue":12, "nuebar":-12, "numu":14, "numubar":-14}

ME = 0.00051099895


GEV2_TO_CM2 = 0.389379e-27


CLL_TOMALAK_NUE = 2.39818e-5


CLL_TOMALAK_NUMU = -0.90084e-5


CLR_TOMALAK = 0.76911e-5


TOMALAK_TOTAL_XSEC_SCALE = {
    "nue": 1.0,
    "nuebar": 1.0,
    "numu": 1.018,
    "numubar": 0.982,
}


PAPER_LEPTON_ENERGY_EDGES = [
    0.8,
    2.0,
    3.0,
    5.0,
    7.0,
    9.0,
    100.0,
]


def _read_two_column_csv(path):
    xs = []
    ys = []

    with open(
        path,
        "r",
        encoding="utf-8-sig",
    ) as f:
        for line in f:
            line = line.strip()

            if not line or line.startswith("#"):
                continue

            fields = [
                x.strip()
                for x in line.split(",")
            ]

            if len(fields) < 2:
                continue

            if (
                fields[0] == ""
                or fields[1] == ""
            ):
                continue

            try:
                x = float(fields[0])
                y = float(fields[1])
            except ValueError:
                continue

            xs.append(x)
            ys.append(y)

    if len(xs) < 7:
        raise RuntimeError(
            f"Need at least 7 points for a pol6 fit; "
            f"got {len(xs)} from {path}"
        )

    return xs, ys


def _fit_pol6_csv(path, name):
    """
    Reproduce Maria's TGraph(...)->Fit("pol6") parameterization.

    The Q option only suppresses ROOT fit output; it does not
    change the fit.
    """

    import ROOT

    xs, ys = _read_two_column_csv(path)

    xarr = array("d", xs)
    yarr = array("d", ys)

    graph = ROOT.TGraph(
        len(xs),
        xarr,
        yarr,
    )

    func = ROOT.TF1(
        name,
        "pol6",
        min(xs),
        max(xs),
    )

    status = graph.Fit(
        func,
        "Q",
    )

    if int(status) != 0:
        raise RuntimeError(
            f"pol6 fit failed for {path} "
            f"with ROOT fit status {int(status)}"
        )

    return [
        func.GetParameter(i)
        for i in range(7)
    ]


class RadCorrTomalak:
    """
    Python port of Maria's RadCorrectionTomalak.cxx.
    """

    def __init__(
        self,
        f1_csv,
        f10_csv,
        label,
    ):
        self.label = label

        self.a = _fit_pol6_csv(
            f1_csv,
            f"tomalak_pol6_{label}_f1",
        )

        self.b = _fit_pol6_csv(
            f10_csv,
            f"tomalak_pol6_{label}_f10",
        )

        print(
            f"Tomalak pol6 coefficients for {label}:"
        )

        print(
            "  E_nu = 1 GeV :",
            " ".join(
                f"{x:.12e}"
                for x in self.a
            ),
        )

        print(
            "  E_nu = 10 GeV:",
            " ".join(
                f"{x:.12e}"
                for x in self.b
            ),
        )

    def get(self, Enu, y):
        if Enu <= 0.0:
            return 0.0

        log_interp = (
            math.log(Enu)
            / math.log(10.0)
        )

        rad_percent = 0.0
        y_power = 1.0

        for ak, bk in zip(
            self.a,
            self.b,
        ):
            coeff = (
                ak
                + (bk - ak) * log_interp
            )

            rad_percent += (
                coeff * y_power
            )

            y_power *= y

        return rad_percent / 100.0


def get_tomalak_couplings(flavor):
    if flavor in (
        "nue",
        "nuebar",
    ):
        cLL = CLL_TOMALAK_NUE

    elif flavor in (
        "numu",
        "numubar",
    ):
        cLL = CLL_TOMALAK_NUMU

    else:
        raise ValueError(
            f"Unknown flavor: {flavor}"
        )

    return cLL, CLR_TOMALAK


def te_max(Enu):
    return (
        2.0 * Enu * Enu
        / (ME + 2.0 * Enu)
    )


def dsigma_dTe_tomalak(
    Enu,
    Te,
    flavor,
    rad_corr,
):
    """
    Maria's DSigmaDY_Tomalak() converted to d sigma / d T_e,
    with the temporary total-cross-section normalization correction.
    """

    if Enu <= 0.0:
        return 0.0

    if (
        Te <= 0.0
        or Te > te_max(Enu)
    ):
        return 0.0

    y = Te / Enu

    if not (0.0 < y < 1.0):
        return 0.0

    cLL, cLR = get_tomalak_couplings(
        flavor
    )

    factor = (
        ME
        * Enu
        / (4.0 * math.pi)
    )

    if flavor in (
        "nue",
        "numu",
    ):
        bracket = (
            cLL * cLL
            + cLR * cLR
            * (1.0 - y)
            * (1.0 - y)
            - cLL
            * cLR
            * ME
            * y
            / Enu
        )

    elif flavor in (
        "nuebar",
        "numubar",
    ):
        bracket = (
            cLR * cLR
            + cLL * cLL
            * (1.0 - y)
            * (1.0 - y)
            - cLR
            * cLL
            * ME
            * y
            / Enu
        )

    else:
        raise ValueError(
            f"Unknown flavor: {flavor}"
        )

    # ----------------------------------------------------------
    # Base Tomalak differential cross section
    # ----------------------------------------------------------

    dsigma_dy = (
        factor
        * bracket
    )

    # ----------------------------------------------------------
    # Tomalak radiative correction
    # ----------------------------------------------------------

    delta = rad_corr.get(
        Enu,
        y,
    )

    dsigma_dy *= (
        1.0 + delta
    )

    # ----------------------------------------------------------
    # Temporary total-cross-section normalization correction
    #
    # nu_mu     -> x 1.018
    # nubar_mu  -> x 0.982
    # electron flavors unchanged
    # ----------------------------------------------------------

    xsec_scale = (
        TOMALAK_TOTAL_XSEC_SCALE[
            flavor
        ]
    )

    dsigma_dy *= xsec_scale

    # Convert d sigma / d y -> d sigma / d T_e
    # and GeV^-2 -> cm^2.
    return (
        dsigma_dy
        / Enu
        * GEV2_TO_CM2
    )


def dsigma_dTe_lo(enu, te, flavor, sin2thetaW=0.23129):
    """Tree-level d sigma / d Te in cm^2/GeV; energies in GeV."""
    me = 0.00051099895
    if flavor not in FLAVORS:
        raise ValueError("Unknown flavor: " + flavor)
    if enu <= 0 or te < 0 or te > 2*enu*enu/(me+2*enu):
        return 0.0
    gl = sin2thetaW + (0.5 if flavor in ("nue", "nuebar") else -0.5)
    gr = sin2thetaW
    if flavor.endswith("bar"):
        gl, gr = gr, gl
    y = te/enu
    return (2*(1.1663787e-5)**2*me/math.pi *
            (gl*gl + gr*gr*(1-y)**2 - gl*gr*me*te/enu**2) *
            0.389379e-27)


def xsec_scales(model):
    if model == 'tomalak':
        return dict(TOMALAK_TOTAL_XSEC_SCALE)
    if model == 'lo':
        return {f:1. for f in FLAVORS}
    raise ValueError('Unknown cross-section model: '+str(model))


def cross_section(flavor, model, tomalak_dir=None, sin2thetaW=.23129):
    if flavor not in FLAVORS:
        raise ValueError('Unknown flavor: '+str(flavor))
    if model == 'lo':
        if not math.isfinite(sin2thetaW) or not 0 < sin2thetaW < 1:
            raise ValueError('Require 0 < sin2thetaW < 1')
        return lambda e,t:dsigma_dTe_lo(e,t,flavor,sin2thetaW)
    if model != 'tomalak':
        raise ValueError('Unknown cross-section model: '+str(model))
    if tomalak_dir is None:
        raise ValueError('Tomalak correction directory required')
    names={'nue':'electronNeutrinos','nuebar':'electronAntineutrinos',
           'numu':'muonNeutrinos','numubar':'muonAntineutrinos'}
    directory=Path(tomalak_dir)
    rad=RadCorrTomalak(str(directory/('f1_'+names[flavor]+'.csv')),
                       str(directory/('f10_'+names[flavor]+'.csv')),flavor)
    return lambda e,t:dsigma_dTe_tomalak(e,t,flavor,rad)
