"""Estimator classes.

Each class targets one Stata command:

=========================  ========================
westata                    Stata
=========================  ========================
``OLS``                    ``regress``
``IV2SLS``                 ``ivregress 2sls``
``IVLIML``                 ``ivregress liml``
``IVGMM``                  ``ivregress gmm``
``FEOLS``                  ``reghdfe``
``Areg``                   ``areg``  (absorb= required)
``PanelOLS``               ``xtreg, fe``
``RandomEffects``          ``xtreg, re``
``BetweenOLS``             ``xtreg, be``
``FirstDifferenceOLS``     ``xtreg, fd``
=========================  ========================
"""

from westata.estimators.discrete import (
    Logit,
    NegativeBinomial,
    NegativeBinomialNB1,
    OrderedLogit,
    MultinomialLogit,
    OrderedProbit,
    Poisson,
    Probit,
)
from westata.estimators.hdfe import Areg, RegressHighDimFixedEffects, reghdfe
from westata.estimators.iv import IV2SLS, IVGMM, IVLIML
from westata.estimators.counts import (
    TruncatedNegativeBinomial,
    TruncatedPoisson,
    ZeroInflatedNegativeBinomial,
    ZeroInflatedPoisson,
)
from westata.estimators.limited import (
    EndogenousTreatmentRegress,
    Heckman,
    IntervalRegress,
    TruncatedRegress,
    GeneralizedNegBinRegress,
)
from westata.estimators.linear import Regress
from westata.estimators.newey import Newey, NeweyWestResults, check_time_spacing, newey_west
from westata.estimators.prais import Prais, PraisResults, prais, prais_winsten
from westata.estimators.rdrobust import (
    RDFuzzy,
    RDFuzzyResults,
    RDRobust,
    RDRobustResults,
    rd_fuzzy,
    rd_robust,
    rdrobust,
)
from westata.estimators.rdbwselect import RDBWSelectResults
from westata.estimators.rdplot import RDPlotResults, rdplot
from westata.estimators.rddensity import RDDensityResults, rddensity
from westata.estimators.rdrandinf import RDRandInfResults, rdrandinf
from westata.estimators.rdwinselect import RDWinSelectResults, rdwinselect
from westata.estimators.rdsensitivity import RDSensitivityResults, rdsensitivity
from westata.estimators.rdrbounds import RDRBoundsResults, rdrbounds
from westata.estimators.rdmc import RDMCResults, rdmc
from westata.estimators.rdmcplot import RDMCPlotResults, rdmcplot
from westata.estimators.rdms import RDMSResults, rdms
from westata.estimators._rdbwselect_core import rdbwselect
from westata.estimators.teffects_ra import TreatmentEffectsRaResults, TreatmentEffectsRa, treatment_effects_ra
from westata.estimators.psmatch import (
    PsmatchResults,
    TreatmentEffectsPsmatch,
    treatment_effects_psmatch,
)
from westata.estimators.nnmatch import NnmatchResults, TreatmentEffectsNnmatch, treatment_effects_nnmatch
from westata.estimators.panel_dynamic import PanelAbond
from westata.estimators.panel_nonlinear import (
    PanelRegressPA,
    PanelLogit,
    PanelNbRegress,
    PanelPoisson,
    PanelProbit,
    PanelTobit,
)
from westata.estimators.panel_iv import (
    PanelUnitRootResults,
    PanelGls,
    PanelIVRegress,
    PanelPcse,
    PanelUnitroot,
)
from westata.estimators.did import DIDRegress, estat_bdecomp, PanelDIDRegress, estat_bdecomp, estat_ptrends, estat_granger
from westata.estimators.treatreg_effects import (
    AIPW,
    IPW,
    NearestNeighbourMatching,
    RegressionAdjustment,
    TreatmentEffectResults,
)
from westata.estimators.nonlinear import Frontier, Nl
from westata.estimators.resample import Bootstrap, estat_bootstrap, Jackknife, Permute
from westata.estimators.xtunitroot_llc import LlcResults, levin_lin_chu
from westata.estimators.xtunitroot_ht import HarrisTzavalis, HarrisTzavalisResults, harris_tzavalis
from westata.estimators.xtunitroot_breitung import Breitung, BreitungResults, breitung
from westata.estimators.xtunitroot_fisher import Fisher, FisherResults, fisher
from westata.estimators.xtunitroot_ips import IpsResults, im_pesaran_shin
from westata.estimators.xtunitroot_hadri import Hadri, HadriResults, hadri
from westata.estimators.survey import (
    SurveyDesign,
    SurveyLogit,
    SurveyMean,
    SurveyProportion,
    SurveyRegress,
    SurveyTotal,
)
from westata.estimators.systems import ErrorsInVariablesRegress, Manova, ManovaResults, MultivariateRegress, SeeminglyUnrelatedRegress
from westata.estimators.quantile import QuantileRegress, RobustRegress
from westata.estimators.quantile_boot import BootstrappedQuantileRegress, SimultaneousQuantileRegress
from westata.estimators.panel import (
    PanelRegressMLE,
    PanelRegressBE,
    PanelRegressFD,
    PanelRegressFE,
    PanelRegressRE,
)
from westata.estimators.tobit import Tobit
from westata.estimators.synth import Synth, SynthResults, synth
from westata.estimators.synth2 import Synth2, Synth2Results, synth2
from westata.estimators.ivsvar import IVSVAR, IvSvarResults, ivsvar
from westata.estimators.tseries import (
    ARIMA,
    GARCH,
    JohansenResults,
    VAR,
    VARResults,
    VECM,
    VECMResults,
    UnitRootResults,
    unitroot,
    dfuller,
    pperron,
)

__all__ = [
    "Synth2",
    "Synth",
    "RDRobust",
    "RDBWSelectResults",
    "RDPlotResults",
    "RDDensityResults",
    "RDRandInfResults",
    "rdrandinf",
    "RDWinSelectResults",
    "rdwinselect",
    "RDSensitivityResults",
    "rdsensitivity",
    "RDRBoundsResults",
    "rdrbounds",
    "RDMCResults",
    "rdmc",
    "RDMCPlotResults",
    "rdmcplot",
    "RDMSResults",
    "rdms",
    "rddensity",
    "rdplot",
    "rdbwselect",
    "TreatmentEffectsNnmatch",
    "TreatmentEffectsPsmatch",
    "TreatmentEffectsRa",
    "Prais",
    "Newey",
    "estat_ptrends",
    "estat_granger",
    "JohansenResults",
    "VECMResults",
    "VARResults",
    "PanelUnitRootResults",
    "LlcResults",
    "levin_lin_chu",
    "harris_tzavalis",
    "breitung",
    "fisher",
    "FisherResults",
    "Fisher",
    "BreitungResults",
    "Breitung",
    "HarrisTzavalisResults",
    "HarrisTzavalis",
    "IpsResults",
    "HadriResults",
    "Hadri",
    "hadri",
    "im_pesaran_shin",
    "Permute",
    "Bootstrap",
    "estat_bootstrap",
    "Jackknife",
    "SurveyLogit",
    "SurveyRegress",
    "SurveyProportion",
    "SurveyTotal",
    "SurveyMean",
    "SurveyDesign",
    "TreatmentEffectResults",
    "NearestNeighbourMatching",
    "AIPW",
    "IPW",
    "RegressionAdjustment",
    "PanelDIDRegress",
    "DIDRegress",
    "estat_bdecomp",
    "Frontier",
    "Nl",
    "ManovaResults",
    "Manova",
    "ErrorsInVariablesRegress",
    "MultivariateRegress",
    "SeeminglyUnrelatedRegress",
    "PanelAbond",
    "PanelNbRegress",
    "PanelPoisson",
    "PanelTobit",
    "PanelProbit",
    "PanelLogit",
    "PanelUnitroot",
    "PanelPcse",
    "PanelGls",
    "PanelIVRegress",
    "BootstrappedQuantileRegress",
    "SimultaneousQuantileRegress",
    "RobustRegress",
    "QuantileRegress",
    "TruncatedNegativeBinomial",
    "TruncatedPoisson",
    "ZeroInflatedNegativeBinomial",
    "ZeroInflatedPoisson",
    "EndogenousTreatmentRegress",
    "Heckman",
    "IntervalRegress",
    "TruncatedRegress",
    "GeneralizedNegBinRegress",
    "Regress",
    "newey_west",
    "NeweyWestResults",
    "PraisResults",
    "prais",
    "prais_winsten",
    "RDRobustResults",
    "rdrobust",
    "rd_robust",
    "rd_fuzzy",
    "RDFuzzyResults",
    "RDFuzzy",
    "TreatmentEffectsRaResults",
    "treatment_effects_ra",
    "PsmatchResults",
    "treatment_effects_psmatch",
    "NnmatchResults",
    "treatment_effects_nnmatch",
    "check_time_spacing",
    "IV2SLS",
    "IVLIML",
    "IVGMM",
    "Areg",
    "RegressHighDimFixedEffects", "reghdfe",
    "PanelRegressFE",
    "PanelRegressRE",
    "PanelRegressMLE",
    "PanelRegressPA",
    "PanelRegressBE",
    "PanelRegressFD",
    "Logit",
    "Probit",
    "Poisson",
    "NegativeBinomial",
    "OrderedLogit",
    "MultinomialLogit",
    "OrderedProbit",
    "Tobit",
    "SynthResults",
    "synth",
    "Synth2Results",
    "synth2",
    "ARIMA",
    "VAR",
    "VECM",
    "GARCH",
    "UnitRootResults",
    "unitroot",
    "IVSVAR",
    "IvSvarResults",
    "ivsvar",
    "RDBWSelect",
    "RDPlot",
    "RDDensity",
    "RDMC",
    "RDMCPlot",
    "RDMS",
    "rdbwdensity",
]

from westata.estimators._rdbwselect_core import RDBWSelect
from westata.estimators.rdplot import RDPlot
from westata.estimators.rddensity import RDDensity
from westata.estimators.rdmc import RDMC
from westata.estimators.rdmcplot import RDMCPlot
from westata.estimators.rdms import RDMS

from westata.estimators.rdbwdensity import rdbwdensity
