"""Layered multiple importance sampling (LMIS) for focused Bayesian experimental design.

Clean 2026 re-implementation of Feng & Marzouk (arXiv:1903.11187) from the manuscript text.
"""
from .estimators import (ANCESTOR_2015, ANCESTOR_QUIRKS, PRINTED, EIGResult, LMISOptions, SupportError,
                         exact_inner, lmis, nmc_prior, posterior_is)
from .models import LinearGaussian, Mossbauer

__all__ = ["LMISOptions", "EIGResult", "PRINTED", "ANCESTOR_QUIRKS", "ANCESTOR_2015", "SupportError", "lmis",
           "nmc_prior", "exact_inner", "posterior_is", "LinearGaussian", "Mossbauer"]
