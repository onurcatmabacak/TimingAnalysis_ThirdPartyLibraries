"""Thread/long-run capabilities for every registered tool.

The values are *declared capabilities*, not promises.  They are used by the
scheduler to decide which jobs run serially with a full thread budget and which
can run concurrently, and by the report to label whether a wall time reflects
intra-object parallelisation.
"""
from __future__ import annotations

THREADS = {
    "pds_lorentz": 4,
    "stingray_pds": 4,          # multiprocessing over Bartlett segments
    "stingray_dynamical": 1,
    "hendrics_pds": 4,          # MPI/multiprocessing over segments
    "maltpynt_pds": 4,          # --nproc is batch; single-obs path is serial
    "xronos_pds": 1,            # XRONOS powspec is serial
    "astropy_lsp": 2,           # numpy/BLAS in the fast method
    "pyastronomy_glsp": 1,
    "wwz_libwwz": 4,            # joblib fan-out over tau
    "wavelet_morlet": 2,
    "pdm_phase": 4,
    "gp_celerite": 2,
    "bayes_lorentz": 4,
    "emd_hht": 2,
    "vmd_qpo": 1,
    "qpo_estimation": 4,
    "qpoml": 1,
    "pylcsim": 1,
    "badmet": 1,
    "spectral_fit": 1,
    "xspec_fit": 1,            # one serial PyXspec fit
    "archival_timing": 4,
}

LONG = {
    "qpo_estimation",      # GP nested sampling
    "hendrics_pds",        # HEASoft image
    "maltpynt_pds",        # HEASoft + CALDB image
    "xronos_pds",          # HEASoft image; ~100 s for a 7.5M-bin LC
    "xspec_fit",           # official HEASoft image; fit itself is seconds
}

GPU = {"stingray_pds": "CUDA histogram path via numba (optional, large event lists)"}

FULL_CAPABILITY = {
    "pds_lorentz": "binned/averaged Leahy PDS; bent power-law null; multi-Lorentzian QPO",
    "stingray_pds": "AveragedPowerspectrum, Leahy/frac normalisation, Bartlett segments, Lorentzian fit",
    "stingray_dynamical": "time-frequency dynamical PDS with segment_size/sample_time control",
    "hendrics_pds": "HENfspec/HENlcurve on event lists or light curves; MPI segment parallelisation",
    "maltpynt_pds": "NuSTAR cross-PDS with dead-time treatment",
    "xronos_pds": "XRONOS powspec fractional-rms PDS (normalization=2) + shared bent-null Lorentzian fit",
    "astropy_lsp": "fast/chi2 Lomb-Scargle, Baluev FAP, bootstrap, floating mean",
    "pyastronomy_glsp": "GLS with ZK normalisation and analytic FAP",
    "wwz_libwwz": "Foster WWZ, linear/octave frequency bands, parallel tau",
    "wavelet_morlet": "Morlet CWT, red-noise Monte Carlo significance",
    "pdm_phase": "PDM with bootstrap error and surrogate FAP",
    "gp_celerite": "DRW vs DRW+QPO kernels, celerite2 marginal likelihood",
    "bayes_lorentz": "dynesty evidence for null vs Lorentzian QPO",
    "emd_hht": "EEMD + Hilbert transform instantaneous frequency",
    "vmd_qpo": "VMD mode decomposition and centre-frequency tracking",
    "qpo_estimation": "GP QPO search with nested-sampling evidence",
    "qpoml": "ML classifier (research code)",
    "pylcsim": "PSD-based light-curve simulation for injection/recovery",
    "badmet": "AGN mass from DRW timescale, X-ray luminosity and excess variance",
    "spectral_fit": "RMF/ARF forward-folded phase-resolved X-ray spectroscopy",
    "xspec_fit": "XSPEC/PyXspec PHA+RMF/ARF fit: energy filter, model expression, C-statistic and 1-sigma errors",
    "archival_timing": "archival RXTE/XMM/NICER event-list kHz QPO search and diagnostics",
}

DEPENDENT_TOOLS = {"pylcsim"}


def threads_for(tool: str) -> int:
    return int(THREADS.get(tool, 1))


def is_threaded(tool: str) -> bool:
    return threads_for(tool) > 1


def is_long(tool: str) -> bool:
    return tool in LONG


def full_capability(tool: str) -> str:
    return FULL_CAPABILITY.get(tool, "declared capability not documented")
