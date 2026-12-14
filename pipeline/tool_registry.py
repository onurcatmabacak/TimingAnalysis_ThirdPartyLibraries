"""Canonical registry of QPO/timing-analysis tools.

The registry is the single vocabulary for the planner, the runners, the
comparators and the documentation.  Every entry states what the tool *is*,
which data it is valid for, and how its uncertainty/significance is produced.

``status`` is deliberately honest:

``local``      our adapter/source lives in this repo and runs in ``qpo/<name>:latest``
``docker``     containerised upstream code; image built from ``Tools/<name>/``
``external``   documented/wired but not run on light curves (MaLTPyNT's image is
               built and tested on NuSTAR event files; excluded from detectors)
``reference``  our own implementation of a published method (also containerised)

All analysis tools execute in Docker (``pipeline/run_tools.py`` only calls
``docker run --network none``); the host venv holds orchestration dependencies
only, never analysis code.  No tool is run directly from the host venv.

Metadata was verified against PyPI/GitHub on 2026-11-17; see
``docs/TOOL_MATRIX.md`` for the evidence table and licences.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class Tool:
    name: str
    family: str                 # fourier | periodogram | wavelet | gp | bayes | decomposition | phase | simulation
    wave: tuple[str, ...]       # radio, submm, IR, optical, UV, X-ray, gamma-ray, multi
    sampling: tuple[str, ...]   # regular, uneven, events, both
    object_classes: tuple[str, ...]
    uncertainty: str            # how errors are obtained
    significance: str           # how a detection is claimed
    parallel: str               # none | threads | multiprocessing | mpi | gpu
    intra_object_parallel: bool
    licence: str
    source_url: str
    pip: str | None
    status: str
    config: str
    runner: str
    description: str
    caveat: str = ""

    def as_dict(self) -> dict:
        return asdict(self)


# Object-class vocabulary used by the planner and the catalogue.
CLASSES = ("agn", "bh_lmxb", "ns_lmxb", "hmxb", "ulx", "hlx", "grb", "any")


TOOLS: tuple[Tool, ...] = (
    # ------------------------------------------------------------------ Fourier
    Tool(
        name="pds_lorentz",
        family="fourier", wave=("X-ray", "gamma-ray", "optical", "radio", "multi"),
        sampling=("regular", "both"), object_classes=CLASSES,
        uncertainty="MLE covariance (Fisher) and 1/T frequency resolution",
        significance="Delta BIC / Delta AIC against a red-noise null; chi-square tail",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository)",
        source_url="local reference implementation (Leahy+1983; Belloni+2002)",
        pip=None, status="reference",
        config="configs/pds_lorentz/default.json",
        runner="python -m Tools.pds_lorentz.run",
        description="Binned/averaged Leahy PDS plus multi-Lorentzian maximum-likelihood fit and red-noise null comparison",
        caveat="Needs regular sampling (or GTIs). For uneven sampling use a periodogram tool.",
    ),
    Tool(
        name="stingray_pds",
        family="fourier", wave=("X-ray", "gamma-ray", "optical", "radio", "multi"),
        sampling=("regular", "events", "both"), object_classes=CLASSES,
        uncertainty="Averaged PDS; Poisson noise subtracted; MLE fit errors",
        significance="Delta BIC against a power-law/bending null; chi-square tail with 2M dof",
        parallel="multiprocessing", intra_object_parallel=True,
        licence="MIT",
        source_url="https://github.com/StingraySoftware/stingray",
        pip="stingray", status="local",
        config="configs/stingray_pds/default.json",
        runner="python -m Tools.stingray_pds.run",
        description="Stingray AveragedPowerspectrum (MIT, Huppenkothen+2019) with Lorentzian fitting; native multiprocessing for Bartlett segments",
        caveat="Default PDS normalisation is Leahy; rms is computed from the fit.",
    ),
    Tool(
        name="stingray_dynamical",
        family="fourier", wave=("X-ray", "gamma-ray", "multi"),
        sampling=("regular", "events", "both"), object_classes=CLASSES,
        uncertainty="Time-frequency resolution trade-off; no single error bar",
        significance="Power excess per time-frequency cell vs the median dynamical PDS",
        parallel="none", intra_object_parallel=False,
        licence="MIT",
        source_url="https://github.com/StingraySoftware/stingray",
        pip="stingray", status="local",
        config="configs/stingray_dynamical/default.json",
        runner="python -m Tools.stingray_dynamical.run",
        description="Stingray DynamicalPowerspectrum: tracks a transient QPO in time and frequency",
        caveat="Best for transient QPOs; not a substitute for a time-integrated significance test.",
    ),
    Tool(
        name="hendrics_pds",
        family="fourier", wave=("X-ray",), sampling=("events", "regular"), object_classes=("bh_lmxb", "ns_lmxb", "hmxb", "ulx", "agn"),
        uncertainty="Averaged PDS with error bars; HENfspec internals",
        significance="Delta chi-square / model comparison on the PDS",
        parallel="mpi", intra_object_parallel=False,
        licence="BSD-3-Clause",
        source_url="https://github.com/StingraySoftware/HENDRICS",
        pip="hendrics", status="docker",
        config="configs/hendrics_pds/default.json",
        runner="pipeline/runners/run_hendrics_pds_docker.sh",
        description="HENDRICS command-line spectral-timing suite (HENfspec, HENlcurve) on event lists",
        caveat="Event-list path expects HEASoft/CALDB mission files; light-curve path needs no CALDB.",
    ),
    Tool(
        name="maltpynt_pds",
        family="fourier", wave=("X-ray",), sampling=("events",), object_classes=("bh_lmxb", "ns_lmxb", "hmxb", "ulx"),
        uncertainty="Cross-power-density spectra with dead-time treatment",
        significance="PDS fit and model comparison (no built-in Bayes factor)",
        parallel="multiprocessing", intra_object_parallel=False,
        licence="BSD-3-Clause",
        source_url="https://bitbucket.org/mbachett/maltpynt",
        pip="maltpynt", status="external",
        config="configs/maltpynt_pds/default.json",
        runner="docs/HEAVY_TOOLS.md",
        description="MaLTPyNT NuSTAR timing with cross-PDS for dead-time-corrected variability",
        caveat="NuSTAR-specific; requires NuSTAR CALDB and mission event files.",
    ),
    Tool(
        name="xronos_pds",
        family="fourier", wave=("X-ray", "gamma-ray"), sampling=("regular", "events"),
        object_classes=("bh_lmxb", "ns_lmxb", "hmxb", "ulx"),
        uncertainty="Averaged PDS; MLE covariance on the Lorentzian parameters",
        significance=("Delta BIC against a bent/power-law null; one-sided Gaussian-equivalent "
                      "LRT (boundary-corrected p=0.5*chi2.sf(2*dlnL, k); sigma=norm.isf(p))"),
        parallel="none", intra_object_parallel=False,
        licence="HEASoft/XRONOS (NASA/GSFC; freely redistributable binaries)",
        source_url="https://heasarc.gsfc.nasa.gov/docs/xanadu/xronos/",
        pip=None, status="docker",
        config="configs/xronos_pds/default.json",
        runner="pipeline/runners/run_xronos_pds_docker.sh",
        description="XRONOS 6.0 powspec PDS (HEASoft 6.37.1) in a container, with the shared bent-null + Lorentzian maximum-likelihood fit",
        caveat="The PDS is XRONOS (not XSPEC) and the Lorentzian fit is the shared pipeline.statistics model, not an XSPEC model; XSPEC is the separate qpo/xspec_fit spectral fitter on the same official image.",
    ),
    # -------------------------------------------------------------- Periodogram
    Tool(
        name="astropy_lsp",
        family="periodogram", wave=("optical", "IR", "radio", "gamma-ray", "X-ray", "multi"),
        sampling=("uneven", "both"), object_classes=CLASSES,
        uncertainty="Analytic Baluev false-alarm probability; frequency resolution 1/T",
        significance="Baluev (2008) FAP plus bootstrap FAP",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause",
        source_url="https://github.com/astropy/astropy",
        pip="astropy", status="local",
        config="configs/astropy_lsp/default.json",
        runner="python -m Tools.astropy_lsp.run",
        description="Lomb-Scargle periodogram (fast/chi2) with analytic Baluev FAP and bootstrap calibration",
        caveat="Assumes white noise; red-noise false positives require the GP or WWZ cross-check.",
    ),
    Tool(
        name="pyastronomy_glsp",
        family="periodogram", wave=("optical", "IR", "radio", "gamma-ray", "multi"),
        sampling=("uneven", "both"), object_classes=CLASSES,
        uncertainty="Zechmeister & Kuerster normalisation; analytic FAP",
        significance="FAP(P_n) with the number of independent frequencies",
        parallel="none", intra_object_parallel=False,
        licence="MIT",
        source_url="https://github.com/sczesla/PyAstronomy",
        pip="PyAstronomy", status="local",
        config="configs/pyastronomy_glsp/default.json",
        runner="python -m Tools.pyastronomy_glsp.run",
        description="Generalized Lomb-Scargle (Zechmeister & Kuerster 2009) as an independent periodogram implementation",
        caveat="O(N*Nf) slower than astropy fast method; use for cross-checks.",
    ),
    Tool(
        name="wwz_libwwz",
        family="wavelet", wave=("optical", "IR", "radio", "gamma-ray", "multi"),
        sampling=("uneven", "both"), object_classes=CLASSES,
        uncertainty="Effective sample number per time-frequency cell",
        significance="WWZ power chi-square tail with effective dof; Monte Carlo calibrated",
        parallel="multiprocessing", intra_object_parallel=True,
        licence="Apache-2.0",
        source_url="https://github.com/isla-uh/libwwz",
        pip="libwwz", status="local",
        config="configs/wwz_libwwz/default.json",
        runner="python -m Tools.wwz_libwwz.run",
        description="Weighted Wavelet Z-transform (Foster 1996) for time-dependent QPOs",
        caveat="Trial factor is large; report the time-frequency maximum, not a single cell.",
    ),
    Tool(
        name="wavelet_morlet",
        family="wavelet", wave=("X-ray", "gamma-ray", "optical", "radio", "multi"),
        sampling=("regular", "uneven", "both"), object_classes=CLASSES,
        uncertainty="Scale-dependent wavelet power; MC noise model",
        significance="Monte Carlo against a red-noise light curve",
        parallel="threads", intra_object_parallel=False,
        licence="MIT (PyWavelets)",
        source_url="https://pywavelets.readthedocs.io",
        pip="PyWavelets", status="local",
        config="configs/wavelet_morlet/default.json",
        runner="python -m Tools.wavelet_morlet.run",
        description="Morlet continuous wavelet transform with red-noise Monte Carlo significance",
        caveat="Uses an ML red-noise estimate; not a full Bayesian model.",
    ),
    Tool(
        name="pdm_phase",
        family="periodogram", wave=("optical", "IR", "radio", "X-ray", "multi"),
        sampling=("uneven", "both"), object_classes=CLASSES,
        uncertainty="Bootstrap period error",
        significance="Bootstrap FAP against shuffling / red-noise surrogates",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository)",
        source_url="local reference implementation (Stellingwerf 1978)",
        pip=None, status="reference",
        config="configs/pdm_phase/default.json",
        runner="python -m Tools.pdm_phase.run",
        description="Phase Dispersion Minimization for non-sinusoidal, sparse signals",
        caveat="Less powerful than Lomb-Scargle for pure sinusoids; robust to shape.",
    ),
    # ------------------------------------------------------------- GP / Bayes
    Tool(
        name="gp_celerite",
        family="gp", wave=("optical", "IR", "radio", "gamma-ray", "X-ray", "multi"),
        sampling=("uneven", "both"), object_classes=CLASSES,
        uncertainty="GP marginal likelihood covariance (celerite2 solver)",
        significance="Delta ln L / Delta BIC between DRW and DRW+QPO kernels",
        parallel="threads", intra_object_parallel=False,
        licence="MIT",
        source_url="https://github.com/exoplanet-dev/celerite2",
        pip="celerite2", status="local",
        config="configs/gp_celerite/default.json",
        runner="python -m Tools.gp_celerite.run",
        description="Gaussian-process red-noise null (DRW) versus a quasi-periodic kernel; the modern standard for uneven AGN/optical data",
        caveat="Kernel choice is a model assumption; a QPO kernel can absorb red noise.",
    ),
    Tool(
        name="bayes_lorentz",
        family="bayes", wave=("X-ray", "gamma-ray", "optical", "radio", "multi"),
        sampling=("regular", "both"), object_classes=CLASSES,
        uncertainty="Posterior samples (nested sampling)",
        significance="Bayes factor Z(QPO+red noise)/Z(red noise)",
        parallel="multiprocessing", intra_object_parallel=True,
        licence="MIT (dynesty) / BSD-3-Clause (this repository)",
        source_url="https://github.com/joshspeagle/dynesty",
        pip="dynesty", status="local",
        config="configs/bayes_lorentz/default.json",
        runner="python -m Tools.bayes_lorentz.run",
        description="Nested-sampling evidence for a Lorentzian QPO on top of a bending power law",
        caveat="Slow; run after the frequentist pass. Evidence is prior-sensitive.",
    ),
    # ------------------------------------------------------- Decomposition / ML
    Tool(
        name="emd_hht",
        family="decomposition", wave=("X-ray", "gamma-ray", "optical", "radio", "multi"),
        sampling=("regular", "uneven", "both"), object_classes=CLASSES,
        uncertainty="Instantaneous frequency from the Hilbert transform",
        significance="Variance ratio of the QPO IMF vs surrogate components",
        parallel="threads", intra_object_parallel=False,
        licence="Apache-2.0",
        source_url="https://github.com/laszukdawid/PyEMD",
        pip="EMD-signal", status="local",
        config="configs/emd_hht/default.json",
        runner="python -m Tools.emd_hht.run",
        description="Empirical Mode Decomposition + Hilbert-Huang transform for non-stationary QPOs",
        caveat="Mode mixing; results depend on EEMD noise realisations.",
    ),
    Tool(
        name="vmd_qpo",
        family="decomposition", wave=("X-ray", "gamma-ray", "optical", "multi"),
        sampling=("regular", "uneven", "both"), object_classes=CLASSES,
        uncertainty="Mode centre frequency and bandwidth",
        significance="Energy ratio of the QPO mode vs residual modes",
        parallel="none", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository; method: Dragomiretskiy & Zosso 2014)",
        source_url="https://github.com/ChynJin/vmd4qpo (upstream GPL-3.0, documented only)",
        pip=None, status="reference",
        config="configs/vmd_qpo/default.json",
        runner="python -m Tools.vmd_qpo.run",
        description="Variational Mode Decomposition (own implementation) for phase-resolved QPO tracking",
        caveat="Mode number K must be chosen; not a statistical detection by itself.",
    ),
    # -------------------------------------------------- Third-party heavy codes
    Tool(
        name="phase_resolved",
        family="phase", wave=("X-ray", "gamma-ray"), sampling=("events",),
        object_classes=("bh_lmxb", "ns_lmxb", "hmxb", "ulx", "agn"),
        uncertainty="phase-bin Poisson errors",
        significance="chi-square of a fundamental sinusoid vs a constant",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository)",
        source_url="local reference implementation (phase folding; event selection)",
        pip=None, status="reference",
        config="configs/phase_resolved/default.json",
        runner="pipeline/runners/run_phase_resolved_docker.sh",
        description="Phase-resolved event folding in two energy bands: rates, hardness, soft/hard lag",
        caveat="Requires an event list and a known QPO frequency; it is a follow-up, not a blind search.",
    ),
    Tool(
        name="vmd4qpo",
        family="decomposition", wave=("X-ray", "gamma-ray", "optical", "multi"),
        sampling=("regular", "events", "both"),
        object_classes=("bh_lmxb", "ns_lmxb", "hmxb", "ulx", "agn", "any"),
        uncertainty="IMF centre and variance",
        significance="phase-randomised Monte Carlo on the IMF variance",
        parallel="none", intra_object_parallel=False,
        licence="GPL-3.0 (upstream; not vendored)",
        source_url="https://github.com/ChynJin/vmd4qpo",
        pip=None, status="docker",
        config="configs/vmd4qpo/default.json",
        runner="pipeline/runners/run_vmd4qpo_docker.sh",
        description="Improved VMD for QPO extraction (Qin et al. 2026), upstream GPL-3.0 in a pinned image",
        caveat="Needs a target frequency from a PDS prefit or expected_qpo_hz; decomposition is not a blind detection test.",
    ),
    Tool(
        name="multiband_timing",
        family="multiband", wave=("multi",), sampling=("both",),
        object_classes=("agn", "bh_lmxb", "ns_lmxb", "hmxb", "ulx", "any"),
        uncertainty="cross-spectral coherence and phase",
        significance="coherence at the candidate frequency (diagnostic)",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository)",
        source_url="local reference implementation (Welch CSD/coherence)",
        pip=None, status="reference",
        config="configs/multiband_timing/default.json",
        runner="pipeline/runners/run_multiband_timing_docker.sh",
        description="Cross-band coherence and lag between two aligned light curves",
        caveat="Requires two prepared sources with overlapping time coverage; coherence is not a QPO detection by itself.",
    ),
    Tool(
        name="spectral_timing",
        family="spectral_timing", wave=("X-ray", "gamma-ray"), sampling=("events",),
        object_classes=("bh_lmxb", "ns_lmxb", "hmxb", "ulx", "agn"),
        uncertainty="cross-spectral coherence and phase",
        significance="diagnostic (not a QPO search)",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository)",
        source_url="local reference implementation (rms/covariance/lag)",
        pip=None, status="reference",
        config="configs/spectral_timing/default.json",
        runner="pipeline/runners/run_spectral_timing_docker.sh",
        description="Energy-resolved rms spectrum, covariance spectrum, phase lags and phase-resolved PHA spectra",
        caveat="Needs an event list and a known QPO frequency; PHA model fitting needs an RMF/ARF (XSPEC step).",
    ),
    Tool(
        name="qpo_estimation",
        family="bayes", wave=("X-ray", "gamma-ray", "optical", "multi"),
        sampling=("regular", "events", "both"), object_classes=CLASSES,
        uncertainty="posterior from nested sampling",
        significance="Bayes factor between red-noise and red-noise+QPO",
        parallel="multiprocessing", intra_object_parallel=True,
        licence="MIT (setup.py)",
        source_url="https://github.com/MoritzThomasHuebner/QPOEstimation",
        pip=None, status="docker",
        config="configs/qpo_estimation/default.json",
        runner="pipeline/runners/run_qpo_estimation_docker.sh",
        description="QPOEstimation Whittle-likelihood + bilby evidence (upstream, pinned)",
        caveat="Nested sampling can take minutes; PDS is subsampled to max_bins; confirm with the PDS/LSP result.",
    ),
    Tool(
        name="qpoml",
        family="decomposition", wave=("X-ray",), sampling=("regular", "events"),
        object_classes=("bh_lmxb", "ns_lmxb"),
        uncertainty="classifier probability (not a physical error)",
        significance="cross-validated QPOML classifier probability/AUC",
        parallel="none", intra_object_parallel=False,
        licence="Not declared upstream (research code)",
        source_url="https://github.com/thissop/QPOML",
        pip=None, status="docker",
        config="configs/qpoml/default.json",
        runner="pipeline/runners/run_qpoml_docker.sh",
        description="QPOML feature-based QPO classifier trained on synthetic injections",
        caveat="Upstream ships no weights; the adapter trains at runtime and reports a supporting probability, not a detection test.",
    ),
    Tool(
        name="badmet",
        family="mass", wave=("X-ray", "optical", "UV", "radio", "multi"),
        sampling=("regular", "uneven", "both"), object_classes=("agn",),
        uncertainty="MCMC posterior (emcee) on log10 M_BH",
        significance="posterior median with 16/84 percentiles; a mass estimate, not a detection",
        parallel="none", intra_object_parallel=False,
        licence="MIT (upstream BADMET v1.0.0)",
        source_url="https://github.com/xiaris/BADMET",
        pip=None, status="docker",
        config="configs/badmet/default.json",
        runner="python -m Tools.badmet.run",
        description="BADMET: adaptive multi-relation black-hole mass from the DRW timescale, X-ray luminosity and normalized excess variance",
        caveat="Requires at least one calibrated mass indicator; the NXV relation assumes 10 s X-ray sampling and an XMM-like excess-variance calibration. Mass, not a QPO detection.",
    ),
    Tool(
        name="spectral_fit",
        family="spectral_fit", wave=("X-ray", "gamma-ray", "multi"),
        sampling=("events",), object_classes=("agn", "bh_lmxb", "ns_lmxb", "ulx", "any"),
        uncertainty="Poisson likelihood covariance; phase-curve weighted least squares",
        significance="phase-curve chi-square against a constant",
        parallel="none", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository)",
        source_url="local forward-folding implementation (OGIP RMF/ARF; Cash 1979)",
        pip=None, status="reference",
        config="configs/spectral_fit/default.json",
        runner="python -m Tools.spectral_fit.run",
        description="RMF/ARF-aware forward-folded fit of QPO phase-resolved PHA spectra; recovers soft/hard rms and phase lag",
        caveat="Needs phase-resolved PHA spectra from spectral_timing and a real RMF/ARF for science; the synthetic path uses an ideal diagonal response.",
    ),
    Tool(
        name="xspec_fit",
        family="spectral_fit", wave=("X-ray",),
        sampling=("events", "both"),
        object_classes=("agn", "bh_lmxb", "ns_lmxb", "hmxb", "ulx", "any"),
        uncertainty="XSPEC covariance 1-sigma errors plus 90% confidence intervals (error 2.706)",
        significance="Fit statistic only: the statistic is chosen from the PHA (chi + STAT_ERR for POISSERR=False/fractional data, cstat for Poisson counts); no detection claim",
        parallel="none", intra_object_parallel=False,
        licence="HEASoft/XSPEC (NASA/GSFC; freely redistributable binaries)",
        source_url="https://heasarc.gsfc.nasa.gov/docs/xspec/",
        pip=None, status="docker",
        config="configs/xspec_fit/default.json",
        runner="python -m Tools.xspec_fit.run",
        description="XSPEC 13.0.1 / PyXspec 2.2.0 spectral fit of a PHA spectrum and its RMF/ARF in the official HEASoft 6.37.1 container: energy filter, model, auto-selected fit statistic, 1-sigma and 90% parameter errors, null-hypothesis probability and model fluxes",
        caveat="Runs on the official heasoft:v6.37.1 image (7.81 GB measured, built on demand, never in push CI). No model data are bundled: powerlaw and tbabs are analytic, other models need Tools/heasoft/fetch_model_data.sh.",
    ),
    Tool(
        name="archival_timing",
        family="archival_timing", wave=("X-ray", "gamma-ray", "multi"),
        sampling=("events", "both"), object_classes=("ns_lmxb", "bh_lmxb", "hmxb", "agn", "any"),
        uncertainty="multi-Lorentzian MLE covariance and Delta-BIC",
        significance="Delta-BIC against a Poisson/Gamma PDS null",
        parallel="threads", intra_object_parallel=False,
        licence="BSD-3-Clause (this repository); Stingray MIT",
        source_url="local multi-Lorentzian implementation + Stingray PDS",
        pip="stingray", status="docker",
        config="configs/archival_timing/default.json",
        runner="python -m Tools.archival_timing.run",
        description="Archival event-list kHz-QPO explorer: RXTE PCA, XMM EPIC and NICER events, PDS, dynamic track, energy-resolved rms/lag, bursts",
        caveat="Needs a high-time-resolution event list; barycentric correction covers the Earth/Sun term, not the spacecraft orbit. PHA energy bands are instrument-specific.",
    ),
    Tool(
        name="pylcsim",
        family="simulation", wave=("X-ray", "multi"), sampling=("regular", "events"), object_classes=("bh_lmxb", "ns_lmxb", "agn", "any"),
        uncertainty="N/A (simulation)",
        significance="N/A",
        parallel="none", intra_object_parallel=False,
        licence="MIT",
        source_url="https://github.com/pabell/pylcsim",
        pip="pylcsim", status="local",
        config="configs/pylcsim/default.json",
        runner="python -m Tools.pylcsim.run",
        description="Simulate X-ray light curves from PSD models (power law + Lorentzian QPOs) for injection/recovery",
        caveat="Simulation engine, never a detector in the comparison table.",
    ),
)


BY_NAME = {t.name: t for t in TOOLS}
FAMILIES = tuple(sorted({t.family for t in TOOLS}))
WAVES = ("radio", "submm", "IR", "optical", "UV", "X-ray", "gamma-ray", "multi")

NON_DETECTOR_FAMILIES = ("simulation", "phase", "multiband", "spectral_timing", "spectral_fit", "mass", "archival_timing")
DETECTORS = tuple(t for t in TOOLS if t.status != "external" and t.family not in NON_DETECTOR_FAMILIES)
SIMULATORS = tuple(t for t in TOOLS if t.family == "simulation")


def get(name: str) -> Tool:
    try:
        return BY_NAME[name]
    except KeyError:
        raise KeyError(f"unknown tool {name!r}; known: {', '.join(sorted(BY_NAME))}") from None


def for_band(band: str) -> list[Tool]:
    band = band.strip()
    return [t for t in DETECTORS if band in t.wave or "multi" in t.wave]


def for_sampling(regular: bool) -> list[Tool]:
    wanted = "regular" if regular else "uneven"
    return [t for t in DETECTORS if wanted in t.sampling or "both" in t.sampling]
