# spectral_fit

RMF/ARF-aware, forward-folded fitting of the QPO phase-resolved PHA spectra
written by `spectral_timing`.  This is the response-aware replacement for the
unavailable XSPEC `powspec` path: no HEASoft installation is required.

## Method

For every phase bin:

1. read the PHA counts and the OGIP RMF/ARF;
2. fold a broken power law (plus optional Gaussian line) through the response
   `R(c,e) * ARF(e) * dE`;
3. maximise the Poisson (Cash) likelihood with L-BFGS-B;
4. propagate parameter errors from the numerical Hessian.

The soft-band and hard-band fluxes are then fitted with a fundamental
(`A cos 2πφ + B sin 2πφ`); the amplitude/mean gives the phase-resolved rms and
the phase difference gives the hard-minus-soft lag.

## Validation

`SYNTH_PHASE_X-ray` injects 30% soft rms, 10% hard rms and a 0.1-cycle hard
lag.  The fit recovers:

| quantity | injected | recovered |
|---|---:|---:|
| soft rms | 0.30 | 0.318 |
| hard rms | 0.10 | 0.099 |
| lag | 0.10 cycle | 0.084 cycle |

The reader was also checked against a real Swift XRT RMF (1024 channels × 2400
energy bins) and reproduced its response structure, so the OGIP parsing is not
only tested against the synthetic diagonal response.  That 9.5 MB calibration
file is not redistributed here.

## Run

```bash
make spectral-fit
# or
python pipeline/run_spectral_fit.py --source SYNTH_PHASE_X-ray --force
```

For real data put the mission RMF/ARF in the config:

```json
{"phase_spectra_dir": "outputs/spectral_timing/MY_SOURCE/phase_spectra",
 "rmf": "inputs/responses/pn.rmf", "arf": "inputs/responses/pn.arf"}
```

## Caveat

The synthetic path uses an ideal diagonal response; it validates the machinery,
not the instrument.  A science result needs the real RMF/ARF and a physically
motivated continuum model.
