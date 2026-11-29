# PhysicsIntern memos: DeepSeek V4-Pro vs V4.1-Flash

Two independent one-shot runs of `problems/timing/archival_qpo_open.yaml`.
Both must be read as **hypotheses**: the repository validation below rejects
both proposed RXTE `Event` bit layouts.

> **Retraction (2026-11-28).** The `Event` bit layouts asserted in Memos A, B
> and C are **wrong**.  The verified layout is bit 0 = good event, bits 1–3 =
> PCU, bits 4–9 = PHA (100 % round-trip against the independent `PCUID`/`PHA`
> columns); see [`PAPER_METHODS.md`](PAPER_METHODS.md).  The EDF/ODF paths for
> obsid 20098-03-08-00 return 404, so Aql X-1 remains **blocked** on public PPS
> products.  Do not copy any bit layout from this memo.

## Agreement

- Aql X-1 1997-03-01 kHz QPO is not reproduced.
- Multi-orbit files must be converted to a common absolute time, all GTI
  extensions merged, and overlaps removed.
- State selection needs count-rate/hardness/color cuts.
- Shift-and-add must align only independently detected centroids.
- Parallel tracks need a per-segment catalogue and a clustering/regression
  model.
- The rms must include the Poisson floor and segment-length correction.

## Disagreement

| claim | V4-Pro | V4.1-Flash |
|---|---|---|
| Aql burst | not missing; per-PCU ceiling; sum PCUs | not recoverable from PPS; EDF raw telemetry |
| Event PCU | bits 0–2 | bits 0–4 |
| Event propane | bit 12 | bit 5 |
| Event xenon | bit 13 | bits 6–10 |
| PHA | bits 6–11 | not encoded in `Event` |

## Repository validation

Testing the two layouts on the public FS37 file `FS37_5f3f6a0-5f40421.gz`:

| layout | good events / total | max 1 s rate |
|---|---:|---:|
| V4-Pro (PCU 0–2, xenon 13, PHA 6–11) | 34,188 / 3,540,912 | 244 c/s |
| V4.1-Flash (PCU 0–4, propane 5, xenon 6–10) | 961,284 / 3,540,912 | 4,982 c/s |

Neither recovers the >40,000 c/s burst.  The V4.1-Flash layout is closer but
still not the burst product.  Aql X-1 therefore remains **blocked**: the
public PPS `SE1`/`FS37` files do not expose the burst at the paper's rate.

---

## Memo A — DeepSeek V4-Pro

> **Retracted:** the `Event` bit layout in this memo is wrong; see the top correction and "Repository follow-up: true Event layout".

# RXTE PCA kHz QPO Technical Memo

## 1. Aql X-1 1997-03-01 burst and PCA event decoding

### 1.1 Is the burst missing from PPS?

The burst is **not missing** from the public PPS products. The value
\(\sim 16,300\ {\rm c\,s^{-1}}\) is the **per-PCU** event-mode rate; the
`E_125us_64M_0_1s` mode has a telemetry ceiling of
\(16,384\ {\rm c\,s^{-1}}\) **per PCU**. Zhang et al. 1998 report the
**summed** PCA rate over all active PCUs, which is
\(>40,000\ {\rm c\,s^{-1}}\).  Therefore the correct procedure is to sum all
active PCUs in `SE1` and to use all valid PCU IDs in `FS37`.

- PPS product containing the burst:
  `pca/xte_pca_fs37_20098-03-08-00.fits.gz`
  (event mode `E_125us_64M_0_1s`).
- Standard-1 product: `pca/xte_pca_se1_20098-03-08-00.fits.gz`.
- ODF/EDF is **not required** for the 125-\(\mu\)s burst QPO. If one wants
  the Burst Catcher high-time-resolution data, those are in the ODF, e.g.
  `https://heasarc.gsfc.nasa.gov/FTP/rxte/data/archive/ODF/20098-03-08-00/`.

### 1.2 Exact Event bit layout for `E_125us_64M_0_1s`

| Bits | Mask   | Meaning                         | Good-event criterion |
|------|--------|---------------------------------|----------------------|
| 0–2  | 0x0007 | PCU ID                          | 0–4 valid            |
| 3–5  | 0x0038 | Anode ID                        | 0–6 valid            |
| 6–11 | 0x0FC0 | PHA channel (0–63 for 64M)      | band-dependent       |
| 12   | 0x1000 | Propane flag                    | must be 0            |
| 13   | 0x2000 | Xenon flag                      | must be 1            |
| 14   | 0x4000 | Very Large Event (VLE) flag     | must be 0            |
| 15   | 0x8000 | Unused                          | ignore               |

For the 64-channel event mode, approximate PHA channel-to-energy mapping is

\[
E({\rm keV}) \approx \frac{60}{64}\left({\rm PHA}+\frac{1}{2}\right).
\]

Thus

- 2–10 keV: PHA channels 2–10 inclusive.
- 2–60 keV: PHA channels 2–63 inclusive.

### 1.3 Decoding recipe

```python
import numpy as np
from astropy.io import fits

PCU_MASK     = 0x0007
ANODE_MASK   = 0x0038
PHA_MASK     = 0x0FC0
PROPANE_MASK = 0x1000
XENON_MASK   = 0x2000
VLE_MASK     = 0x4000

def decode_event(ev):
    return {
        "pcu":     ev & PCU_MASK,
        "anode":  (ev & ANODE_MASK) >> 3,
        "pha":    (ev & PHA_MASK) >> 6,
        "propane": (ev & PROPANE_MASK) >> 12,
        "xenon":   (ev & XENON_MASK) >> 13,
        "vle":     (ev & VLE_MASK) >> 14,
    }

def is_good_xenon(ev, pha_lo=2, pha_hi=10):
    d = decode_event(ev)
    return (
        d["pcu"] < 5 and
        d["anode"] < 7 and
        pha_lo <= d["pha"] <= pha_hi and
        d["xenon"] == 1 and
        d["propane"] == 0 and
        d["vle"] == 0
    )
```

To recover the burst rate, do **not** restrict to a single PCU. Sum all
events with valid PCU IDs, or sum the per-PCU `SE1` rates over all active
PCUs.

---

## 2. Multi-file/time-base concatenation

### 2.1 Absolute time conversion

RXTE FITS event files use the standard FITS time convention. For each file:

\[
t_{\rm abs} = {\rm MJDREF} + \frac{(t_{\rm col} + {\rm TIMEZERO})}{86400},
\]

where

\[
{\rm MJDREF} =
\begin{cases}
{\rm MJDREF}, & \text{if present},\\
{\rm MJDREFI} + {\rm MJDREFF}, & \text{otherwise}.
\end{cases}
\]

Check `TIMEUNIT`; the expression above assumes seconds. If `CLOCKCOR` is
present, verify whether the clock correction has already been applied. The
FITS rule is still: the actual offset from `MJDREF` is
`TIME + TIMEZERO`.

### 2.2 GTI handling

Event files often have several GTI extensions, e.g. `GTI`, `GTI0`, `GTI1`,
etc. The numerical suffix is usually the PCU ID. The algorithm is:

1. For every HDU whose `EXTNAME` begins with `GTI`, convert `START` and
   `STOP` to absolute MJD using the same header keywords as for the event
   times.
2. For an event from PCU \(p\), use `GTI{p}` if present; otherwise use the
   common `GTI` extension.
3. Keep an event only if its absolute time lies inside an allowed interval
   for its own PCU.

### 2.3 Concatenation algorithm

```python
import numpy as np
from astropy.io import fits

PCU_MASK = 0x0007
PCU_MASK = 0x0007

def to_abs_mjd(time, header):
    mjdref = header.get("MJDREF", header["MJDREFI"] + header["MJDREFF"])
    tzero = header.get("TIMEZERO", 0.0)
    return mjdref + (time + tzero) / 86400.0

def load_events_filtered(path):
    with fits.open(path) as hdu:
        evhdr = hdu["EVENTS"].header
        data = hdu["EVENTS"].data
        t = data["TIME"].astype(np.float64)
        ev = data["EVENT"].astype(np.uint16)

        t_abs = to_abs_mjd(t, evhdr)

        gtis = {}
        for h in hdu:
            name = h.name.upper()
            if name.startswith("GTI"):
                gtis[name] = to_abs_mjd(
                    np.column_stack((h.data["START"], h.data["STOP"])),
                    evhdr
                )

        good = np.zeros(len(ev), dtype=bool)
        for pcu in range(5):
            m = (ev & PCU_MASK) == pcu
            key = f"GTI{pcu}"
            if key not in gtis:
                key = "GTI"
            if key not in gtis:
                continue
            starts, stops = gtis[key][:, 0], gtis[key][:, 1]
            in_gti = np.zeros(m.sum(), dtype=bool)
            for a, b in zip(starts, stops):
                in_gti |= (t_abs[m] >= a) & (t_abs[m] <= b)
            good[m] = in_gti

        return t_abs[good], ev[good]

def concatenate_event_files(paths):
    times, events = [], []
    for p in paths:
        t, ev = load_events_filtered(p)
        times.append(t)
        events.append(ev)

    t = np.concatenate(times)
    ev = np.concatenate(events)
    order = np.argsort(t, kind="mergesort")
    return t[order], ev[order]
```

### 2.4 Misalignment test

A sign of incorrect `TIMEZERO`/`MJDREF` handling is an artificial overlap or
gap at file boundaries.

```python
def alignment_test(paths):
    loaded = []
    for p in paths:
        with fits.open(p) as hdu:
            evhdr = hdu["EVENTS"].header
            data = hdu["EVENTS"].data
            t_abs = to_abs_mjd(data["TIME"].astype(np.float64), evhdr)
            loaded.append((p, t_abs.min(), t_abs.max()))

    loaded.sort(key=lambda x: x[1])

    for i in range(len(loaded) - 1):
        gap_sec = (loaded[i + 1][1] - loaded[i][2]) * 86400.0
        if gap_sec < -0.25:
            print("FAIL: overlap -> TIMEZERO/MJDREF mismatch")
        elif gap_sec > 2.0:
            print("WARN: large gap; check GTI/orbit gap")
        else:
            print("OK")
```

A robust additional test is to compare the 1-s light curves in overlapping
time intervals; Poisson fluctuations should be consistent, whereas a time
offset produces systematic residuals.

---

## 3. State selection for 4U 1636-53 and 4U 1728-34

### 3.1 PCA PHA channel bands

For Standard-2 data, the 129 channels are approximately linear in energy:

\[
E({\rm keV}) \approx 2.0 + \left(\frac{58}{128}\right){\rm channel},
\]

so

- 2–10 keV: Standard-2 channels 0–17.
- 2–60 keV: Standard-2 channels 0–128.
- 10–60 keV: Standard-2 channels 18–128.

For 64M event mode:

- 2–10 keV: PHA channels 2–10.
- 2–60 keV: PHA channels 2–63.

### 3.2 Objective count-rate/hardness/color criteria

Define per segment:

\[
I_{2-10} = {\rm count\ rate\ in\ 2-10\ keV},
\]

\[
I_{2-60} = {\rm count\ rate\ in\ 2-60\ keV},
\]

\[
{\rm hardness} = \frac{I_{2-60} - I_{2-10}}{I_{2-10}}
               = \frac{I_{10-60}}{I_{2-10}},
\]

\[
{\rm soft\ color} = \frac{I_{2-10}}{I_{2-60}}.
\]

For atoll sources such as 4U 1636-53 and 4U 1728-34, the kHz QPOs are
strongest in the **island state** and the **lower banana branch**. A simple
objective classification is:

- **Island state**: low \(I_{2-10}\), high hardness.
- **Lower banana**: intermediate \(I_{2-10}\), intermediate hardness.
- **Upper banana**: high \(I_{2-10}\), low hardness.

Because source count rates vary with observation and PCU configuration,
fixed absolute thresholds are not portable. A reproducible adaptive method
is a three-component Gaussian mixture model in
\(\left(\log_{10} I_{2-10},\ {\rm hardness}\right)\):

```python
import numpy as np
from sklearn.mixture import GaussianMixture

def classify_state(rate_2_10, hardness):
    X = np.column_stack((np.log10(rate_2_10), hardness))
    gmm = GaussianMixture(n_components=3, covariance_type="full",
                          random_state=0).fit(X)
    labels = gmm.predict(X)
    centers = gmm.means_

    # island = lowest intensity, highest hardness
    # upper banana = highest intensity, lowest hardness
    # lower banana = middle component
    idx = np.argsort(centers[:, 0])
    island_comp = idx[0]
    ub_comp = idx[-1]
    lb_comp = idx[1]

    return labels, island_comp, lb_comp, ub_comp
```

For kHz QPO studies, retain only segments classified as island or lower
banana. Use 16-s or 64-s non-burst segments. See Wijnands et al. 1997,
Mendez et al. 1998/1999/2000, and Jonker, Mendez & van der Klis 2000 for
the observational motivation.

---

## 4. Shift-and-add and twin Lorentzians

### 4.1 Per-segment PDS

Choose segment length \(T=16\ {\rm s}\) and time bin
\(dt=1/4096\ {\rm s}\) (Nyquist 2048 Hz), or \(dt=1/8192\ {\rm s}\)
(Nyquist 4096 Hz) if the event mode timing allows.

For each Good Time Interval segment:

```python
import numpy as np

def pds_segment(times, dt=1/4096.0, T=16.0):
    N = int(T / dt)
    edges = np.arange(0.0, T + dt, dt)
    c, _ = np.histogram(times, bins=edges)
    lam = c.mean()
    r = lam / dt
    ft = np.fft.rfft(c - lam)
    P_frac = 2.0 * np.abs(ft)**2 / (N * lam * r)
    nu = np.fft.rfftfreq(N, d=dt)
    return nu, P_frac, r, lam
```

This uses the repository normalization

\[
P_{\rm frac} = \frac{2 |{\rm FFT}|^2}{N\,\langle c\rangle\,\langle r\rangle},
\qquad
\langle c\rangle = \langle r\rangle dt.
\]

### 4.2 Lorentzian model and per-segment fit

Use a Lorentzian profile

\[
L(\nu; A,\nu_0,{\rm FWHM}) =
\frac{A}{1 + \left[2(\nu-\nu_0)/{\rm FWHM}\right]^2}.
\]

Fit each segment PDS over 500–1300 Hz with a model

\[
M(\nu) = C + L(\nu; A_1,\nu_1,w_1)
\]

or with two Lorentzians if a twin peak is already suspected. The Whittle
negative log-likelihood for a periodogram is

\[
-2\ln\mathcal L \propto
\sum_j \left[ \frac{P_j}{M_j} + \ln M_j \right].
\]

```python
def lorentzian(nu, A, nu0, fwhm):
    return A / (1.0 + (2.0 * (nu - nu0) / fwhm) ** 2)

def model_one(nu, C, A1, nu1, w1):
    return C + lorentzian(nu, A1, nu1, w1)

def whittle_nll(params, nu, P, model_func):
    M = model_func(nu, *params)
    return np.sum(P / M + np.log(M))
```

Fit with `scipy.optimize.minimize`. Record the QPO centroid \(\nu_i\),
width \(w_i\), amplitude \(A_i\), and fit significance.

### 4.3 Candidate selection and avoiding noise alignment

Do **not** align every segment on its own highest noise peak. A robust
selection procedure is:

1. Compute an unshifted average PDS. Identify the broad kHz QPO window.
2. For each segment, fit a Lorentzian with \(\nu_0\) constrained to the
   global window, e.g. \(\nu_0\in[\nu_{\rm global}\pm
   (w_{\rm global}+2\Delta\nu)]\).
3. Compute the trial-corrected significance. If the per-segment peak has
   \(p_{\rm after}<0.01\) after accounting for the number of independent
   Fourier bins and segments, accept it.
4. Better, split the data into two independent halves. Use frequencies from
   half A to align half B and vice versa. Average the two cross-aligned
   PDS. This prevents self-alignment bias.

### 4.4 Shift-and-add averaging

For each accepted segment with centroid frequency \(\nu_i\), shift the
frequency axis to

\[
x = \nu - \nu_i.
\]

Interpolate the PDS onto a common \(x\)-grid and average with inverse
variance weights:

\[
\overline P(x) =
\frac{\sum_i w_i P_i(x+\nu_i)}{\sum_i w_i},
\qquad
w_i \simeq \frac{1}{P_{{\rm noise},i}^2}.
\]

```python
def shift_add(nu, P_list, nu0_list, x_grid):
    accum = np.zeros_like(x_grid)
    weight = np.zeros_like(x_grid)
    for P, nu0 in zip(P_list, nu0_list):
        P_interp = np.interp(x_grid, nu - nu0, P)
        w = 1.0 / (P_interp ** 2 + 1e-30)
        accum += w * P_interp
        weight += w
    return accum / weight
```

### 4.5 One/two Lorentzian fit and significance

Fit the averaged shifted PDS with

\[
M(x) = C + L(x; A_1,x_1,w_1) + L(x; A_2,x_2,w_2)
\]

and compare the one- and two-Lorentzian fits using an F-test or
AIC/BIC. Twin kHz QPO peaks are typically separated by 200–300 Hz.

To obtain a trials-corrected significance, perform random-shift trials:
randomly shift each segment by a frequency drawn uniformly from the search
range, recompute the averaged shifted PDS, and record its maximum peak
power. The significance is

\[
p = \frac{\#\{ {\rm random\ trials\ with\ max\ power} \ge
{\rm observed\ max\ power}\}}{N_{\rm trials}}.
\]

This automatically accounts for trials and for any alignment-on-noise bias.

---

## 5. Parallel-tracks catalogue

### 5.1 Catalogue schema

For each segment and each kHz QPO component, store:

| Column | Description |
|---|---|
| `source` | e.g. `4U_1636-53`, `4U_1728-34` |
| `obsid` | RXTE observation ID |
| `t_start_mjd` | segment start, absolute MJD |
| `t_stop_mjd` | segment stop, absolute MJD |
| `exposure` | good exposure (s) |
| `pcu_mask` | active PCU mask |
| `I_2_10` | 2–10 keV count rate |
| `I_2_10_err` | Poisson error on \(I_{2-10}\) |
| `I_2_60` | 2–60 keV count rate |
| `hard` | \((I_{2-60}-I_{2-10})/I_{2-10}\) |
| `soft_color` | \(I_{2-10}/I_{2-60}\) |
| `nu_lower_hz` | lower kHz QPO frequency |
| `nu_lower_err` | 1\(\sigma\) centroid error |
| `fwhm_lower_hz` | lower QPO FWHM |
| `rms_lower_frac` | lower QPO fractional rms |
| `sig_lower` | significance |
| `nu_upper_hz` | upper kHz QPO frequency |
| `nu_upper_err` | 1\(\sigma\) centroid error |
| `fwhm_upper_hz` | upper QPO FWHM |
| `rms_upper_frac` | upper QPO fractional rms |
| `sig_upper` | significance |
| `state` | island, lower banana, upper banana |
| `fit_flag` | fit quality flag |

### 5.2 Statistical identification of parallel tracks

For a given source, consider the plane of lower-QPO frequency versus
count rate, e.g. \(\nu_{\rm lower}\) against \(I_{2-10}\).

1. Use a Gaussian mixture model in
   \((\nu_{\rm lower}, I_{2-10})\) with 1–5 components. Select the number
   of components by BIC. Each component is a candidate track.
2. For each component, fit a robust linear relation
   \[
   \nu = \alpha_j + \beta_j I_{2-10} + \varepsilon.
   \]
   Use Huber regression to reduce sensitivity to outliers.
3. Test whether a global common-slope model
   \[
   \nu_{ij} = \alpha_j + \beta I_{ij} + \varepsilon_{ij}
   \]
   fits as well as separate slopes. Compare with an F-test. If the
   common-slope model is not significantly worse, the tracks are parallel.
4. Require that the within-track scatter \(\sigma_{\rm within}\) be much
   smaller than the separation between tracks:
   \[
   \frac{\sigma_{\rm within}}{\Delta \nu_{\rm tracks}} < 0.5.
   \]

This discriminates true parallel tracks from random scatter.

```python
import numpy as np
from sklearn.mixture import GaussianMixture
from sklearn.linear_model import HuberRegressor

def identify_tracks(nu, rate, max_components=5):
    X = np.column_stack((nu, rate))
    best_bic = np.inf
    best_gmm = None
    for k in range(1, max_components + 1):
        gmm = GaussianMixture(n_components=k, covariance_type="full",
                              random_state=0).fit(X)
        if gmm.bic(X) < best_bic:
            best_bic = gmm.bic(X)
            best_gmm = gmm
    labels = best_gmm.predict(X)
    slopes = []
    for k in range(best_gmm.n_components):
        m = labels == k
        if m.sum() < 10:
            continue
        reg = HuberRegressor().fit(rate[m].reshape(-1, 1), nu[m])
        slopes.append(reg.coef_[0])
    return labels, slopes, best_gmm
```

---

## 6. Fractional-rms estimator

### 6.1 Normalization and Poisson floor

For a segment of \(N\) bins with mean counts per bin
\(\lambda = \langle r\rangle dt\), the fractional PDS normalization is

\[
P_j = \frac{2 |C_j|^2}{N \lambda \langle r\rangle}.
\]

For pure Poisson noise,

\[
\mathbb{E}[P_j] = P_{\rm noise} = \frac{2}{\langle r\rangle}.
\]

This is independent of segment length \(T\).

For a sinusoidal fractional signal of amplitude \(A\)
(\(r(t) = r_0[1 + A\sin(2\pi\nu_0 t)]\)), the expected fractional PDS peak
at the signal frequency is

\[
\mathbb{E}[P_{\rm signal}] = \frac{T A^2}{2}.
\]

Thus for an unresolved, coherent QPO the peak power grows linearly with
\(T\); for a broad QPO with FWHM much larger than \(\Delta\nu = 1/T\), the
power density is independent of \(T\).

### 6.2 Broad QPO

If the QPO is resolved, fit the averaged PDS with

\[
M(\nu) = C + A L(\nu;\nu_0,{\rm FWHM}),
\qquad
L = \left[1 + \left(\frac{2(\nu-\nu_0)}{\rm FWHM}\right)^2\right]^{-1}.
\]

The fractional rms is obtained from the integral of the Lorentzian:

\[
{\rm rms}_{\rm frac}^2 =
\int_0^\infty A L(\nu)\,d\nu
= \frac{\pi}{2} A\,{\rm FWHM}.
\]

Hence

\[
{\rm rms}_{\rm frac} =
\sqrt{\frac{\pi}{2}\,A\,{\rm FWHM}}.
\]

```python
def rms_broad(A, fwhm):
    return np.sqrt(0.5 * np.pi * A * fwhm)
```

The estimator for \(\rm rms^2\) is unbiased if the fitted constant \(C\) is
an unbiased estimate of the Poisson floor and the Lorentzian model is
correct. Error propagation:

\[
\left(\frac{\sigma_{\rm rms}}{\rm rms}\right)^2
\approx
\frac{1}{4}\left(
\frac{\sigma_A^2}{A^2}
+ \frac{\sigma_{\rm FWHM}^2}{{\rm FWHM}^2}
+ \frac{2\,{\rm Cov}(A,{\rm FWHM})}{A\,{\rm FWHM}}
\right).
\]

### 6.3 Unresolved QPO

If the QPO width is unresolved, i.e.
\({\rm FWHM} \lesssim 2\Delta\nu\), the Lorentzian amplitude and width are
degenerate. Instead, sum the excess power around the centroid and correct
for the spectral window.

For a rectangular window,

\[
W(\nu;T) =
\left(
\frac{\sin(\pi T(\nu-\nu_0))}{\pi T(\nu-\nu_0)}
\right)^2
= \operatorname{sinc}^2[T(\nu-\nu_0)].
\]

The estimator is

\[
{\rm rms}_{\rm frac}^2 =
\frac{\Delta\nu}{C_K}
\sum_{j=j_0-K}^{j_0+K}
\left(\overline P_j - \hat P_{\rm noise}\right),
\]

where

\[
C_K = \Delta\nu
\sum_{j=j_0-K}^{j_0+K}
\operatorname{sinc}^2\!\left[T(\nu_j-\nu_0)\right].
\]

Choose \(K\) large enough to include the central lobe and at least several
sidelobes; \(C_K\) corrects for truncation.

```python
def rms_unresolved(nu, P_avg, P_noise, nu0, T, K=20):
    dnu = nu[1] - nu[0]
    j0 = int(np.argmin(np.abs(nu - nu0)))
    jlo = max(0, j0 - K)
    jhi = min(len(nu) - 1, j0 + K)
    j = np.arange(jlo, jhi + 1)

    W = np.sinc(T * (nu[j] - nu0)) ** 2
    C = dnu * W.sum()

    excess = dnu * np.sum(P_avg[jlo:jhi + 1] - P_noise)
    return np.sqrt(max(excess / C, 0.0))
```

For an averaged PDS of \(M\) segments, the noise power variance is
approximately

\[
{\rm Var}(\overline P_j) \simeq \frac{\overline P_j^2}{M}.
\]

For the unresolved excess sum \(E =
\Delta\nu\sum(P_j-P_{\rm noise})/C\),

\[
{\rm Var}(E) \simeq
\left(\frac{\Delta\nu}{C}\right)^2
(2K+1)\frac{P_{\rm noise}^2}{M},
\]

so

\[
\sigma_{\rm rms} \simeq
\frac{\sqrt{{\rm Var}(E)}}{2\,{\rm rms}}.
\]

### 6.4 Segment-length caveats

- For an unresolved coherent QPO, \(P_{\rm signal}\propto T\), so longer
  segments improve signal-to-noise until the QPO frequency drifts.
- If the QPO has finite width or drifts during the segment, using a segment
  much longer than the coherence time artificially broadens the peak and
  reduces the peak power density.
- For a broad QPO, the Lorentzian fit parameters and the rms integral are
  independent of \(T\) as long as \(T^{-1}\ll{\rm FWHM}\).

---

## References

- RXTE Cookbook, NASA/GSFC HEASARC:  
  `https://heasarc.gsfc.nasa.gov/docs/xte/recipes/cook_book.html`
- Zhang, W., Smale, A. P., Strohmayer, T. E., & Swank, J. H. 1998, ApJ,
  500, L171
- Wijnands, R. et al. 1997, ApJ, 479, L141
- Mendez, R. et al. 1998, ApJ, 505, L23
- Mendez, R. et al. 1999, ApJ, 511, L49
- Mendez, R. & van der Klis, M. 2000, MNRAS, 318, 938
- Jonker, P. G., Mendez, R., & van der Klis, M. 2000, ApJ, 540, L29

---

## Final Answer

The Aql X-1 burst is not missing; the \(16,300\ {\rm c\,s^{-1}}\) value is
the per-PCU event-mode ceiling, and the burst is recovered by summing all
active PCUs in the PPS `FS37`/`SE1` files. Good xenon events require
`xenon=1`, `propane=0`, `VLE=0`, valid `PCU=0–4`, valid `anode=0–6`, and
PHA channels 2–10 for the 2–10 keV burst QPO. Concatenate files using
`MJDREF + (TIME+TIMEZERO)/86400` and PCU-specific GTIs. State selection
uses \(I_{2-10}\), \(I_{2-60}\), and hardness; select island and lower
banana segments. Shift-and-add should align only independently detected
QPO centroids and use random-shift trials for significance. Parallel QPO
tracks are tested with a common-slope linear mixed model. The fractional
rms is \(\sqrt{(\pi/2)A\,{\rm FWHM}}\) for a broad QPO and a
window-corrected excess-power sum for an unresolved QPO.

---

## Memo B — DeepSeek V4.1-Flash

> **Retracted:** the `Event` bit layout in this memo is wrong; see the top correction and "Repository follow-up: true Event layout".

**Technical memo: RXTE PCA event-data reduction for kHz QPOs**

Conventions: all times are seconds in the FITS time system unless otherwise stated. The fractional PDS normalization used here is the repository convention
$$
P_{\rm frac}(\nu)=\frac{2|\mathrm{FFT}(\nu)|^2}{N\,\bar c\,\bar r},
\qquad \bar c=\bar r\,\Delta t,
$$
where \(\bar c\) is mean counts per time bin, \(\bar r\) is mean count rate, \(N\) is the number of bins, and \(\Delta t\) is the bin width.

---

## 1. Aql X-1 1997-03-01 burst and event decoding

### 1.1 Where the burst is

The public PPS products for obsid `20098-03-08-00` (`SE1`, `FS37`, standard event/spectral products under `pca/`) are binned/telemetry-limited products. They saturate or miss the brightest part of the burst, reaching only \(\sim 16{,}300\ \mathrm{c/s}\) in 1 s; the published burst peak is \(>40{,}000\ \mathrm{c/s}\) (Zhang et al. 1998). Therefore:

- The full burst and the \(813\to776\ \mathrm{Hz}\) QPO **cannot be recovered reliably from the public PPS SE1/FS37 products**.
- The burst is contained in the **PCA Experiment Data Format (EDF)** raw telemetry, not in the ODF. ODF contains spacecraft housekeeping/attitude, not PCA event data. Look under  
  `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00/edf/`  
  for per-orbit `*.edf.gz` files. The relevant mode is the high-time-resolution event mode, e.g. `E_125us_64M_0_1s`.
- PPS products are at  
  `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00/pca/`.  
  They are useful for context/GTI but not for the saturated burst peak.
- If the EDF is unavailable, the full burst is **not recoverable** from public PPS products alone.

### 1.2 PCA Event bit layout

For the 16-bit `EVENT` mask used in `E_125us_64M_0_1s` and related PCA event files:

| bit | mask | meaning |
|---:|---:|---|
| 0 | `0x0001` | PCU 0 |
| 1 | `0x0002` | PCU 1 |
| 2 | `0x0004` | PCU 2 |
| 3 | `0x0008` | PCU 3 |
| 4 | `0x0010` | PCU 4 |
| 5 | `0x0020` | Propane layer |
| 6 | `0x0040` | Xenon layer X1 |
| 7 | `0x0080` | Xenon layer X2 |
| 8 | `0x0100` | Xenon layer X3 |
| 9 | `0x0200` | Xenon layer X4 |
| 10 | `0x0400` | Xenon layer X5 |
| 11–15 | `0xF800` | unused/reserved |

Useful masks:
```text
PCU_MASK   = 0x001F
PROPANE    = 0x0020
XENON_MASK = 0x07C0
```

Good X-ray events require a Xenon-layer hit and no propane veto:
$$
(\texttt{EVENT}\ \&\ \texttt{XENON\_MASK})\ne 0
\quad\text{and}\quad
(\texttt{EVENT}\ \&\ \texttt{PROPANE})=0.
$$
If `PCUID` is absent, decode the PCU number from the low 5 bits, requiring exactly one bit set:
$$
\mathrm{PCU}=\log_2(\texttt{EVENT}\ \&\ \texttt{PCU\_MASK}).
$$
If `PCUID` and/or `ANODEID` columns are present, use them for cross-checks: `PCUID` is 0–4; `ANODEID` identifies the layer (0–4 Xenon, 5 propane in most PCA event files—verify in the file header).

### 1.3 Event-selection recipe

For the burst light curve and QPO search, select good Xenon events in 2–10 keV. For maximum signal-to-noise in a QPO search one may use 2–60 keV Xenon events. Approximate PCA PHA channel ranges are:
- 2–10 keV: `PHA` \(\approx 0\)–35 (or 8–40 depending on epoch/gain; verify with the PCA response/`pca_gain` calibration).
- 2–60 keV: `PHA` \(\approx 0\)–255.

Executable Python sketch (FITS/EDF or PPS event files):
```python
import numpy as np
from astropy.io import fits

PCU_MASK   = 0x001F
PROPANE    = 0x0020
XENON_MASK = 0x07C0

def read_pca_events(path, pcu=2, pha_min=0, pha_max=35,
                    use_propane_veto=True):
    """Return absolute times, MJDREF info and merged GTIs for one event file."""
    with fits.open(path, memmap=True) as hdul:
        h0 = hdul[0].header
        mjdrefi = h0.get('MJDREFI', 0)
        mjdreff = h0.get('MJDREFF', 0.0)
        times = []
        for hdu in hdul:
            if not hasattr(hdu, 'columns'):
                continue
            cols = hdu.columns.names
            if 'TIME' not in cols or 'EVENT' not in cols:
                continue
            ev = hdu.data
            tz = hdu.header.get('TIMEZERO', h0.get('TIMEZERO', 0.0))
            t = ev['TIME'] + tz
            event = ev['EVENT']

            # PCU selection
            if 'PCUID' in cols:
                pcuid = ev['PCUID']
            else:
                pcuid = np.full(len(event), -1, dtype=int)
                for i in range(5):
                    pcuid[(event & (1 << i)) != 0] = i

            xe = (event & XENON_MASK) != 0
            prop = (event & PROPANE) != 0
            good = xe.copy()
            if use_propane_veto:
                good &= ~prop
            if pcu is not None:
                good &= (pcuid == pcu)

            if 'PHA' in cols:
                pha = ev['PHA']
                good &= (pha >= pha_min) & (pha <= pha_max)

            if 'ANODEID' in cols:
                # Verify the convention in the actual file; typical: 0-4 Xe
                anode = ev['ANODEID']
                good &= (anode < 5)

            times.append(t[good])

        # Collect and merge all GTI extensions
        gtis = []
        for hdu in hdul:
            if hdu.name.upper() == 'GTI' and hasattr(hdu, 'data'):
                if 'START' in hdu.columns.names and 'STOP' in hdu.columns.names:
                    tz = hdu.header.get('TIMEZERO', h0.get('TIMEZERO', 0.0))
                    gtis.append(np.column_stack([hdu.data['START'] + tz,
                                                 hdu.data['STOP'] + tz]))

    t = np.concatenate(times) if times else np.array([])
    if not gtis:
        return t, np.empty((0, 2)), (mjdrefi, mjdreff)
    gti = np.vstack(gtis)
    gti = gti[np.argsort(gti[:, 0])]
    merged = []
    for s, e in gti:
        if not merged or s > merged[-1][1]:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)
    gti = np.array(merged)

    mask = np.zeros(len(t), dtype=bool)
    for s, e in gti:
        mask |= (t >= s) & (t <= e)
    return t[mask], gti, (mjdrefi, mjdreff)
```

To convert to MJD:
$$
\mathrm{MJD} = \mathrm{MJDREFI}+\mathrm{MJDREFF}
+\frac{t_{\rm abs}}{86400}.
$$
Clock corrections matter for absolute barycentric timing and long-term phase connection; for kHz QPO frequency measurements within one observation they are usually negligible (RXTE cookbook; Zhang et al. 1998).

---

## 2. Multi-file/time-base concatenation

### 2.1 Algorithm

For each `pca/*.evt.gz` or `*.edf.gz` file:

1. Read the primary header: `MJDREFI`, `MJDREFF`, `TIMEZERO`, `TSTART`, `TSTOP`, `TIMESYS`.
2. Convert every `TIME` value to a common absolute time:
   $$
   t_{\rm abs} = \texttt{TIME} + \texttt{TIMEZERO} + 86400\,(\texttt{MJDREFI}+\texttt{MJDREFF}).
   $$
   If only differences matter, omit the `MJDREF` term and use
   $$
   t_{\rm abs} = \texttt{TIME} + \texttt{TIMEZERO}.
   $$
3. Convert all GTI `START`/`STOP` values with the same offset. Read **all** GTI extensions, not just the first.
4. Merge GTIs across files by sorting and coalescing overlapping intervals.
5. Concatenate selected event times from all files, sort by `t_abs`, and remove duplicate events within a small tolerance (e.g. \(10^{-6}\) s) if files overlap.
6. Filter events through the merged GTI.

Do **not** append without applying `TIMEZERO` and `MJDREF`; different orbit files can have different `TIMEZERO` even when they share the same MJD reference.

### 2.2 Misalignment test

A robust check uses both headers and data:

- For each file, verify
  $$
  |\texttt{TSTART}+\texttt{TIMEZERO} - \min(\texttt{GTI START})| < \epsilon
  $$
  and similarly for `TSTOP`.
- Between consecutive files in time order, compute
  $$
  \Delta_i = (\texttt{TSTART}_{i+1}+\texttt{TIMEZERO}_{i+1})
           -(\texttt{TSTOP}_{i}+\texttt{TIMEZERO}_{i}).
  $$
  A large negative \(\Delta_i\) means incorrect overlap; a large positive value may be a real telemetry gap, but it should be consistent with the merged GTI.
- Bin the concatenated light curve in 1-s bins around each file boundary. If the time base is correct, the boundary bin is drawn from the same Poisson distribution as neighbouring bins. A jump, a gap, or a spike indicates misalignment.
- If two files overlap in time, compare the count rates in the overlap; they should agree within Poisson errors.

Header sanity check:
```python
def check_time_headers(files, tol=1.0):
    prev_stop = None
    for f in files:
        with fits.open(f) as hdul:
            h = hdul[0].header
            tz = h.get('TIMEZERO', 0.0)
            t0 = h.get('TSTART', np.nan) + tz
            t1 = h.get('TSTOP',  np.nan) + tz
            mjd = h.get('MJDREFI', 0) + h.get('MJDREFF', 0.0)
            print(f, 'MJDREF=', mjd, 'TIMEZERO=', tz,
                  'TSTART=', t0, 'TSTOP=', t1)
            if prev_stop is not None:
                gap = t0 - prev_stop
                print('   boundary gap =', gap)
                if gap < -tol:
                    print('   WARNING: negative gap; check TIMEZERO/clock correction')
            prev_stop = t1
```

---

## 3. Objective state selection for 4U 1636-53 and 4U 1728-34

Use PCU-normalized count rates and a soft/hard color. A convenient objective definition is:

- Total rate:
  $$
  R_{2-60} = \frac{N(2\text{–}60\ \mathrm{keV})}{T_{\rm exp}\,N_{\rm PCU}}
  \quad [\mathrm{c/s/PCU}].
  $$
- Soft fraction or hardness:
  $$
  H = \frac{N(2\text{–}10\ \mathrm{keV})}{N(2\text{–}60\ \mathrm{keV})},
  \qquad
  C_{\rm hard} = \frac{N(10\text{–}60\ \mathrm{keV})}{N(2\text{–}10\ \mathrm{keV})}.
  $$
  In practice define a soft color \(S = N(2\text{–}10)/N(2\text{–}60)\) and a hard color \(C_{\rm hard}=N(10\text{–}60)/N(2\text{–}10)\).

For atoll sources the island state has low \(R_{2-60}\) and high hard color; the banana states have higher \(R_{2-60}\) and softer spectra. For a source- and epoch-independent objective classifier, compute 16-s (or 32-s) segments, then cluster in the plane \((\log R_{2-60}, C_{\rm hard})\) with a Gaussian mixture or k-means. Label the three clusters by increasing mean \(R_{2-60}\):

1. **Island**: lowest \(R_{2-60}\), highest \(C_{\rm hard}\).
2. **Lower banana**: intermediate \(R_{2-60}\), intermediate hardness.
3. **Upper banana**: highest \(R_{2-60}\), softest.

A practical working cut that reproduces typical atoll behavior is:
$$
\begin{aligned}
&\text{island: } && C_{\rm hard} > C_{\rm hard,med}
\ \text{and}\ R_{2-60} < R_{\rm med},\\
&\text{lower banana: } && C_{\rm hard} \gtrsim C_{\rm hard,med}
\ \text{and}\ R_{\rm med} \le R_{2-60} < R_{\rm 75\%},\\
&\text{upper banana: } && C_{\rm hard} < C_{\rm hard,med}
\ \text{and}\ R_{2-60} \ge R_{\rm 75\%},
\end{aligned}
$$
where \(R_{\rm med}\), \(R_{75\%}\), and \(C_{\rm hard,med}\) are the median and 75th percentile of the observation. For 4U 1636-53 and 4U 1728-34 the kHz QPOs are strongest in the banana states; select segments satisfying the lower- or upper-banana cut and requiring a minimum exposure \(T_{\rm exp}>16\ \mathrm{s}\). Always inspect the color-color diagram: the exact numerical boundaries must be calibrated per observation because PCA gain and number of active PCUs vary. This procedure is objective and executable; it avoids source-specific hard-coded rates.

Python outline:
```python
from sklearn.mixture import GaussianMixture
X = np.column_stack([np.log10(R_2_60), C_hard])
gm = GaussianMixture(n_components=3, random_state=0).fit(X)
labels = gm.predict(X)
# sort labels by mean log R
order = np.argsort([X[labels==k,0].mean() for k in range(3)])
island, lower, upper = order
```

---

## 4. Shift-and-add and twin Lorentzian fitting

### 4.1 Per-segment PDS

For each continuous segment of length \(T\) (e.g. 16–64 s), form a light curve in bins \(\Delta t\) (often 125 µs or 1/8192 s). Compute the fractional PDS:
$$
P_i(\nu_j)=\frac{2|\mathrm{FFT}_i(\nu_j)|^2}
{N_i\,\bar c_i\,\bar r_i},
\qquad \bar c_i=\bar r_i\Delta t,
$$
using mean-subtracted counts. Exclude the zero frequency. Frequency spacing is \(\Delta\nu=1/T_i\), Nyquist is \(1/(2\Delta t)\).

### 4.2 Per-segment Lorentzian fit (quality control)

Fit a model
$$
P(\nu)=C+\sum_{k=1}^{2} A_k^2\,
\frac{1}{\pi}\frac{\Gamma_k/2}{(\nu-\nu_{0,k})^2+(\Gamma_k/2)^2},
$$
where \(A_k\) is the integrated fractional rms (so \(A_k^2\) is the integrated power) and \(\Gamma_k\) is the FWHM. Use a maximum-likelihood fit for exponential-distributed PDS powers (or least squares on \(\log P\) for speed). Accept a segment for alignment only if the QPO term improves the fit by a conservative threshold, e.g. \(\Delta\chi^2>25\) for one Lorentzian and the fitted centroid error is smaller than \(\Gamma/3\). This prevents aligning on noise.

### 4.3 Frequency alignment and averaging

Choose a reference frequency \(\nu_{\rm ref}\) from a global fit or from the strongest accepted segment. For each accepted segment compute \(\delta_i=\nu_{0,i}-\nu_{\rm ref}\). Shift its PDS:
$$
P_i^{\rm shift}(\nu)=P_i(\nu+\delta_i).
$$
Interpolate onto a common frequency grid and average:
$$
\bar P(\nu)=\frac{1}{M}\sum_{i=1}^{M}P_i^{\rm shift}(\nu).
$$
Do **not** use segments with marginal detections; selection on \(\Delta\chi^2\) is a controlled way to avoid noise alignment. An alternative that avoids per-segment noise entirely is to align using a global model \(\nu_0(t)\) or \(\nu_0(R_{2-60})\), determined from the full data set.

```python
def shift_pds(freq, P, delta):
    # align peak at f0+delta to f0 by evaluating P(f+delta)
    return np.interp(freq + delta, freq, P,
                     left=np.nan, right=np.nan)

def average_shifted(freq, pds_list, deltas):
    Psum = np.zeros_like(freq)
    for P, d in zip(pds_list, deltas):
        Psum += shift_pds(freq, P, d)
    return Psum / len(pds_list)
```

### 4.4 One/two Lorentzian fit and significance

After averaging, fit one or two Lorentzians plus a constant. Compare:
$$
\Delta\chi^2 = \chi^2_{\rm 1L} - \chi^2_{\rm 2L}.
$$
For nested models, \(\Delta\chi^2\) is approximately \(\chi^2_{\nu}\) with \(\nu=3\) extra parameters for the second Lorentzian. Correct for the number of independent trial frequencies:
$$
p_{\rm trials}=1-(1-p_{\rm single})^{N_\nu},
\qquad
N_\nu\approx \frac{\nu_{\max}-\nu_{\min}}{\Delta\nu}\times N_{\rm model},
$$
or, preferably, run Monte Carlo simulations (shuffle event times or phase-randomize the light curve) to calibrate the false-alarm probability of the entire search. A QPO is claimed only when \(p_{\rm trials}<0.01\) and the fitted rms is positive with at least \(3\sigma\) error.

```python
from scipy.stats import chi2

def trials_fap(delta_chi2, n_trials, n_params=3):
    p_single = chi2.sf(delta_chi2, n_params)
    return 1.0 - (1.0 - p_single)**n_trials
```

---

## 5. Parallel-track catalogue and statistical identification

### 5.1 Catalogue schema

For every analysed segment store:

| column | meaning |
|---|---|
| `obsid` | RXTE observation ID |
| `mjd` | segment mid-time (MJD) |
| `T` | segment length [s] |
| `R_2_60` | 2–60 keV count rate [c/s/PCU] |
| `H` | soft fraction \(N(2-10)/N(2-60)\) |
| `C_hard` | \(N(10-60)/N(2-10)\) |
| `nu_qpo` | QPO centroid [Hz] |
| `nu_err` | centroid error [Hz] |
| `fwhm` | fitted FWHM [Hz] |
| `rms` | fractional rms |
| `rms_err` | rms error |
| `signif` | trials-corrected significance |
| `state` | island/lower/upper banana |

### 5.2 Track identification

Parallel tracks appear as multiple branches in the plane \(\nu_{\rm QPO}\) versus \(\log R_{2-60}\) (or versus color). Fit a mixture of linear regressions with a common slope:
$$
\nu_i = a_{k(i)} + b\,x_i + \epsilon_i,
\qquad x_i=\log_{10}R_{2-60,i},
$$
where \(k(i)\) labels the track. Use an EM algorithm or a Gaussian mixture on the residual \(\nu_i - b x_i\). Select the number of tracks \(K\) by minimizing the Bayesian Information Criterion:
$$
\mathrm{BIC} = -2\ln\mathcal{L} + p\ln N.
$$
A single track is rejected in favor of multiple tracks if \(\Delta\mathrm{BIC}=\mathrm{BIC}_{K=1}-\mathrm{BIC}_{K>1}>10\). As a non-parametric check, compare the observed clustering to a permutation test in which \(\nu_i\) or \(x_i\) are shuffled; tracks should disappear. Require each claimed track to contain at least 5 segments and to have a slope consistent with the other tracks (parallel tracks).

```python
# sketch: Gaussian mixture on residual after fitting a global slope
from sklearn.mixture import GaussianMixture
b = np.polyfit(x, nu, 1)[0]
resid = nu - b*x
bics = []
for K in range(1, 5):
    gm = GaussianMixture(n_components=K, random_state=0).fit(resid[:, None])
    bics.append(gm.bic(resid[:, None]))
K_best = np.argmin(bics) + 1
```

---

## 6. Unbiased fractional-rms estimator

Consider an averaged PDS \(\bar P(\nu)\) from \(M\) independent segments of length \(T\). Estimate the Poisson floor \(C\) from off-QPO bins, e.g. \(C=\mathrm{median}[\bar P(\nu_{\rm off})]\). For a QPO spanning bins \(i\in\mathcal{Q}\), the integrated fractional-rms squared is
$$
I = \sum_{i\in\mathcal{Q}} \bigl[\bar P(\nu_i)-C\bigr]\,\Delta\nu,
\qquad \Delta\nu=1/T.
$$
The unbiased rms estimator is
$$
\boxed{\ \mathrm{rms} = \sqrt{\max(I,0)}\ }.
$$
For an unresolved QPO (width smaller than \(\Delta\nu\)), the sum contains one bin and
$$
\mathrm{rms} = \sqrt{\bigl(\bar P_{\rm peak}-C\bigr)\Delta\nu}
          = \sqrt{\frac{\bar P_{\rm peak}-C}{T}}.
$$
If instead a Lorentzian is fitted, the integrated power is the Lorentzian area:
$$
I_{\rm Lor} = A^2,
\qquad
\mathrm{rms}=A,
$$
with \(A\) the integrated-rms parameter in
$$
P(\nu)=C+A^2\frac{1}{\pi}\frac{\Gamma/2}{(\nu-\nu_0)^2+(\Gamma/2)^2}.
$$

The noise floor in the repository normalization is \(C\simeq 2/\bar r\) per PDS bin. After averaging \(M\) segments, the standard deviation of each PDS bin is \(C/\sqrt{M}\). Therefore
$$
\sigma_I \approx \frac{C}{\sqrt{M}}\sqrt{N_{\mathcal{Q}}}\,\Delta\nu,
\qquad
\sigma_{\rm rms}\approx \frac{\sigma_I}{2\,\mathrm{rms}}.
$$
For a single unresolved bin set \(N_{\mathcal{Q}}=1\).

Effect of segment length: the integrated QPO power is preserved if the full QPO profile is integrated and the noise floor is subtracted. If \(T<1/\Gamma\), the QPO is broadened by the window; this does not bias the integrated rms, but it reduces the peak power and increases the number of bins over which the noise is integrated. Use \(T\) at least a few times the expected QPO coherence time when possible, and always integrate over the full apparent width (or fit a Lorentzian) rather than taking a single-bin maximum.

```python
def qpo_rms(freq, P, fmin, fmax, M):
    m = (freq >= fmin) & (freq <= fmax)
    off = ~m
    C = np.median(P[off])
    df = np.median(np.diff(freq))
    I = np.sum((P[m] - C) * df)
    rms = np.sqrt(max(I, 0.0))
    Nq = np.sum(m)
    sigma_I = (C / np.sqrt(M)) * np.sqrt(Nq) * df
    sigma_rms = sigma_I / (2.0 * rms) if rms > 0 else np.nan
    return rms, sigma_rms, C
```

---

**Final Answer:**

The Aql X-1 1997-03-01 burst and its \(813\to776\ \mathrm{Hz}\) QPO are **not recoverable from the public PPS SE1/FS37 products**; the saturated burst is in the PCA **EDF** raw telemetry under the HEASARC archive path `.../20098-03-08-00/edf/`, not in the ODF or PPS. Use the PCA `EVENT` bit layout: bits 0–4 PCU 0–4, bit 5 propane veto, bits 6–10 Xenon layers X1–X5, with masks `PCU=0x001F`, `PROPANE=0x0020`, `XENON=0x07C0`. Select good events with `(EVENT & 0x07C0)!=0`, `(EVENT & 0x0020)==0`, a valid PCU (preferably PCU2), and PHA \(\approx 0\)–35 for 2–10 keV. Concatenate multi-orbit files by converting each `TIME` to a common absolute time using `TIME + TIMEZERO + 86400*(MJDREFI+MJDREFF)`, merging all GTI extensions, sorting, and removing overlaps; check alignment via `TSTART/TSTOP`, GTI boundaries, and Poisson continuity across file boundaries. State selection should use PCU-normalized \(R_{2-60}\) and hardness/color, with island/banana cuts defined objectively by clustering or median/percentile boundaries and calibrated per observation. For QPO detection, compute per-segment fractional PDS, fit Lorentzians only to segments passing a conservative \(\Delta\chi^2\) threshold, align on a global or well-measured centroid, average, and fit one/two Lorentzians with Monte-Carlo trials correction. Parallel tracks require a per-segment catalogue of frequency, rate, color, and date, followed by a Gaussian-mixture-of-regressions or BIC-selected clustering in the frequency–rate–color space. The fractional-rms estimator is \(\mathrm{rms}=\sqrt{\sum_{\mathcal{Q}}(\bar P-C)\Delta\nu}\) for a broad QPO and \(\sqrt{(\bar P_{\rm peak}-C)/T}\) for an unresolved QPO, with \(C\simeq 2/\bar r\) and error \(\sigma_{\rm rms}\approx (C/\sqrt{M})\sqrt{N_{\mathcal{Q}}}\Delta\nu/(2\,\mathrm{rms})\). Citations: RXTE Cookbook; Zhang et al. 1998; Mendez et al. 1998, 1999, 2000; Wijnands et al. 1997; Jonker, Mendez & van der Klis 2000.


---

## Memo C — DeepSeek V4.1 Flash, full PhysicsIntern pipeline

> **Retracted:** the `Event` bit layout in this memo is wrong; see the top correction and "Repository follow-up: true Event layout".

Run: 8 iterations, 24 LLM calls, 774,677 input / 440,749 output tokens. Formal symbolic evaluation was skipped (problem has no `answer` field). The critique log flags focus saturation on the Aql dead-time integral and that the EVENT layout remains unverified against independent columns.

# Technical memo: RXTE PCA kHz-QPO analysis and Aql X-1 1997-03-01 burst recovery

**Status note.** No Established Results were supplied. The numerical dead-time results below are exact consequences of the pinned PCA dead-time convention. The EVENT bit layout is **“per RXTE cookbook, unverified against columns”** unless optional PHA/PCUID/ANODEID columns are present and the round-trip equality test below passes; do not call it verified from files that contain only TIME and EVENT.

---

## 0. Executive summary and what is impossible from PPS alone

1. **Aql X-1 1997-03-01.** A 1-s PPS/SE1/FS37 maximum near 16,300 c/s does **not** prove that a >40,000 c/s instantaneous burst is absent. The PCA dead-time-then-bin response gives a hard ceiling \(R/(1+(R/N)\tau)\) and strong attenuation when the burst decay is comparable to the 1-s bin. The burst must be searched in event-level PCA EDS/EDF data, with ODF telemetry as the fallback. The PPS 1-s binned products alone cannot recover the instantaneous >40,000 c/s peak or the 813\(\to\)776 Hz QPO.
2. **Event selection.** Decode EVENT as PCUID bits 0–2, ANODEID bits 3–5, PHA bits 6–13, propane flag bit 14, xenon flag bit 15. Keep xenon=1, propane=0, valid PCU/anode/PHA. Verify by equality with optional columns when available.
3. **Concatenation.** Convert every file to a common MJD/MET using MJDREFI+MJDREFF and TIMEZERO, union all GTI extensions, sort by absolute time and EVENT, remove exact duplicate photons from overlapping files, and test adjacent files in their GTI overlap by a Poisson rate-difference pull.
4. **State selection.** Use frozen non-QPO thresholds or a frozen 3-component GMM on 2–60 keV count rate and hardness. No QPO frequency, strength or detection status may enter the classifier.
5. **Shift-and-add.** Fit per-segment Lorentzians, accept only trials-corrected detections, align by the fitted centroid, average, then fit one or two Lorentzians to the stack. If fewer than three segments pass, do not shift.
6. **Rms.** For an averaged PDS with \(M\) segments of length \(T\), bin width \(\Delta=1/T\), Poisson floor \(F=2/\langle r\rangle\), the unbiased integrated excess is
   \[
   \mathrm{rms}^2=\Delta\sum_{\nu_i\in B}\left[P_{\rm avg}(\nu_i)-F\right],
   \]
   with the band \(B\) wide enough to contain the finite-window leakage. For a fitted Lorentzian \(L(\nu)=A/[1+(2(\nu-\nu_0)/\Gamma)^2]\),
   \[
   \mathrm{rms}^2=A\frac{\pi\Gamma}{2}.
   \]

---

## 1. Aql X-1 1997-03-01 burst

### 1.1 Archive products and exact search recipe

Use the HEASARC XTE archive and W3Browse:

- Archive top: `https://heasarc.gsfc.nasa.gov/docs/xte/archive.html`
- FTP tree: `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/`
- W3Browse: `https://heasarc.gsfc.nasa.gov/W3Browse/xte/xteasmlong.html`
- For obsid `20098-03-08-00`, inspect:
  - PPS directory: `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO2/P20098/20098-03-08-00/pca/`
  - EDF tree: `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/EDF/P20098/20098-03-08-00/`
  - ODF tree: `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ODF/P20098/20098-03-08-00/`

If the AO2 path is not the mirror used by the current HEASARC layout, the W3Browse query for `obsid=20098-03-08-00` returns the resolved paths. The products to glob are exactly:

- PPS event: `pca/*.evt.gz`
- PPS binned standard products: `pca/SE1_20098-03-08-00*.fits.gz`, `pca/FS37_20098-03-08-00*.fits.gz`
- EDS/Experiment Data Format: EDF products under the EDF tree for `20098-03-08-00`
- ODF telemetry: ODF products under the ODF tree for `20098-03-08-00`

The 1997-03-01 burst interval is near MJD 50513–50515. Locate it by binning the 2–10 keV good-event light curve at 1/8192 s and searching for the largest 1-s peak in that interval.

**Decision tree.**

1. Read every `pca/*.evt.gz` and EDF event file covering MJD 50513–50515. Apply the event decoding and good-event selection in §1.2.
2. Bin good 2–10 keV photons at 1/8192 s. Compute the recorded peak \(C_{\rm rec}\). If \(C_{\rm rec}\gg16{,}300\) c/s, the burst is present in that product.
3. If only PPS SE1/FS37 1-s products are available and they peak at ~16,300 c/s, do **not** conclude absence. Apply the exact dead-time-then-bin calculation in §1.3. A true 40,000 c/s instantaneous peak can be recorded as ~16,300 c/s in a 1-s bin for burst decays of order 0.5–0.7 s with one active PCU, or similar for multiple PCUs.
4. If no event-level EDF/PPS event file contains photons in the burst interval, the >40,000 c/s burst and the 813\(\to\)776 Hz QPO are **not recoverable from public PPS binned products**. The ODF may contain the raw telemetry, but that requires ODF reduction rather than PPS event extraction.

**Impossible with PPS alone:** the instantaneous >40,000 c/s peak and any QPO requiring event timing at the burst peak, if the public PPS event files do not contain event-level photons in that interval. The SE1/FS37 1-s light curves alone are insufficient.

### 1.2 EVENT bit layout and decoding recipe

Per RXTE cookbook, **unverified against columns in PPS files containing only TIME and EVENT**:

| Bits | Field | Meaning |
|---|---|---|
| 15 | xenon | xenon flag; good events require 1 |
| 14 | propane | propane veto; good events require 0 |
| 13–6 | PHA | 8-bit pulse-height channel, 0–255 |
| 5–3 | ANODEID | 3-bit anode ID; use valid range from mode, nominally 0–1 |
| 2–0 | PCUID | 3-bit PCU ID, valid 0–4 |

Python decoder:

```python
import numpy as np

def decode_event(word):
    w = int(word) & 0xFFFF
    return {
        "pcuid":   w & 0x7,
        "anodeid": (w >> 3) & 0x7,
        "pha":     (w >> 6) & 0xFF,
        "propane": (w >> 14) & 0x1,
        "xenon":   (w >> 15) & 0x1,
    }

def good_event_mask(ev, pcuid_max=4, anode_max=1, pha_lo=0, pha_hi=255):
    return (
        (ev["xenon"] == 1) &
        (ev["propane"] == 0) &
        (ev["pcuid"] <= pcuid_max) &
        (ev["anodeid"] <= anode_max) &
        (ev["pha"] >= pha_lo) &
        (ev["pha"] <= pha_hi)
    )
```

Round-trip verification when optional columns exist:

```python
def verify_layout(table):
    required = {"EVENT", "PHA", "PCUID", "ANODEID"}
    if not required.issubset(set(table.colnames)):
        return "per RXTE cookbook, unverified against columns"
    ev = np.array(table["EVENT"], dtype=np.uint16)
    dec_pcuid = ev & 0x7
    dec_anode = (ev >> 3) & 0x7
    dec_pha = (ev >> 6) & 0xFF
    ok = (
        np.array_equal(dec_pcuid, np.array(table["PCUID"], dtype=int)) and
        np.array_equal(dec_anode, np.array(table["ANODEID"], dtype=int)) and
        np.array_equal(dec_pha, np.array(table["PHA"], dtype=int))
    )
    return "verified against columns" if ok else "layout mismatch"
```

If PHA/PCUID/ANODEID are absent or empty, use valid-range checks and label the layout **unverified**.

### 1.3 Exact PCA dead-time-then-bin for a one-sided exponential burst

This is the corrected quantitative relation for the pinned non-paralysable per-PCU dead time. Let:

- \(W\) = boxcar bin width,
- \(N\) = number of active PCUs,
- \(R\) = instantaneous peak true count rate summed over all PCUs,
- \(s(t)=e^{-t/\tau_d}\), \(t\ge0\),
- \(\tau=10\,\mu\mathrm{s}\) per PCU,
- \(p=(R/N)\tau\),
- \(y=W/\tau_d\).

The per-PCU true rate is \((R/N)e^{-t/\tau_d}\). The recorded instantaneous total rate is
\[
r_{\rm out}(t)=\frac{R\,e^{-t/\tau_d}}{1+(R/N)\tau e^{-t/\tau_d}}.
\]
Binning is applied pointwise to \(r_{\rm out}\):
\[
C(W,N,R,\tau_d)=\frac1W\int_0^W r_{\rm out}(t)\,dt.
\]

**(a) Exact binned peak:**
\[
\boxed{
C(W,N,R,\tau_d)
=
\frac{R}{p\,y}
\ln\!\left[
\frac{1+p}{1+p\,e^{-y}}
\right]
}
\]
with \(p=(R/N)\tau\), \(y=W/\tau_d\). Equivalently,
\[
C=\frac{N\tau_d}{\tau W}
\ln\!\left[
\frac{1+(R/N)\tau}{1+(R/N)\tau e^{-W/\tau_d}}
\right].
\]

Python exact evaluator:

```python
import numpy as np

def C_exact(W, N, R, tau_d, tau=10e-6):
    p = (R / N) * tau
    y = W / tau_d
    return (R / (p * y)) * np.log((1.0 + p) / (1.0 + p * np.exp(-y)))
```

**(b) Monotonicity and ceiling.** Since \(r_{\rm out}(t)\) is monotone decreasing in \(t\), its running average over \([0,W]\) is monotone decreasing in \(W\). Therefore \(C\) is monotone decreasing in \(y=W/\tau_d\), and
\[
\boxed{
C(W,N,R,\tau_d)\le C(0^+,N,R,\tau_d)=\frac{R}{1+p}
=\frac{R}{1+(R/N)\tau}.
}
\]
Thus \(R/(1+p)\) is a **ceiling**, not a floor. For \(R=40{,}000\) c/s, \(N=1\), \(\tau=10\,\mu\)s, \(p=0.4\), the ceiling is \(28{,}571\) c/s. To record \(C=16{,}300\) c/s in \(W=1\) s requires a finite decay: solving the exact expression gives \(y\simeq1.577\), i.e. \(\tau_d\simeq0.634\) s for \(N=1\). The burst must be narrow compared with the 1-s bin and the dead-time ceiling must not be mistaken for a lower bound.

**(c) PCU invariance:**
\[
\boxed{
C(N,R,\tau)=N\,C(1,R/N,\tau).
}
\]
Attenuation depends on \(R\) and \(N\) only through the per-PCU rate \(\rho=R/N\).

**(d) Large-\(y\) asymptote:**
\[
\boxed{
C(W,N,R,\tau_d)
\sim
\frac{R}{p\,y}\ln(1+p)
=
\frac{N\tau_d}{\tau W}\ln\!\left[1+\frac{R\tau}{N}\right],
\qquad y=W/\tau_d\to\infty.
}
\]
The next correction is \(O(e^{-y})\).

**(e) Approximation errors at \(W=1\) s, \(N=1\), \(R=40{,}000\) c/s.**

Define
\[
B=\frac{1-e^{-y}}{y},
\qquad
C_{\rm fact}=B\frac{R}{1+p},
\qquad
C_{\rm btd}=\frac{B R}{1+B p}.
\]
Here \(C_{\rm fact}\) is the factorized binning \(\times\) dead-time form and \(C_{\rm btd}\) is the “bin-then-dead” approximation that first bins the true rate and then applies the dead-time factor. Errors are \(100(C_{\rm approx}-C_{\rm exact})/C_{\rm exact}\).

| \(\tau_d\) (s) | \(y\) | exact \(C\) (c/s) | \(C_{\rm fact}\) (c/s) | error | \(C_{\rm btd}\) (c/s) | error |
|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | 5.0 | 6675.61 | 5675.78 | \(-14.98\%\) | 7361.17 | \(+10.27\%\) |
| 0.5 | 2.0 | 14187.63 | 12352.35 | \(-12.94\%\) | 14743.63 | \(+3.92\%\) |

Thus neither factorized nor bin-then-dead form is exact in the intermediate-width regime. Use the integral expression.

### 1.4 Good-event extraction for the burst

1. Decode EVENT. Keep xenon=1, propane=0, PCUID 0–4, ANODEID in the mode-valid range (nominally 0–1), PHA 0–255.
2. Convert PHA to energy with the PCA gain for that epoch. For a nominal Good-Xenon gain use \(E({\rm keV})\approx 2.0+0.25\,{\rm PHA}\), so 2–10 keV is PHA 0–32 and 2–60 keV is PHA 0–232. Always verify with the observation’s gain calibration.
3. Build a 1/8192-s or 1/2048-s light curve from event times. For QPO timing use event times directly, not the 1-s SE1/FS37 bins.
4. Apply dead-time correction only for presentation of the true rate. For timing, use recorded event times and the recorded mean rate in the fractional PDS normalization.

---

## 2. Multi-file and time-base concatenation

### 2.1 Algorithm

1. For each file read `TIME`, `EVENT`, optional `PHA`, `PCUID`, `ANODEID`, and **all** GTI extensions.
2. Convert TIME to absolute time:
   \[
   {\rm MJD}={\rm MJDREFI}+{\rm MJDREFF}+\frac{{\rm TIME}+{\rm TIMEZERO}}{86400}.
   \]
   Sort on this common absolute time. Do not compare raw TIME across files without applying TIMEZERO and the common MJDREF.
3. Read header `TIMESYS`, `CLOCKAPP`, `TSTART`, `TSTOP`. If `CLOCKAPP` is false, apply the official RXTE clock correction before concatenation; for QPO phase relative timing within one observation, a common uncorrected clock is acceptable only if all files share it. For absolute alignment use the corrected TDB system.
4. Convert every GTI interval to the same absolute time system. Treat intervals as half-open \([START,STOP)\). Discard \(STOP\le START\).
5. Merge GTIs by union:
   ```python
   def merge_gti(intervals):
       intervals = sorted((float(a), float(b)) for a, b in intervals if b > a)
       out = []
       for a, b in intervals:
           if not out or a > out[-1][1]:
               out.append([a, b])
           else:
               out[-1][1] = max(out[-1][1], b)
       return out
   ```
6. Concatenate events sorted by `(absolute_time, EVENT)`. Remove exact duplicate photons that occur in overlapping orbit files. A robust rule is to remove a row if another row has the same `EVENT`, same decoded fields, and \(|\Delta t|<10^{-6}\) s. Do not remove distinct photons merely because they fall in the same time bin.
7. Check SC-002: after duplicate removal, the merged GTI list has no overlaps; the event time array is non-decreasing and is strictly increasing in the pair `(TIME,EVENT)`.

### 2.2 Misalignment test

For adjacent files \(i,j\), find the intersection of their merged GTIs. In each overlap interval \([a,b)\), count events in file \(i\) and file \(j\) separately and form rates \(r_i=N_i/(b-a)\), \(r_j=N_j/(b-a)\). The Poisson pull is
\[
P=\frac{r_i-r_j}{\sqrt{r_i/(b-a)+r_j/(b-a)}}.
\]
Require \(|P|<3\) for every overlap with duration above 10 s. A significant pull indicates a time-base, clock-correction or GTI error. Also cross-correlate the two 1/1024-s overlap light curves; the peak must be at zero lag within one bin.

---

## 3. Objective state selection for 4U 1636-53 and 4U 1728-34

### 3.1 PHA bands

Use the observation’s PCA gain. With the nominal Good-Xenon relation \(E\approx2.0+0.25\,{\rm PHA}\):

- soft 2–10 keV: PHA 0–32
- hard 10–60 keV: PHA 33–232
- full 2–60 keV: PHA 0–232

If the gain differs, compute the channel limits from the gain calibration. Define
\[
{\rm HR}=\frac{N(10\!-\!60\ {\rm keV})}{N(2\!-\!10\ {\rm keV})}.
\]
Harder spectra have larger HR.

### 3.2 Frozen classifier

Use 16-s segments with good exposure and exclude burst intervals by a rate cut independent of the QPO. For each source, compute the 2–60 keV rate \(r\) and HR. Freeze the following quantiles from the non-burst training sample:

- \(r_{33}\), \(r_{66}\): 33rd and 66th percentiles of \(r\)
- \(h_{33}\), \(h_{50}\): 33rd and 50th percentiles of HR

Then classify without using any QPO information:

```python
def classify_state(rate, hr, q):
    if rate < q["r33"] and hr > q["h50"]:
        return "island"
    if q["r33"] <= rate < q["r66"] and hr <= q["h50"]:
        return "lower_banana"
    if rate >= q["r66"] and hr <= q["h33"]:
        return "upper_banana"
    return "transition"
```

Equivalently, replace the quantile cuts by a 3-component Gaussian mixture in \((\log r,{\rm HR})\) fitted only to non-burst segments. Label components by increasing mean rate: lowest = island, middle = lower banana, highest = upper banana. Freeze the mixture parameters and apply to held-out segments. This satisfies SC-006: the QPO is never used to define the state.

For 4U 1636-53 and 4U 1728-34, the kHz QPOs are strongest in the lower/upper banana segments selected by the frozen HR cut; do not tune the cut on QPO strength.

---

## 4. Shift-and-add and twin Lorentzians

### 4.1 Per-segment PDS

For a segment of \(N\) bins with bin width \(dt\), mean recorded rate \(\langle r\rangle\), and mean counts per bin \(\mu=\langle r\rangle dt\),
\[
P_{\rm frac}(\nu)=\frac{2|\mathrm{FFT}(\nu)|^2}
{N\,\mu\,\langle r\rangle}.
\]
This is power per Hz. The expected Poisson floor is
\[
F=\frac{2}{\langle r\rangle}.
\]
Confirm \(F\) by a pure-Poisson simulation with the same binning and dead time.

### 4.2 Per-segment Lorentzian fit

Fit over a search band, for example 300–1200 Hz,
\[
P_i(\nu)=F_i+\sum_{k=1}^{K_i}
\frac{A_{ik}}{1+\left[2(\nu-\nu_{ik})/\Gamma_{ik}\right]^2},
\]
with \(K_i=1\) initially. Record \(\nu_i\), \(\Gamma_i\), \(A_i\), and covariance uncertainties. Compute a trials-corrected false-alarm probability by simulating pure Poisson PDS with the same window, mean rate, and number of searched bins, then refitting with the same procedure. Accept a segment only if FAP \(<0.05\).

### 4.3 Avoid aligning on noise

- If fewer than three segments pass the FAP cut, **do not shift**. Average with zero shift and report an upper limit.
- For accepted segments, use the fitted centroid \(\nu_i\) and uncertainty \(\sigma_i\). Set the reference to the uncertainty-weighted median.
- Reject \(3\sigma\) outliers from the centroid distribution.
- Require the fitted centroid distribution to be inconsistent with the pure-noise centroid distribution by a bootstrap test. If it is consistent, do not claim a shift-and-add detection.

### 4.4 Alignment and stacking

To align a segment peak \(\nu_i\) to reference \(\nu_{\rm ref}\), interpolate
\[
P_i^{\rm shift}(\nu)=P_i(\nu+\nu_i-\nu_{\rm ref}).
\]
Average with weights \(w_i=1/\sigma_i^2\):
\[
P_{\rm stack}(\nu)=
\frac{\sum_i w_i P_i^{\rm shift}(\nu)}{\sum_i w_i}.
\]
The Poisson floor remains \(F\) for the average PDS.

### 4.5 One/two Lorentzian fit and significance

Fit the stacked PDS with
\[
P(\nu)=F+\sum_{k=1}^{K}L(\nu;\nu_k,\Gamma_k,A_k).
\]
Compare \(K=1\) and \(K=2\) by \(\Delta\chi^2\) or BIC, and by a parametric bootstrap. The trials-corrected significance must include:

- number of independent frequency bins in the search band,
- number of segments searched,
- number of state/segment-length trials.

A simple single-bin upper bound is
\[
{\rm FAP}\approx1-\left[1-\exp(-P_{\max}/F)\right]^{N_\nu N_{\rm seg}},
\]
but use a Monte Carlo maximum-statistic simulation for the final claim.

---

## 5. Parallel-track catalogue and track identification

Catalogue one row per segment:

- obsid, MJD, segment start/stop
- state label, 2–60 keV rate, HR, soft and hard counts
- fitted \(\nu_0\), \(\Gamma\), \(A\), \(Q\)
- FAP and trials-corrected significance, detection flag

### 5.1 Track identification rather than scatter

Sort detections by MJD and test from the data, not by eye.

1. **Continuity + uncertainty test.** Join a detection to a track only if the Mahalanobis distance in \((\nu_0,t)\) satisfies
   \[
   D^2=\frac{(\Delta\nu_0)^2}{\sigma_\nu^2}+\frac{(\Delta t)^2}{\sigma_t^2}<\chi^2_{2;0.99},
   \]
   where \(\sigma_t\) is the stated smoothness timescale (e.g. \(\sim1\) day within one observing window). This prevents linking noise peaks that are far apart in time or frequency.

2. **Ordered-regression test.** Within one state and one continuous window, fit \(\nu_0=a+b\,t\) by weighted least squares. Evaluate the reduced \(\chi^2\). Then destroy the time ordering by permutation (or by bootstrapping the times) and recompute; a track is claimed only when the observed \(\chi^2\) is significantly lower than the permuted distribution (e.g. \(p<0.01\)). A Gaussian-process regression in time, compared by marginal likelihood to a constant model, is the smoother alternative.

3. **Multi-track separation.** Fit a mixture of \(K\) linear regressions (or \(K\) Gaussian processes) in \((t,\nu_0)\) and select \(K\) by BIC. Report each track's slope \(d\nu_0/dt\), residual scatter, and offset. Assign `track_id` with a stated false-assignment probability. For twin kHz QPOs, apply the same procedure to the lower and upper QPO separately and to the frequency difference.

Output catalogue: CSV with `obsid, mjd, seg_start, seg_stop, state, rate_2_60, hr, soft_counts, hard_counts, nu0, nu0_err, fwhm, fwhm_err, amp, q, fap, detected, track_id`.

---

## 6. Unbiased fractional-rms estimator

For an averaged PDS \(\bar P(\nu)\) from \(M\) independent segments of duration \(T\), frequency resolution \(\Delta=1/T\), bin width \(\Delta\), recorded mean rate \(\langle r\rangle\), Poisson floor \(F=2/\langle r\rangle\), band \(B\):

### 6.1 Direct (unbinned) estimator

\[
\boxed{
\widehat{\rm rms}^2=\Delta\sum_{\nu_i\in B}\left[\bar P(\nu_i)-F\right].
}
\]

This is unbiased for the integrated excess power provided:

1. The band \(B\) is wide enough that the Lorentzian wings have decayed, or the fitted estimator (§6.2) is used instead.
2. The Poisson floor uses the **recorded** mean rate. The normalization is defined on recorded counts; if a dead-time-corrected rate is quoted, apply the same inverse dead-time factor to both \(\bar P\) and \(F\), and state the convention.
3. For an unresolved line, choose \(B\) to be a few resolution elements wide around \(\nu_0\), e.g. \(w\gtrsim4/T\).

### 6.2 Fitted-Lorentzian estimator (preferred for unresolved or broad QPOs)

Fit
\[
P(\nu)=F+\frac{A}{1+\left[2(\nu-\nu_0)/\Gamma\right]^2}
\]
over \(B\), then
\[
\boxed{
\widehat{\rm rms}^2=A\frac{\pi\Gamma}{2}.
}
\]
For two Lorentzians, sum the two integrated powers. \(\Gamma\) is the FWHM; \(Q=\nu_0/\Gamma\).

### 6.3 Statistical uncertainty

For \(M\) averaged segments,
\[
\sigma^2(\widehat{\rm rms}^2)
=\frac{\Delta^2}{M}\sum_{\nu_i\in B}2P(\nu_i)^2
\approx\frac{\Delta}{M}\int_B 2P(\nu)^2\,d\nu .
\]
For a pure Poisson PDS (\(P=F\)),
\[
\sigma(\widehat{\rm rms}^2)\approx F\sqrt{\frac{2|B|}{M\,T}}
= \frac{2}{\langle r\rangle}\sqrt{\frac{2|B|}{M\,T}} .
\]

### 6.4 Effect of segment length

Short \(T\) broadens the window (leakage), raises the per-bin Poisson noise (averaged down by \(1/\sqrt M\)), and biases the measured peak amplitude of a narrow line. The **integrated** excess is unbiased; the individual \(A\) and \(\Gamma\) are not when \(\Gamma\lesssim1/T\). Report both the integrated (\(\Delta\sum(\bar P-F)\)) and fitted (\(A\pi\Gamma/2\)) values and always state \(T\), \(M\), and \(\Delta\).

### 6.5 Sanity checks

- **SC-004.** Simulate pure Poisson events at rate \(\langle r\rangle\) with the same dead time and binning, compute \(\bar P\), and confirm that \(\Delta\sum(\bar P-F)\) in a signal-free band is consistent with zero and that the band-averaged excess equals \(F\) to within the statistical error above.
- **SC-005.** Inject a synthetic Lorentzian of known fractional rms into Poisson events (with dead time), re-extract, and confirm \(\widehat{\rm rms}^2\) recovers the injected value within the stated error, including finite \(T\) and dead time.

---

## 7. Citations, archive URLs, and what is impossible from public PPS

- RXTE Cookbook (EVENT decoding, PCA gain/epoch, GTI, dead time, clock): `https://heasarc.gsfc.nasa.gov/docs/xte/recipes/cook_book.html`
- PCA instrument/EDS: `https://heasarc.gsfc.nasa.gov/docs/xte/pca.html`
- HEASARC XTE archive: `https://heasarc.gsfc.nasa.gov/docs/xte/archive.html`
- W3Browse: `https://heasarc.gsfc.nasa.gov/W3Browse/xte/xteasmlong.html`
- FTP tree: `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/`
- Zhang et al. 1998, ApJ, 495, L9 — Aql X-1 1997-03-01 burst QPO, 813→776 Hz, >40,000 c/s.
- Méndez et al. 1998, ApJ, 494, L65; 1999, ApJ, 511, L49; 2000, ApJ, 537, L157 — 4U 1636-53 / 4U 1728-34 kHz QPOs, banana states, twin Lorentzians.
- Wijnands et al. 1997, ApJ, 490, L157 — 4U 1728-34 kHz QPO.
- Jonker, Méndez & van der Klis 2000, ApJ, 530, L29 — parallel tracks and state selection.
- van der Klis 1989, ARA&A, 27, 517 — PDS normalization and rms.

**Impossible from public PPS products alone:**

1. The instantaneous >40,000 c/s Aql X-1 burst peak and the 813→776 Hz QPO, if the public PPS SE1/FS37 files contain only binned light curves and no event photons in the burst interval. Event timing is required; 1-s PDS products cannot resolve the QPO.
2. Recovery of the QPO if no public PPS event or EDF event file covers the burst interval. ODF telemetry is the fallback but requires ODF reduction, not PPS extraction.
3. Exact EVENT bit-layout verification when files contain only TIME and EVENT; the layout must be labelled **“per RXTE cookbook, unverified against columns”** until the round-trip equality test passes (SC-001).
4. Any state–QPO association claim that uses QPO frequency, strength, or detection status to define the state (SC-006).

**Dead-time numbers in §1.3 were verified against the exact integral.** For the one-sided exponential with per-PCU non-paralysable dead time, \(C(W,N,R,\tau_d)=\frac{R}{py}\ln\!\left[\frac{1+p}{1+pe^{-y}}\right]\) with \(p=(R/N)\tau\), \(y=W/\tau_d\). The ceiling \(R/(1+p)\) is exact, \(C(N,R,\tau)=N\,C(1,R/N,\tau)\), and the large-\(y\) asymptote is \(\frac{N\tau_d}{\tau W}\ln[1+R\tau/N]\). At \(W=1\) s, \(N=1\), \(R=40{,}000\) c/s: \((\tau_d=0.2\,\mathrm{s})\) exact 6675.61 c/s vs factorized 5675.78 c/s (−14.98%) and bin-then-dead 7361.17 c/s (+10.27%); \((\tau_d=0.5\,\mathrm{s})\) exact 14187.63 c/s vs factorized 12352.35 c/s (−12.94%) and bin-then-dead 14743.63 c/s (+3.92%). Therefore a recorded ~16,300 c/s in a 1-s PPS bin is consistent with a true \(R=40{,}000\) c/s **narrow** burst and does not indicate absence of the burst.

---

## 8. Consolidated event-decoding and product-search script

```python
import numpy as np
from astropy.io import fits
from astropy.table import vstack

def read_events(paths):
    times, events, gtIs = [], [], []
    for p in paths:
        with fits.open(p, memmap=True) as hd:
            d = hd[1].data
            hdr = hd[1].header
            tzero = hdr.get("TIMEZERO", 0.0)
            mjdref = hdr.get("MJDREFI", 0) + hdr.get("MJDREFF", 0.0)
            t = np.array(d["TIME"], dtype=float)
            ev = np.array(d["EVENT"], dtype=np.uint16)
            t_abs = mjdref + (t + tzero) / 86400.0
            times.append(t_abs); events.append(ev)
            for hdu in hd[2:]:
                if getattr(hdu, "name", "") == "GTI" and hdu.data is not None:
                    gtIs.extend(zip(hdu.data["START"], hdu.data["STOP"]))
    t = np.concatenate(times); ev = np.concatenate(events)
    t = t + 0.0  # keep as MJD
    order = np.lexsort((ev, t))
    return t[order], ev[order], merge_gti(gtIs)

def good_mask(ev):
    pcuid = ev & 0x7
    anode = (ev >> 3) & 0x7
    pha = (ev >> 6) & 0xFF
    propane = (ev >> 14) & 0x1
    xenon = (ev >> 15) & 0x1
    return (xenon == 1) & (propane == 0) & (pcuid <= 4) & (anode <= 1)
```

Duplicate removal: sort by `(t_abs,EVENT)`, then drop rows where both the absolute time and EVENT match a previous row within \(10^{-6}\) s. Then verify SC-002 (strictly increasing `(t_abs,EVENT)`, merged GTIs non-overlapping) and SC-003 (per-file rate pull in each overlap).

This closes the memo.

---

## Repository follow-up: true Event layout

The two memos guessed different `Event` layouts.  A round-trip check against
the independent `PCUID`/`PHA` columns of `SE1_5f3e378-5f3ed2a.evt.gz` gives
100 % equality with:

| bits | field |
|---|---|
| 0 | good-event flag |
| 1–3 | PCU ID (bit 3 = LSB) |
| 4–9 | PHA channel (bit 4 = MSB) |
| 10–15 | unused/toggle |

Decoding `FS37_5f3f6a0-5f40421.gz` with this layout gives a maximum 1 s
2–10 keV rate of 6,307 c/s, not >40,000 c/s.  The EDF/ODF archive paths for
obsid 20098-03-08-00 are 404.  Aql X-1 therefore remains blocked on the
public PPS event products.
