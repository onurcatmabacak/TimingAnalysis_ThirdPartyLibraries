# Archival timing explorer

`archival_timing` is the high-time-resolution counterpart to the light-curve
detectors.  It is built for neutron-star kHz QPOs, where the relevant
timescales are 0.1-3 ms and a coarse light curve is useless.

## Supported event lists

| mission | extension | time | channel | notes |
|---|---|---|---|---|
| RXTE PCA | `XTE_SE` | `TIME` (s, MET) | `PHA` 0-255 | event bitmask filtered; `*.evt.gz` from the HEASARC archive |
| XMM EPIC | `EVENTS`/`EVENLI` | `TIME` (s, MET) | `PI` | PPS event lists |
| NICER | `EVENTS` | `TIME` (s, MET) | `PI` | 0.01 keV PI scale |
| generic | any table | `TIME` | `PI`/`PHA` | manifest must name the event file |

The reader applies a linear barycentric correction over the selected chunk
(Earth/Sun term; the spacecraft orbit is not modelled, ~3e-5 at 1 kHz).

## Search

1. Select a contiguous chunk (default 2000 s) with the most events.
2. Bin at 1/2048 or 1/4096 s; average 256 s segments.
3. Fractional-rms PDS; Poisson floor `2/mean_rate`.
4. Greedy 0-3 Lorentzian fit with `scipy.optimize`.
5. Delta-BIC against the continuum; also a 256 s segment scan for transient
   QPOs.
6. Report frequency, Q, rms, Delta-BIC, dynamic track, energy-resolved peaks,
   lag and bursts.

When nothing is detected, the strongest candidate gets a 90% integrated-excess
rms limit.

## Sources

| source | obsid | exposure | result |
|---|---|---:|---|
| Aql X-1 | 20092-01-05-03 | 19.5 ks | null, 90% limit |
| 4U 1608-52 | 60052-03-03-00 | 30.1 ks | null, 90% limit |
| 4U 1636-53 | 30053-02-01-00 | 50.0 ks | null, 90% limit |
| 4U 1728-34 | 70028-01-01-00 | 30.6 ks | null, 90% limit |

These particular archival windows do not contain a detectable kHz QPO; the tool
still validates the I/O, barycentring, PDS and limit machinery on real data.
The synthetic 600/900 Hz tests validate the detection path.

## Run

```bash
python pipeline/fetch_rxte.py --name "4U 1636-53" --key 4U1636_X-ray
python pipeline/run_tools.py --source 4U1636_X-ray --tools archival_timing
python pipeline/verify_archival.py
```
