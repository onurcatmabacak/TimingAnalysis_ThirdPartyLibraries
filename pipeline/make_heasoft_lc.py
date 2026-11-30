"""Build a 1/2048 s light curve for the HEASoft/XRONOS real-data check."""
import sys
sys.path.insert(0, ".")
import numpy as np
from astropy.io import fits
from Tools.events import read_events, gti_mask
from Tools.archival_timing.run import _bin

path = "work/multiscale/4U1728/20083-01-04-00/SE7_706ed70-706fbdb.evt.gz"
ev = read_events(path, barycenter=False, event_bit=0)
tz = float(ev.meta.get("timezero", 0.0))
t = ev.time + tz
g = [(a + tz, b + tz) for a, b in ev.gtis]
good = gti_mask(t, g)
t, ch = t[good], ev.channel[good]
m = (ch >= 0) & (ch <= 36)
dt = 1.0 / 2048.0
centers, counts, live = _bin(t[m], g, dt)
rate = counts / dt
err = np.sqrt(np.maximum(counts, 1.0)) / dt
start = centers - 0.5 * dt
print("bins", counts.size, "dt", dt, "t0", start[0], "t1", start[-1] + dt)

cols = [
    fits.Column(name="TIME", format="D", array=start),
    fits.Column(name="RATE", format="E", array=rate),
    fits.Column(name="ERROR", format="E", array=err),
    fits.Column(name="COUNTS", format="J", array=counts.astype(np.int32)),
]
hdu = fits.BinTableHDU.from_columns(cols, name="RATE")
hdu.header["TSTART"] = float(start[0])
hdu.header["TSTOP"] = float(start[-1] + dt)
hdu.header["TIMEDEL"] = dt
hdu.header["TUNIT1"] = "s"
hdu.header["TUNIT2"] = "counts/s"
hdu.header["TUNIT3"] = "counts/s"
gt = fits.BinTableHDU.from_columns(
    [fits.Column(name="START", format="D", array=np.array([a for a, _ in g])),
     fits.Column(name="STOP", format="D", array=np.array([b for _, b in g]))], name="GTI")
p = fits.PrimaryHDU()
p.header["TSTART"] = float(start[0])
p.header["TSTOP"] = float(start[-1] + dt)
p.header["TIMEDEL"] = dt
p.header["TELESCOP"] = "XTE"
p.header["INSTRUME"] = "PCA"
p.header["OBJECT"] = "4U 1728-34"
fits.HDUList([p, hdu, gt]).writeto("work/heasoft/real_lc.fits", overwrite=True)
print("wrote work/heasoft/real_lc.fits")
