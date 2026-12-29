"""Fit a line to each side of the interface and compute R = dT / J."""
import numpy as np
info = dict(l.split() for l in open("flux.dat"))
J, zi = float(info["J_W_per_m2"]), float(info["z_interface"])
rows = [l.split() for l in open("temp_profile.dat") if not l.startswith("#")]
d = np.array([r for r in rows if len(r) == 4], float)   # chunk, z, count, temp
d = d[d[:, 2] > 0]
z, T = d[:, 1], d[:, 3]
zmax = z.max()
for name, m in (("SiC", (z > 0.12 * zmax) & (z < zi - 10)),
                ("dia", (z > zi + 10) & (z < 0.88 * zmax))):
    if name == "SiC": lo = np.polyfit(z[m], T[m], 1)
    else:             hi = np.polyfit(z[m], T[m], 1)
dT = np.polyval(lo, zi) - np.polyval(hi, zi)
print(f"J = {J:.3e} W/m2, dT = {dT:.1f} K, R = {dT / J:.3e} m2K/W")
