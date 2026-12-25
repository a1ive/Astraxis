"""Illustrative Didymos boulders for 31 October 2026 (not orbit solutions).

Run with NumPy after hera_bake.py. See assets/ephem/SOURCES.md for the
ESA/AFC/Harrison Agrusa mapping, observational checks and assumptions.
"""
import datetime as dt
from pathlib import Path
import struct
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools' / 'bake'))
import horizons_bake as hb

DATA = ROOT / 'assets' / 'ephem'
# 10:02 to 22:35 UTC, using the scene clock's TDB ~ TT.
START = (dt.datetime(2026, 10, 31, 10, 2) - dt.datetime(2000, 1, 1, 12)).total_seconds() + 69.184
SPAN = 45180
COUNT = 256
INTERVALS = 30
# didymos.toml [GMS], [S547], [ROT]. Use the primary's own mass.
GM, MOON_GM = 3.5218498e-8, 3.0268e-10
J2, R = 0.0899440, 0.393967
RA, DEC = np.radians([69.32686, -72.72455])
POLE = np.array([np.cos(DEC)*np.cos(RA), np.cos(DEC)*np.sin(RA), np.sin(DEC)])


def norm(v):
    return np.linalg.norm(v, axis=-1, keepdims=True)


def unit(v):
    return v / norm(v)


def sample(rng):
    # Broad inclinations, both senses of motion. A mild preference for
    # equatorial paths, not a common launch site or a thin ring.
    n = COUNT * 2
    normals = unit(rng.normal(size=(n, 3)) + rng.normal(size=(n, 1)) * POLE)
    radial = unit(np.cross(normals, rng.normal(size=(n, 3))))
    tangent = np.cross(normals, radial)
    radius = rng.uniform(2.0, 19.0, (n, 1))
    velocity = np.sqrt((GM + MOON_GM) / radius) * (
        rng.uniform(0.75, 1.18, (n, 1)) * tangent + rng.uniform(-0.25, 0.25, (n, 1)) * radial)
    return radius * radial, velocity


def acceleration(p, moon):
    r = norm(p)
    z = (p @ POLE)[:, None]
    j2 = 1.5 * J2 * (R / r)**2 * ((5 * (z / r)**2 - 1) * p - 2 * z * POLE)
    # Non-rotating frame translating with Didymos: subtract its acceleration.
    tide = (moon - p) / norm(moon - p)**3 - moon / norm(moon)**3
    return GM / r**3 * (j2 - p) + MOON_GM * tide


def integrate(motion, p, v):
    # Classical RK4. Resolve each output interval with 30 substeps.
    h = SPAN / INTERVALS / 30
    times = np.linspace(START, START + SPAN, INTERVALS * 30 + 1)
    states = []
    keep = np.ones(len(p), dtype=bool)
    for i, t in enumerate(times):
        moon = np.array(hb.eval_eph(motion, t))
        # Exclude close encounters, where the simple field and cadence break down.
        keep &= (norm(p)[:, 0] > 1.5) & (norm(p - moon)[:, 0] > 0.6)
        if i % 5 == 0:
            states.append(np.hstack((p, v)))
        if i == len(times) - 1:
            break
        mid = np.array(hb.eval_eph(motion, t + h/2))
        a1 = acceleration(p, moon)
        v2 = v + h/2 * a1
        a2 = acceleration(p + h/2 * v, mid)
        v3 = v + h/2 * a2
        a3 = acceleration(p + h/2 * v2, mid)
        v4 = v + h * a3
        a4 = acceleration(p + h * v3, np.array(hb.eval_eph(motion, t + h)))
        p = p + h/6 * (v + 2*v2 + 2*v3 + v4)
        v = v + h/6 * (a1 + 2*a2 + 2*a3 + a4)
    return np.array(states)[:, keep][:, :COUNT]


def check(states, knots):
    # Include float32 rounding and the runtime Hermite interpolation.
    h = SPAN / INTERVALS
    a, b = knots[:-1].astype(float), knots[1:].astype(float)
    worst = 0.0
    for i in range(6):
        s = i / 6
        p = ((1 - s)**2 * ((1 + 2*s) * a[:, :, :3] + s*h * a[:, :, 3:]) +
             s**2 * ((3 - 2*s) * b[:, :, :3] + (s - 1)*h * b[:, :, 3:]))
        worst = max(worst, norm(p - states[i:-1:6, :, :3]).max())
    if worst > 0.0001 or states.shape[1] != COUNT:
        raise ValueError(f'Bad swarm sample: {states.shape}, error {worst} km')
    print(f'Max sampled error {1000*worst:.5f} m')
    print('Speed percentiles (cm/s)', np.percentile(norm(states[:, :, 3:])*1e5, [0, 50, 100]))
    hera = hb.read_eph(DATA / 'hera_didymos.eph')
    # Default scene roll: Sun's north pole up, not reconstructed pointing.
    ra, dec = np.radians([286.13, 63.87])
    north = [np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]
    for i in [0, 6, 30]:
        cam = np.array(hb.eval_eph(hera, START + h*i))
        forward = -unit(cam)
        right = unit(np.cross(forward, north))
        up = np.cross(right, forward)
        d = knots[i, :, :3] - cam
        xy = d @ np.array([right, up]).T / (d @ forward)[:, None]
        print(f'{norm(cam)[0]:.2f} km: {sum((abs(xy) < np.tan(np.radians(2.75))).all(axis=1))} in AFC square')


def main():
    rng = np.random.default_rng(65803)
    states = integrate(hb.read_eph(DATA / 'dimorphos_hera.eph'), *sample(rng))
    knots = states[::6].astype('<f4')
    check(states, knots)
    diameters = np.exp(rng.uniform(np.log(0.22), np.log(0.85), COUNT))
    with (DATA / 'didymos.boulders').open('wb') as f:
        f.write(struct.pack('<8sIIdd', b'AXBOLD1', COUNT, len(knots), START, SPAN / INTERVALS))
        for diameter, track in zip(diameters, knots.transpose(1, 0, 2)):
            f.write(struct.pack('<f', diameter))
            f.write(track.tobytes())


if __name__ == '__main__':
    main()
