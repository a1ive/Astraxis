"""Bake the Hera encounter and the separate CubeSat deployment scenario.

Download the SPKs named below from https://spiftp.esac.esa.int/data/SPICE/HERA/kernels/spk/
into one directory. With SpiceyPy installed, run:
    python -E -P tools/dart/hera_bake.py <kernel-directory>

All times are TDB seconds past J2000. Never interpolate across a change of solution.
"""
import argparse
import math
from pathlib import Path
import sys

import spiceypy as spice

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools' / 'bake'))
import horizons_bake as hb

HERA, PRIMARY, MOON, SUN = -91, -658030, -658031, 10
BARYCENTER = 2065803
MOON_FRACTION = 3.0268e-10 / 3.5521178e-8
APPROACH = 'hera_fsr_000008_261028_261107_v01.bsp'
SURVEY = 'hera_fsp_000106_241007_270113_v01.bsp'
ASTEROIDS = ('didymos_fsp_000005_260701_270701_v01.bsp',
             'dimorphos_fsp_000005_260701_270701_v01.bsp')
PLAN = 'hera_sc_crema_2_1_ECP_PDP_DCP_261125_270303_v01.bsp'
PLAN_SYSTEM = 'didymos_crema_2_1_ECP_PDP_DCP_261120_270515_v01.bsp'
PROBES = {
    -9101: ('juventas', 'hera_juventas_mlp_270116_270324_v02.bsp'),
    -9102: ('milani', 'hera_milani_mlp_270130_270417_v01.bsp'),
}
# File stem, center, position tolerance in km.
TABLES = {
    BARYCENTER: ('didymos_hera', SUN, .010),
    PRIMARY: ('didymos_bary_hera', BARYCENTER, .001),
    MOON: ('dimorphos_hera', PRIMARY, .001),
    HERA: ('hera_didymos', PRIMARY, .002),
}
MAX_GAP = 2 * hb.DAY


def state(target, center, t):
    values, _ = spice.spkgeo(target, t, 'J2000', center)
    return tuple(float(value) for value in values)


def survey_state(target, t):
    # FSP publishes both asteroids heliocentrically. Split off the primary's
    # reflex motion using the scene's mass ratio. CREMA supplies its own barycenter.
    if target in (PRIMARY, BARYCENTER):
        reflex = tuple(-MOON_FRACTION * x for x in state(MOON, PRIMARY, t))
        if target == PRIMARY:
            return reflex
        return tuple(a - b for a, b in zip(state(PRIMARY, SUN, t), reflex))
    return state(target, PRIMARY, t)


def bake(name, evaluate, start, end, tolerance, step=120, anchors=(), craft=False):
    def row(t):
        values = evaluate(t)
        return t, values[:3], values[3:]

    times = {start, end, *range(math.floor(start) + 1, math.ceil(end), step), *anchors}
    rows = [row(t) for t in sorted(times)]
    # Keep the exact deployment samples in both tables. Subsample the rest,
    # checking every held-out position against the final Hermite interpolation.
    keep = [(t, t) for t in anchors]
    candidates = [r for i, r in enumerate(rows) if i % 2 == 0 or r[0] in anchors or r[0] == end]
    knots = hb.decimate(candidates, tolerance * .75, hb.hermite, keep)
    if craft:
        # Refine against the source itself. A change of velocity can fall
        # inside a single sampling interval (e.g. the corners of Hera's arcs).
        def refine(left, right):
            interior = [row(left[0] + (right[0] - left[0]) * i / 16) for i in range(1, 16)]
            worst = max(interior, key=lambda r: math.dist(r[1], hb.hermite(left, right, r[0])))
            if math.dist(worst[1], hb.hermite(left, right, worst[0])) > tolerance * .75:
                if right[0] - left[0] < .001:
                    raise ValueError(f'{name}: discontinuity at {spice.etcal(left[0])}')
                yield from refine(left, worst)
                yield from refine(worst, right)
            else:
                yield left
                checks.extend(interior)

        checks = []
        knots = [k for a, b in zip(knots, knots[1:]) for k in refine(a, b)] + [knots[-1]]
        rows = sorted(rows + checks)
    error = hb.max_error(rows, knots, hb.hermite)
    if error > tolerance or max(b[0] - a[0] for a, b in zip(knots, knots[1:])) > MAX_GAP:
        raise ValueError(f'{name}: invalid spacing or position error {error * 1000:.3f} m')
    print(f'{name}: {len(knots)} knots, checked error {error * 1000:.4f} m')
    return knots


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kernels', type=Path)
    args = parser.parse_args()

    def load(kernel, target):
        path = str(args.kernels / kernel)
        spice.furnsh(path)
        start, end = spice.spkcov(path, target)
        return start, end

    def save(name, target, center, knots, gap=0):
        path = ROOT / 'assets' / 'ephem' / f'{name}.eph'
        hb.write_eph(str(path), target, center, knots, max_gap=gap)

    for kernel in ASTEROIDS:
        spice.furnsh(str(args.kernels / kernel))
    _, survey_end = load(SURVEY, HERA)
    start, approach_end = load(APPROACH, HERA)
    # Discard the short start transient in FSR 8: at 00:01:09 TDB the
    # kernel gives 1.29 km/s between two samples near 2.83 m/s.
    start = math.ceil(start) + 3
    tables = {}
    for target, (name, center, tol) in TABLES.items():
        def evaluate(t):
            return survey_state(target, t)

        knots = bake(name, evaluate, start, approach_end, tol, step=30, craft=target == HERA)
        # Only Hera changes solution here. Its two positions differ by 33 km.
        begin = spice.tparse('2026 NOV 10')[0] if target == HERA else approach_end
        survey = bake(name, evaluate, begin, survey_end, tol, craft=target == HERA)
        tables[target] = knots + (survey if target == HERA else survey[1:])
    spice.kclear()

    load(PLAN_SYSTEM, PRIMARY)
    _, hera_end = load(PLAN, HERA)
    plan_start = spice.tparse('2027 JAN 16')[0]
    releases = []
    probes = []
    for target, (name, kernel) in PROBES.items():
        start, end = load(kernel, target)
        # The MLP trajectories agree with CREMA 2.1, not Hera FLP 000007.
        if math.dist(state(target, PRIMARY, start)[:3], state(HERA, PRIMARY, start)[:3]) > 1e-5:
            raise ValueError(f'{name} does not start at Hera')
        releases.extend(start + dt for dt in (0, 60, 180, 300, 3600))
        # Both models are already deployed. Start after 3 min (7.2 m clear
        # of the origin) to avoid drawing the wings inside the carrier.
        anchors = [start + dt for dt in (180, 300, 3600)]
        knots = bake(name, lambda t: state(target, PRIMARY, t), anchors[0], end,
                     .0005, anchors=anchors, craft=True)
        probes.append((name, target, end, knots))

    for target, (name, center, tol) in TABLES.items():
        end = hera_end if target == HERA else max(p[2] for p in probes)
        anchors = releases if target == HERA else ()
        knots = bake(name, lambda t: state(target, center, t), plan_start, end, tol,
                     anchors=anchors, craft=target == HERA)
        tables[target].extend(knots)
    for target, (name, center, _) in TABLES.items():
        save(name, target, center, tables[target], MAX_GAP)
    for name, target, _, knots in probes:
        save(name + '_didymos', target, PRIMARY, knots)


if __name__ == '__main__':
    main()
