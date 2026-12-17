"""Bake the Mio science planning orbit, not a reconstruction of separation.

Download the JLP file from the ESA BepiColombo SPICE archive (assets/ephem/SOURCES.md).
With SpiceyPy installed, run python tools/bake/mio_bake.py <kernel-directory>.
"""

import argparse
import math
from pathlib import Path

import spiceypy as spice

import horizons_bake as hb

KERNEL = 'bc_mmo_jlp_20261209_20271210_v01.bsp'
MIO, MERCURY = -68, 199
GM = 22031.868551


def sample(t):
    state, _ = spice.spkgeo(MIO, t, 'J2000', MERCURY)
    return t, tuple(map(float, state[:3])), tuple(map(float, state[3:]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kernels', type=Path)
    kernel = str(parser.parse_args().kernels / KERNEL)
    spice.furnsh(kernel)
    start, end = spice.spkcov(kernel, MIO)
    # Keep the original phase and both endpoints. The first point is already
    # thousands of km from the reconstructed MPO, so never join the two arcs.
    rows = [sample(start + dt) for dt in range(0, math.floor(end - start), 600)]
    rows.append(sample(end))
    interp = hb.make_interp(GM)
    knots = hb.decimate(rows, 1.5, interp)
    checks = (sample(start + dt) for dt in range(0, math.floor(end - start), 60))
    error = hb.max_error(checks, knots, interp)
    if error > 2.0:
        raise ValueError(f'Mio interpolation error {error} km exceeds 2 km')
    output = Path(__file__).resolve().parents[2] / 'assets/ephem/bepi_mio.eph'
    hb.write_eph(output, MIO, MERCURY, knots, GM)
    print(f'{output}: {len(knots)} knots, max error {error:.3f} km at 60 s spacing')


if __name__ == '__main__':
    main()
