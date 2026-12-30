#!/usr/bin/env python3
"""Generate e+ e- -> hadronic jets at parton level and write the jet resolutions in the YODA format.

Runs with CPython and, about three times faster, with PyPy. Only the standard library is needed.

    pypy3 run_shower.py --mode mcatnlo --events 1000000 --seed 1 --vary 2 --output mcatnlo.yoda.gz
"""

import argparse
import random
import sys
import time

from analysis import JetRates
from event import check_event
from hard_process import QuarkPairProduction
from qcd import AlphaS
from shower import Shower

MODES = {"lo": "lo_event", "mec": "lo_event", "powheg": "powheg_event", "mcatnlo": "mcatnlo_event"}


def parse_arguments(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mode", choices=MODES, default="lo", help="lo: pure shower, mec: matrix-element correction")
    parser.add_argument("--events", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--mur2", type=float, default=1.0, help="factor on the argument of alpha_s in the shower")
    parser.add_argument("--vary", type=float, default=None, help="on-the-fly weights for the factors 1/VARY and VARY")
    parser.add_argument("--headroom", type=float, default=1.0, help="factor on the overestimate of alpha_s")
    parser.add_argument("--energy", type=float, default=91.2, help="center-of-mass energy in GeV")
    parser.add_argument("--t0", type=float, default=1.0, help="cutoff in GeV^2")
    parser.add_argument("--alpha-s", type=float, default=0.118, help="alpha_s(m_Z)")
    parser.add_argument("--loops", type=int, choices=(0, 1, 2), default=2, help="running of alpha_s, 0 for a constant")
    parser.add_argument("--h-fraction", type=float, default=0.25, help="fraction of H events generated in mcatnlo")
    parser.add_argument("--output", default=None, help="file name, default MODE.yoda.gz")
    return parser.parse_args(argv)


def generate(args):
    """Run the generator and return the filled analysis."""
    rng = random.Random(args.seed)
    alpha_s = AlphaS(args.alpha_s, loops=args.loops)
    process = QuarkPairProduction(alpha_s, args.energy, rng, args.h_fraction)
    variations = (1 / args.vary, args.vary) if args.vary else ()
    shower = Shower(alpha_s, args.t0, rng, args.mur2, variations, args.mode in ("mec", "powheg"), args.headroom)
    analysis, hard_event = JetRates(variations), getattr(process, MODES[args.mode])
    for _ in range(args.events):
        event = hard_event()
        scales = shower.run(event.partons, event.t_start, event.last_color)
        if not check_event(event.partons, args.energy):
            raise RuntimeError(f"conservation laws violated in {event.partons}")
        analysis.fill(event, scales, shower.weights)
    return analysis


def main(argv=None):
    args = parse_arguments(argv)
    start = time.time()
    analysis = generate(args)
    analysis.write(args.output or f"{args.mode}.yoda.gz")
    sigma, sigma2, n = analysis.cross_section[""].sums
    error = max(0.0, sigma2 / n - (sigma / n) ** 2) ** 0.5 / n**0.5
    print(f"{args.mode}: {n} events in {time.time() - start:.0f} s, cross section {sigma / n:.1f} +- {error:.1f} pb",
          file=sys.stderr)


if __name__ == "__main__":
    main()
