import argparse
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "4")


def fetch(args):
    from . import celestrak

    for name, group in celestrak.GROUPS.items():
        recs = celestrak.fetch_gp(group=group, refresh=args.refresh)
        epochs = sorted(r["EPOCH"] for r in recs)
        print(f"{name}: {len(recs)} objects, element epochs {epochs[0][:10]} to {epochs[-1][:10]} (cached in data/cache)")
        time.sleep(1)


def render(args):
    from . import render as r

    r.render(frames=args.frames, mp4=args.mp4)
    print("wrote assets/debris_clouds.png and assets/debris_clouds.gif")


def atmosphere(args):
    from . import figures

    figures.density_figure()


def compare(args):
    from . import figures

    figures.compare_figure()


def decay(args):
    import json

    from . import compare as c
    from . import figures

    rows = c.decay_check()
    json.dump(rows, open("data/decay_rows.json", "w"), default=float)
    summarise(rows)
    figures.decay_figure()


def summarise(rows):
    import numpy as np

    print(f"{'id':>6} {'name':22s} {'first epoch':11s} {'decay':10s} {'actual d':>8} {'B*-B':>7} {'pred d':>7} {'ndot-B':>7} {'pred d':>7}")
    for r in rows:
        f = lambda v: "none" if v is None else f"{v:7.0f}"
        print(f"{r['id']:>6} {r['name'][:22]:22s} {r['epoch']:11s} {r['decay']:10s} {r['actual_days']:8.0f} {r['bstar_B']:7.4f} {f(r['bstar_pred'])} {r['ndot_B']:7.4f} {f(r['ndot_pred'])}")
    for label in ("bstar", "ndot"):
        usable = [r for r in rows if r[label + "_B"] > 0]
        ok = [r for r in usable if r[label + "_pred"]]
        ratio = np.array([r[label + "_pred"] / r["actual_days"] for r in ok])
        print(f"{label}: {len(usable)}/{len(rows)} have a positive B; {len(ok)} of those decay inside the 1,000-day horizon; "
              f"predicted/actual median {np.median(ratio):.2f}; within a factor 2: {int(np.sum((ratio > 0.5) & (ratio < 2)))} of {len(usable)}; "
              f"within 25%: {int(np.sum(abs(ratio - 1) < 0.25))}")


def main():
    p = argparse.ArgumentParser(prog="debris", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("fetch", help="download the three debris clouds from CelesTrak (cached for 2 hours)")
    s.add_argument("--refresh", action="store_true", help="download again if the cached file is over 2 hours old")
    s.set_defaults(fn=fetch)
    s = sub.add_parser("render", help="draw the 3D debris-cloud still and GIF from the cached elements")
    s.add_argument("--frames", type=int, default=60)
    s.add_argument("--mp4", help="also write an MP4 to this path (needs ffmpeg)")
    s.set_defaults(fn=render)
    sub.add_parser("atmosphere", help="density fits against the coursework table and MSIS").set_defaults(fn=atmosphere)
    sub.add_parser("compare", help="my RK4 integrator against SGP4 for three real objects").set_defaults(fn=compare)
    sub.add_parser("decay", help="drag-driven decay estimates against SATCAT decay dates").set_defaults(fn=decay)
    args = p.parse_args()
    args.fn(args)
