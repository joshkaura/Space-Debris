import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from sgp4.api import SatrecArray, jday

from . import sgp
from .celestrak import GROUPS, fetch_gp

R_E_KM = 6378.135
BG = "#05070d"
COLOURS = {"fengyun-1c": "#ff8a2a", "cosmos-2251": "#33d6ff", "iridium-33": "#ff4fd8"}
LABELS = {"fengyun-1c": "Fengyun-1C", "cosmos-2251": "Cosmos 2251", "iridium-33": "Iridium 33"}


def cloud_positions():
    """TEME positions (km) of every cached object, all propagated to the newest element epoch."""
    sets = {k: fetch_gp(group=g) for k, g in GROUPS.items()}
    when = max(np.datetime64(r["EPOCH"], "us") for recs in sets.values() for r in recs)
    t = when.astype(object)
    jd, fr = jday(t.year, t.month, t.day, t.hour, t.minute, t.second + t.microsecond / 1e6)
    pos, epochs = {}, []
    for k, recs in sets.items():
        err, r, _ = SatrecArray([sgp.satrec(x) for x in recs]).sgp4(np.array([jd]), np.array([fr]))
        ok = (err[:, 0] == 0) & (np.linalg.norm(r[:, 0], axis=1) > R_E_KM + 120)
        pos[k] = r[ok, 0]
        epochs += [x["EPOCH"][:10] for x in recs]
    return pos, when, (min(epochs), max(epochs)), (jd, fr)


def sun_direction(jd):
    n = jd - 2451545.0
    L = 280.460 + 0.9856474 * n
    g = math.radians(357.528 + 0.9856003 * n)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g))
    eps = math.radians(23.439 - 4e-7 * n)
    return np.array([math.cos(lam), math.cos(eps) * math.sin(lam), math.sin(eps) * math.sin(lam)])


def camera_basis(azim, elev):
    a, e = math.radians(azim), math.radians(elev)
    cam = np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])
    right = np.cross([0, 0, 1], cam)
    right /= np.linalg.norm(right)
    up = np.cross(cam, right)
    return right, up, cam


def earth_image(right, up, cam, sun, n=500):
    g = np.linspace(-1, 1, n)
    x, y = np.meshgrid(g, -g)
    r2 = x**2 + y**2
    inside = r2 <= 1
    z = np.sqrt(np.clip(1 - r2, 0, 1))
    lit = np.clip(x * (sun @ right) + y * (sun @ up) + z * (sun @ cam), 0, 1)
    lit = lit ** 0.6
    rim = (1 - z) ** 3
    day = np.array([0.07, 0.20, 0.45])
    night = np.array([0.02, 0.035, 0.07])
    rgb = night + (day - night) * lit[..., None] + rim[..., None] * np.array([0.18, 0.4, 0.9]) * (0.25 + 0.75 * lit[..., None])
    rgba = np.dstack([np.clip(rgb, 0, 1), inside.astype(float)])
    return rgba


def graticule(right, up, cam, step=30, n=181):
    segs = []
    s = np.linspace(0, 2 * np.pi, n)
    for lat in range(-60, 61, step):
        la = math.radians(lat)
        segs.append(np.column_stack([np.cos(la) * np.cos(s), np.cos(la) * np.sin(s), np.full_like(s, math.sin(la))]))
    la = np.linspace(-np.pi / 2, np.pi / 2, n)
    for lon in range(0, 360, step):
        lo = math.radians(lon)
        segs.append(np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]))
    out = []
    for p in segs:
        d = p @ cam
        xy = np.column_stack([p @ right, p @ up])
        xy[d < 0] = np.nan
        out.append(xy)
    return out


def draw_frame(pos, azim, elev, jd, label_lines, px=800):
    right, up, cam = camera_basis(azim, elev)
    sun = sun_direction(jd)
    fig = plt.figure(figsize=(px / 100, px / 100), dpi=100, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1], facecolor=BG)
    lim = 1.5
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.axis("off")
    sc = max(px / 1000, 0.8) ** 2
    layers = []
    for k, p in pos.items():
        q = p / R_E_KM
        x, y, d = q @ right, q @ up, q @ cam
        hidden = (d < 0) & (x**2 + y**2 < 1)
        layers.append((k, x[~hidden], y[~hidden], d[~hidden]))
    for k, x, y, d in layers:
        behind = d < 0
        ax.scatter(x[behind], y[behind], s=30 * sc, color=COLOURS[k], alpha=0.06, lw=0, zorder=1)
        ax.scatter(x[behind], y[behind], s=3.2 * sc, color=COLOURS[k], alpha=0.6, lw=0, zorder=1)
    ax.imshow(earth_image(right, up, cam, sun, n=int(px * 0.7)), extent=[-1, 1, -1, 1], zorder=2, interpolation="bilinear")
    for xy in graticule(right, up, cam):
        ax.plot(xy[:, 0], xy[:, 1], color="#8fb4ff", lw=0.35, alpha=0.18, zorder=3)
    for k, x, y, d in layers:
        front = d >= 0
        ax.scatter(x[front], y[front], s=34 * sc, color=COLOURS[k], alpha=0.08, lw=0, zorder=4)
        ax.scatter(x[front], y[front], s=4.2 * sc, color=COLOURS[k], alpha=0.95, lw=0, zorder=4)
    for i, (text, colour) in enumerate(label_lines):
        ax.text(-1.44, -1.05 - 0.095 * i, text, color=colour, fontsize=px / 75, family="DejaVu Sans", va="top", zorder=5)
    fig.canvas.draw()
    img = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    return img


def labels(pos, when, span):
    lines = [(f"{LABELS[k]}: {len(p):,} objects", COLOURS[k]) for k, p in pos.items()]
    lines.append((f"SGP4 positions at {str(when)[:16].replace('T', ' ')} UTC", "#9aa3b5"))
    lines.append((f"CelesTrak elements dated {span[0]} to {span[1]}", "#9aa3b5"))
    return lines


def render(still="assets/debris_clouds.png", gif="assets/debris_clouds.gif", frames=60, gif_px=520, mp4=None):
    pos, when, span, (jd, fr) = cloud_positions()
    jd_t = jd + fr
    lab = labels(pos, when, span)
    Image.fromarray(draw_frame(pos, 215, 24, jd_t, lab, px=1800)).save(still, optimize=True)
    imgs = []
    for k in range(frames):
        phase = 2 * math.pi * k / frames
        img = draw_frame(pos, 215 + 360 * k / frames, 22 + 12 * math.sin(phase), jd_t, lab, px=gif_px)
        imgs.append(Image.fromarray(img))
    pal = [im.quantize(colors=40, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for im in imgs[:1]]
    quant = [im.quantize(colors=40, palette=pal[0], dither=Image.Dither.NONE) for im in imgs]
    quant[0].save(gif, save_all=True, append_images=quant[1:], duration=60, loop=0, optimize=True, disposal=1)
    if mp4:
        import subprocess

        big = [draw_frame(pos, 215 + 360 * k / frames, 22 + 12 * math.sin(2 * math.pi * k / frames), jd_t, lab, px=1080) for k in range(frames)]
        proc = subprocess.Popen(
            ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", "1080x1080", "-r", "30", "-i", "-",
             "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", mp4], stdin=subprocess.PIPE)
        for _ in range(3):
            for f in big:
                proc.stdin.write(f.tobytes())
        proc.stdin.close()
        proc.wait()
    return pos
