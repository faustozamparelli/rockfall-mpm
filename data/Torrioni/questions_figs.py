"""Schematic copies of the Torrioni slice used to discuss open questions with the geologists."""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

DATA = sys.argv[1]
OUT = sys.argv[2]

def load(name):
    return np.loadtxt(f"{DATA}/{name}", skiprows=1)

dom = load("domain.txt")
ltop = load("layer_top.txt")
lbot = load("layer_bottom.txt")  # already ordered right to left
fr = [load(f"fracture_torrione{i}-{i+1}.txt") for i in range(1, 5)]

C_CONG = "#ecd08e"; C_CONG_W = "#f6ecd0"; C_SHALE = "#4c78a8"; C_ESI = "#b279a2"
C_DEB = "#6aa84f"; C_FR = "#c0392b"; C_EDGE = "#4a4033"
XMIN, XMAX, ZBOT = dom[:, 0].min(), 150.0, -200.0

def ztop(x):  # contact conglomerate / shale (top of the shale layer)
    return np.interp(x, ltop[:, 0], ltop[:, 1])

# upper surface of the slice = boundary points not on the bottom / right edge
surf = dom[3:][::-1]  # boundary order: bottom-left, bottom-right, top-right, then the surface right to left
srt = surf[np.argsort(surf[:, 0])]
def zsurf(x):  # only used on the lower slope and at the ends, where the surface is a graph
    return np.interp(x, srt[:, 0], srt[:, 1])
# x where the shale contact meets the slope (toe of the cliff)
xs = np.linspace(XMIN, XMAX, 4000)
x_out = xs[np.argmax(zsurf(xs) > ztop(xs))]

def base_ax(ax, zbot=ZBOT, title=None):
    ax.set_aspect("equal"); ax.set_xlim(XMIN - 8, XMAX + 8); ax.set_ylim(zbot - 8, 90)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    if title: ax.set_title(title, fontsize=10, loc="left")
    ax.text(XMIN, 80, "S", fontsize=9, fontweight="bold"); ax.text(XMAX - 6, 82, "N", fontsize=9, fontweight="bold")

def domain_patch(zbot=ZBOT):
    pts = np.vstack([[surf[0, 0], zbot], surf, [XMAX, zbot]])
    return Polygon(pts, closed=True)

def fill(ax, pts, color, clip, **kw):
    p = Polygon(pts, closed=True, facecolor=color, edgecolor="none", **kw)
    ax.add_patch(p); p.set_clip_path(clip)
    return p

def band(x, zup, zlo):
    return np.vstack([np.c_[x, zup], np.c_[x[::-1], zlo[::-1]]])

def outline(ax, clip):
    ax.add_patch(Polygon(clip.get_xy(), closed=True, fill=False, edgecolor=C_EDGE, lw=0.8))

def fractures(ax, color=C_FR, lw=1.8):
    for f in fr: ax.plot(f[:, 0], f[:, 1], color=color, lw=lw, solid_capstyle="round")

def draw_model(ax, model, title):
    """model: 'current', 'm1_esino', 'm1', 'm2'."""
    zbot = -300.0 if model == "m2" else ZBOT
    base_ax(ax, zbot, title)
    clip = domain_patch(zbot); ax.add_patch(clip); clip.set_visible(False)
    xx = np.linspace(XMIN - 20, XMAX + 20, 600)
    if model == "current":
        fill(ax, band(xx, np.full_like(xx, 200), np.full_like(xx, zbot - 50)), C_CONG, clip)
        fill(ax, np.vstack([ltop, lbot]), C_SHALE, clip)
    else:
        # conglomerate above the shale contact, argillite (shale) below, down to the bottom
        fill(ax, band(xx, np.full_like(xx, 200), ztop(xx)), C_CONG, clip)
        z_arg_bot = ztop(xx) - 100.0 if model == "m2" else np.full_like(xx, zbot - 50)
        fill(ax, band(xx, ztop(xx), z_arg_bot), C_SHALE, clip)
        if model == "m2":
            fill(ax, band(xx, z_arg_bot, np.full_like(xx, zbot - 50)), C_ESI, clip)
            ax.plot([XMIN, XMAX], [ZBOT, ZBOT], ls="--", color="k", lw=0.9)
            ax.text(XMIN + 4, ZBOT - 12, "current bottom", fontsize=7, ha="left")
            ax.annotate("", xy=(100, ztop(100) - 100), xytext=(100, ztop(100)),
                        arrowprops=dict(arrowstyle="<->", lw=0.8))
            ax.text(104, ztop(100) - 55, "100 m", fontsize=7)
        # slope debris, max 10 m thick, on the slope below the cliff toe
        xd = np.linspace(XMIN, x_out, 200)
        fill(ax, band(xd, zsurf(xd) + 1, zsurf(xd) - 10), C_DEB, clip)
        if model == "m1_esino":
            for x0, x1 in [(XMIN - 5, XMIN + 30), (XMAX - 30, XMAX + 5)]:
                p = fill(ax, [[x0, 200], [x1, 200], [x1, zbot - 50], [x0, zbot - 50]], C_ESI, clip,
                         hatch="///", alpha=0.9)
                ax.text(0.5 * (x0 + x1), zbot + 30, "?", fontsize=14, ha="center", fontweight="bold")
    outline(ax, clip); fractures(ax, lw=1.3)

def legend(fig, items, **kw):
    h = [Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="k", lw=0.4, hatch=ht) for _, c, ht in items]
    fig.legend(h, [l for l, _, _ in items], frameon=False, fontsize=8, **kw)

# ---------------------------------------------------------------- geometry scenarios
fig, axs = plt.subplots(2, 2, figsize=(10, 7.4), gridspec_kw=dict(hspace=0.12, wspace=0.04))
draw_model(axs[0, 0], "current", "(a) current setup")
draw_model(axs[0, 1], "m1_esino", "(b) model 1, as in the e-mail (Esino N and S)")
draw_model(axs[1, 0], "m1", "(c) model 1 without Esino")
draw_model(axs[1, 1], "m2", "(d) model 2: argillite 100 m, Esino below")
legend(fig, [("Rialba conglomerate", C_CONG, None), ("San Giovanni Bianco shale (argillite)", C_SHALE, None),
             ("slope debris (max 10 m)", C_DEB, None), ("Esino limestone", C_ESI, None)],
       loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.02))
fig.savefig(f"{OUT}/torrioni_q_geometry.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- cementation
fig, ax = plt.subplots(figsize=(7.5, 5.2))
base_ax(ax)
clip = domain_patch(); ax.add_patch(clip); clip.set_visible(False)
xx = np.linspace(XMIN - 20, XMAX + 20, 600)
fill(ax, band(xx, np.full_like(xx, 200), np.full_like(xx, ZBOT - 50)), C_CONG, clip)
fill(ax, np.vstack([ltop, lbot]), C_SHALE, clip)
hk = dict(facecolor=C_CONG_W, edgecolor="#8a6d2b", hatch="....", lw=0.8)
# A: lower section of tower 1, at the cliff face just above the shale ("poorly cemented area" of Arosio et al.)
xa = np.linspace(x_out, -88, 50)
pa = Polygon(band(xa, np.full_like(xa, -55), ztop(xa)), closed=True, **hk); ax.add_patch(pa); pa.set_clip_path(clip)
ax.text(-104, -75, "A", fontsize=12, fontweight="bold", ha="center")
# B: infill of fracture F1 (4 m wide at its base, filled with weakly cemented blocks)
f1 = fr[0]; nrm = np.c_[np.gradient(f1[:, 1]), -np.gradient(f1[:, 0])]
nrm /= np.linalg.norm(nrm, axis=1)[:, None]; low = f1[:, 1] < -45
pb = Polygon(np.vstack([f1[low] + 3 * nrm[low], (f1[low] - 3 * nrm[low])[::-1]]), closed=True, **hk)
ax.add_patch(pb)
ax.text(-58, -70, "B", fontsize=12, fontweight="bold")
# C: band just above the shale contact (cave roof: weakly cemented conglomerate over the shale)
xc = np.linspace(x_out, XMAX, 200)
pc = Polygon(band(xc, ztop(xc) + 12, ztop(xc)), closed=True, **hk); ax.add_patch(pc); pc.set_clip_path(clip)
ax.text(40, ztop(40) + 15, "C", fontsize=12, fontweight="bold")
outline(ax, clip); fractures(ax)
ax.text(60, -160, "well cemented\nRialba conglomerate", fontsize=8, style="italic", color=C_EDGE, ha="center")
legend(fig, [("well cemented conglomerate", C_CONG, None), ("weakly cemented conglomerate (?)", C_CONG_W, "...."),
             ("San Giovanni Bianco shale", C_SHALE, None)], loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.04))
fig.savefig(f"{OUT}/torrioni_q_cementation.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- damage along the fractures
fig, ax = plt.subplots(figsize=(5.6, 4.2))
ax.set_aspect("equal"); ax.set_xlim(-110, 100); ax.set_ylim(-110, 70)
ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
clip = domain_patch(); ax.add_patch(clip); clip.set_visible(False)
fill(ax, band(xx, np.full_like(xx, 200), np.full_like(xx, ZBOT - 50)), C_CONG, clip)
fill(ax, np.vstack([ltop, lbot]), C_SHALE, clip); outline(ax, clip)
cmap = LinearSegmentedColormap.from_list("dmg", ["#7f1d1d", "#e88f6c", "#f3e6d0"])
for i, f in enumerate(fr):
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(f, axis=0), axis=1))]; s /= s[-1]
    for k in range(len(f) - 1):
        ax.plot(f[k:k + 2, 0], f[k:k + 2, 1], color=cmap(s[k]), lw=3.2, solid_capstyle="round")
    ax.text(f[0, 0] + 2, f[0, 1] + 5, f"F{i+1}", fontsize=8, ha="center")
f1 = fr[0]
ax.annotate("$s=0$ (top)", xy=f1[0], xytext=(f1[0, 0] - 36, f1[0, 1] + 6), fontsize=8,
            arrowprops=dict(arrowstyle="->", lw=0.7))
ax.annotate("$s=1$ (tip)", xy=f1[-1], xytext=(f1[-1, 0] + 15, f1[-1, 1] + 8), fontsize=8,
            arrowprops=dict(arrowstyle="->", lw=0.7))
fig.savefig(f"{OUT}/torrioni_q_damage.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("x_out =", x_out)
