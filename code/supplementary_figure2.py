#!/usr/bin/env python3
"""Supplementary Figure 2: the links between the samples of Nielsen 2014 and Li 2014, and why they are not used.

    python3 -I supplementary_figure2.py LINKS.json NIELSEN_LI.json ROWS_V4.json OUTPUT_PREFIX      # writes OUTPUT_PREFIX.png (600 dpi) and .pdf

LINKS.json is the output of nielsen_li_links.py, NIELSEN_LI.json that of nielsen_li_overlap.py (Supplementary Note 1), ROWS_V4.json the donors of the 7 cohorts kept (data/donors.json).
In this figure a donor has two or more stool samples counting both cohorts; the 78 Nielsen and 7 Li donors of the analysis are those with two or more in one cohort.
A, the donors of the two cohorts, matched by subject identifier: those with samples in one cohort only (and their stool samples) and the 44 with samples in both, by their number of samples in each
   (a drawing, the areas are not to scale); an arrow and a bracket lead from the 35 donors with two Nielsen samples to panel C, which is drawn from them.
B, rank, among the 291,881 runs of the HGM set, of the sample of the other cohort with the same subject identifier, when a Nielsen sample queries the index (one query for each of the 44 identifiers)
   and when a Li sample queries it (the 45 Li samples of these identifiers).
C, similarity to the Nielsen query of the nearest run of other people, of the donor's other sample in Nielsen and of the Li sample of the same donor (the 35 donors with two Nielsen samples).
D, Bray-Curtis dissimilarity between species profiles. E, share of donors whose other sample is first, as counted and with the donors merged. F, what outranks the other sample of the Nielsen donors.
Panel letters only (the conventions are in the caption). Nielsen is blue, Li red and the two cohorts together purple; a light shade is another person, grey a run of other people or outside the two cohorts.
"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, PathPatch, Rectangle
from matplotlib.path import Path
from matplotlib.transforms import blended_transform_factory

LINKS, NL, ROWS, PREFIX = sys.argv[1:5]
L = json.load(open(LINKS)); nl = json.load(open(NL)); kept = json.load(open(ROWS))
INK, INK2, INK3, RULE, GUIDE, GREY = "#1B2227", "#3F4A52", "#6B777F", "#C9D0D4", "#E3E7EA", "#9AA5AC"
NIEL, NIEL_M, NIEL_T = "#2F5F96", "#A6BEDD", "#D9E5F3"                    # Nielsen: the same person, another person, the area of panel A
LI, LI_M, LI_T = "#C8553D", "#E7ADA0", "#F5DDD5"                          # Li
BOTH, BOTH_M = "#6F4A7E", "#C3AECB"                                       # the two cohorts together
import os
from matplotlib import font_manager
FONTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "fonts")                  # Liberation Sans shipped with the package (licences in fonts/), so that the drawing does not depend on the machine
font_manager.fontManager.ttflist = [f for f in font_manager.fontManager.ttflist if f.name != "Liberation Sans"]
for fn in sorted(os.listdir(FONTS)):
    if fn.lower().endswith(".ttf"):
        font_manager.fontManager.addfont(os.path.join(FONTS, fn))
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42})
W, H = 7.2, 6.23
COL1, COL2 = 0.73, 4.75                    # left edge of the plots of the two columns, in inches
fig = plt.figure(figsize=(W, H), dpi=300)


def ax_in(x0, y0, w, h):
    ax = fig.add_axes((x0 / W, y0 / H, w / W, h / H))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK3)
    ax.tick_params(length=2.5, width=0.5, color=INK3, labelcolor=INK2, labelsize=6.3)
    return ax


def letter(x, y, text):
    fig.text(x / W, y / H, text, fontsize=10, fontweight="bold", color=INK, ha="left", va="bottom")


def guides(ax, axis):
    ax.grid(axis=axis, color=GUIDE, linewidth=0.45, zorder=0)
    ax.set_axisbelow(True)


def classes(ranks, n):
    rk = [x for x in ranks if x is not None]
    return [sum(x == 1 for x in rk), sum(2 <= x <= 10 for x in rk), sum(11 <= x <= 100 for x in rk), n - sum(x <= 100 for x in rk)]


rng = np.random.default_rng(11)
F, R, FS, I = L["forward"], L["reverse"], L["forward_shared"], L["identifiers"]
# the shared identifiers by their stool samples in Nielsen and in Li, in the order drawn: [samples in Nielsen, samples in Li, identifiers]
SH = sorted(I["shared_by_samples"], key=lambda r: {(2, 1): 0, (1, 2): 1, (1, 1): 2}[(r[0], r[1])])
assert sum(k for a, b, k in SH) == I["shared"] == FS["queries"] and SH[0][2] == FS["donors"] == F["with_li_sample"], "one Nielsen query for each shared identifier, those of the donors with two Nielsen samples first"
assert sum(b * k for a, b, k in SH) == R["queries"], "one Li query for each Li sample of a shared identifier"

# ------------------------------------------------------------------ A: the donors of Nielsen and of Li, and the 44 with samples in both cohorts (a drawing, not to scale)
ONE = I["one_cohort_two_samples"]
ax_a = fig.add_axes((0.08 / W, 4.23 / H, 3.0 / W, 2.09 / H)); ax_a.set_axis_off()
ax_a.set_xlim(4.15, 7.15); ax_a.set_ylim(0.02, 2.11)                 # data units are inches, so that the circles are round
RAD, CX, YC = 0.475, 5.68, 1.255
dist = 2 * RAD - 0.40                                              # a shared area 0.4 inch wide
X1, X2 = CX - dist / 2, CX + dist / 2
c1 = ax_a.add_patch(Circle((X1, YC), RAD, facecolor=NIEL_T, edgecolor="none", zorder=1))
ax_a.add_patch(Circle((X2, YC), RAD, facecolor=LI_T, edgecolor="none", zorder=1))
lens = ax_a.add_patch(Circle((X2, YC), RAD, facecolor=BOTH, edgecolor="none", zorder=2)); lens.set_clip_path(c1)
ax_a.add_patch(Circle((X1, YC), RAD, fill=False, edgecolor=NIEL, linewidth=1.0, zorder=3))
ax_a.add_patch(Circle((X2, YC), RAD, fill=False, edgecolor=LI, linewidth=1.0, zorder=3))
ax_a.text(CX - RAD, YC + 0.075, str(ONE["nielsen"]), ha="center", va="center", fontsize=7.5, color=INK, zorder=4)
ax_a.text(CX, YC, str(I["shared"]), ha="center", va="center", fontsize=8.5, fontweight="bold", color="white", zorder=4)
ax_a.text(CX + RAD, YC + 0.075, str(ONE["li"]), ha="center", va="center", fontsize=7.5, color=INK, zorder=4)
for x, key in ((CX - RAD, "nielsen_samples"), (CX + RAD, "li_samples")):
    ax_a.text(x, YC - 0.075, f"({ONE[key]} samples)", ha="center", va="center", fontsize=5.5, color=INK, zorder=4)
for x, ha, name, n, col in ((CX - 0.07, "right", "Nielsen", ONE["nielsen"] + I["shared"], NIEL), (CX + 0.07, "left", "Li", ONE["li"] + I["shared"], LI)):
    ax_a.text(x, 1.85, f"Donors in {name} ({n})", ha=ha, va="center", fontsize=6.5, color=col)      # two or more samples counting both cohorts (said in the caption)
# the donors of both cohorts, by their number of samples in each
ax_a.plot([CX, CX], [YC - np.sqrt(RAD ** 2 - (dist / 2) ** 2) - 0.015, 0.76], color=BOTH, lw=0.8, zorder=2)
ax_a.text(CX, 0.69, f"{I['shared']} donors with samples in both cohorts", ha="center", va="center", fontsize=6.2, color=BOTH)
cols = [5.30, 5.95, 6.68]
y_cnt, y_n, y_l = 0.53, 0.37, 0.21
for x, (a, b, k) in zip(cols, SH):
    head = f"{k} donor{'s' if k > 1 else ''}" if max(a, b) >= 2 else f"{k} same identifier"      # the last column: one sample in each cohort
    ax_a.text(x, y_cnt, head, ha="center", va="center", fontsize=6.4, color=INK, zorder=3)
    ax_a.scatter([x + 0.095 * (i - (a - 1) / 2) for i in range(a)], [y_n] * a, s=16, color=NIEL, linewidths=0, zorder=3)
    ax_a.scatter([x + 0.095 * (i - (b - 1) / 2) for i in range(b)], [y_l] * b, s=16, color=LI, linewidths=0, zorder=3)
for y, lab, col in ((y_n, "Samples in Nielsen", NIEL), (y_l, "Samples in Li", LI)):
    ax_a.text(cols[0] - 0.24, y, lab, ha="right", va="center", fontsize=6.0, color=col)
letter(0.08, 6.05, "A")

# ------------------------------------------------------------------ B: rank of the sample of the same identifier in the other cohort
facets = [(f"{FS['queries']} Nielsen queries", " + ".join(str(k) for a, b, k in SH), "rank of the Li sample", LI, classes(FS["ranks"], FS["queries"]), FS["queries"]),
          (f"{R['queries']} Li queries", " + ".join(str(b * k) for a, b, k in SH), "rank of the Nielsen sample", NIEL, classes(R["ranks"], R["queries"]), R["queries"])]
ys_b = [3, 2, 1, 0]
fw, gap = 1.02, 0.21
for j, (head, parts, what, col, counts, n) in enumerate(facets):       # the sample looked for is in the colour of its cohort; `parts` are the three columns of A
    ax_b = ax_in(COL2 + j * (fw + gap), 4.65, fw, 1.1)
    ax_b.barh(ys_b, [100 * v / n for v in counts], height=0.64, color=col, linewidth=0, zorder=2)
    for y, v in zip(ys_b, counts):
        if y == 3:
            ax_b.text(100 * v / n - 3, y, f"{v} of {n}", ha="right", va="center", fontsize=6.0, fontweight="bold", color="white", zorder=3)
        else:
            ax_b.text(100 * v / n + 3, y, str(v), ha="left", va="center", fontsize=6.0, color=INK2, zorder=3)
    ax_b.set_xlim(0, 112); ax_b.set_ylim(-0.55, 3.55); ax_b.set_xticks([0, 20, 40, 60, 80, 100])
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels(["Rank 1", "Rank 2 to 10", "Rank 11 to 100", "Beyond 100\nor not found"] if j == 0 else [""] * 4, fontsize=6.3, color=INK)
    ax_b.tick_params(axis="y", length=0)
    guides(ax_b, "x")
    fig.text((COL2 + j * (fw + gap)) / W, 6.06 / H, head, fontsize=6.3, color=INK, ha="left", va="bottom")
    fig.text((COL2 + j * (fw + gap)) / W, 5.93 / H, parts, fontsize=6.3, color=INK, ha="left", va="bottom")
    fig.text((COL2 + j * (fw + gap)) / W, 5.80 / H, what, fontsize=6.3, color=col, ha="left", va="bottom")
fig.text((COL2 + fw + gap / 2) / W, 4.35 / H, "Share of the queries (%)", fontsize=6.6, color=INK, ha="center", va="bottom")
letter(3.1, 6.05, "B")

# ------------------------------------------------------------------ C: similarity to the Nielsen query (the 35 donors with two Nielsen samples and one in Li)
ax_c = ax_in(COL1, 2.52, 2.25, 1.45)
bi = np.array(F["best_imp"], float); wp = np.array(F["within_p"], float); cp = np.array([np.nan if v is None else v for v in F["p"]], float)
jit = [rng.uniform(-0.12, 0.12, len(v)) for v in (bi, wp, cp)]
for a, b, ja, jb in zip(wp, cp, jit[1], jit[2]):
    if not np.isnan(b):
        ax_c.plot([1 + ja, 2 + jb], [a, b], color=RULE, lw=0.5, zorder=1)
for x, v, col in ((0, bi, GREY), (1, wp, NIEL), (2, cp, LI)):
    ax_c.scatter(x + jit[x], v, s=6, color=col, alpha=0.75, linewidths=0, zorder=3)
    m = np.nanmedian(v); ax_c.plot([x - 0.3, x + 0.3], [m, m], color=INK, lw=1.4, solid_capstyle="butt", zorder=4)
ax_c.set_xlim(-0.5, 2.5); ax_c.set_ylim(0, 0.72); ax_c.set_xticks([0, 1, 2]); ax_c.set_xticklabels(["Nearest run of\nother people", "Own other\nsample (Nielsen)", "Same donor\n(Li)"], fontsize=6.0)
ax_c.set_ylabel("Similarity to the Nielsen query", fontsize=6.6, color=INK, labelpad=2)
guides(ax_c, "y")
letter(0.08, 4.09, "C")
# a curly bracket over the whole of C, and an arrow to it from the first column of A (all in inches)
tip_x, tail_y = ax_a.transData.transform((cols[0], y_l - 0.075)) / fig.dpi
pos = ax_c.get_position()
x_left, x_right, y_end, height = 0.38, pos.x1 * W, pos.y1 * H + 0.045, 0.12          # ends of the bracket just above C, its point towards A
mid, r = y_end + height / 2, height / 2
verts = [(x_left, y_end), (x_left, mid), (x_left + r, mid), (tip_x - r, mid), (tip_x, mid), (tip_x, y_end + height),
         (tip_x, mid), (tip_x + r, mid), (x_right - r, mid), (x_right, mid), (x_right, y_end)]
codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3]
fig.add_artist(PathPatch(Path(verts, codes), transform=fig.dpi_scale_trans, fill=False, edgecolor=BOTH, linewidth=1.0, zorder=5))
fig.add_artist(FancyArrowPatch((tip_x, tail_y), (tip_x, y_end + height + 0.005), transform=fig.dpi_scale_trans, arrowstyle="-|>", mutation_scale=7, linewidth=1.0, color=BOTH, zorder=5, shrinkA=0, shrinkB=0))

# ------------------------------------------------------------------ D: species profiles
ax_d = ax_in(COL2, 2.52, 2.25, 1.5)
G = L["species"]["bc_groups"]
rows_d = [("Same identifier,\nNielsen and Li (80 pairs)", "dots", G["matched"], BOTH), ("Same donor, two\nNielsen samples (78 pairs)", "dots", G["within_same"], NIEL),
          ("Other pairs,\nNielsen and Li", "box", G["other_cross_quantiles"], BOTH_M), ("Other pairs,\nwithin Nielsen", "box", G["within_diff_quantiles"], NIEL_M), ("Other pairs,\nwithin Li", "box", G["within_li_quantiles"], LI_M)]
assert (len(G["matched"]), len(G["within_same"])) == (80, 78), "the numbers of pairs written in the labels"
for i, (lab, kind, v, col) in enumerate(rows_d):
    y = len(rows_d) - 1 - i
    if kind == "dots":
        ax_d.scatter(v, y + rng.uniform(-0.24, 0.24, len(v)), s=5, color=col, alpha=0.6, linewidths=0, zorder=3)
        ax_d.plot([np.median(v)] * 2, [y - 0.36, y + 0.36], color=INK, lw=1.4, solid_capstyle="butt", zorder=4)
    else:
        ax_d.plot([v[0], v[4]], [y, y], color=col, lw=0.9, zorder=2)
        ax_d.add_patch(Rectangle((v[1], y - 0.22), v[3] - v[1], 0.44, facecolor=col, alpha=0.55, edgecolor="none", zorder=2))
        ax_d.plot([v[2]] * 2, [y - 0.36, y + 0.36], color=INK, lw=1.4, solid_capstyle="butt", zorder=4)
ax_d.set_xlim(0, 1); ax_d.set_ylim(-0.6, len(rows_d) - 0.4); ax_d.set_yticks(range(len(rows_d) - 1, -1, -1)); ax_d.set_yticklabels([r[0] for r in rows_d], fontsize=6.1, color=INK)
ax_d.tick_params(axis="y", length=0)
ax_d.set_xlabel("Bray-Curtis dissimilarity of the species profiles", fontsize=6.6, color=INK, labelpad=2)
guides(ax_d, "x")
letter(3.1, 4.09, "D")

# ------------------------------------------------------------------ E: what counting does to the rate of the two cohorts
ax_e = ax_in(COL1, 0.55, 2.25, 1.35)
rates = {}
for r in kept:
    rates.setdefault(r["study"], []).append(r["rank_any"] == 1)
lo, hi = min(100 * np.mean(v) for v in rates.values()), max(100 * np.mean(v) for v in rates.values())
ax_e.add_patch(Rectangle((-0.55, lo), 4.3, hi - lo, facecolor=GUIDE, edgecolor="none", zorder=0))
ax_e.text(1.6, (lo + hi) / 2, f"7 cohorts kept, {lo:.0f} to {hi:.0f}%", ha="center", va="center", fontsize=6.0, color=INK3, zorder=1)
vals = [(0, nl["nielsen_rank1_before"], nl["nielsen_donors"], NIEL), (1, nl["nielsen_rank1_after"], nl["nielsen_donors"], BOTH),
        (2.2, nl["li_rank1_before"], nl["li_donors"], LI), (3.2, nl["li_rank1_after"], nl["li_donors"], BOTH)]
for x, k, n, c in vals:
    ax_e.bar(x, 100 * k / n, width=0.72, color=c, linewidth=0, zorder=2)
    ax_e.text(x, 100 * k / n + 2, f"{k}/{n}", ha="center", va="bottom", fontsize=6.0, color=INK2, zorder=3)
ax_e.set_xlim(-0.55, 3.75); ax_e.set_ylim(0, 106); ax_e.set_yticks([0, 25, 50, 75, 100]); ax_e.set_xticks([0, 1, 2.2, 3.2])
ax_e.set_xticklabels(["as\ncounted", "donors\nmerged", "as\ncounted", "donors\nmerged"], fontsize=6.0)
ax_e.tick_params(axis="x", length=0)
for x_, t_, c_ in ((0.5, f"Nielsen ({nl['nielsen_donors']} donors)", NIEL), (2.7, f"Li ({nl['li_donors']} donors)", LI)):
    ax_e.text(x_, -0.23, t_, transform=blended_transform_factory(ax_e.transData, ax_e.transAxes), ha="center", va="top", fontsize=6.3, color=c_)
ax_e.set_ylabel("Other sample first (%)", fontsize=6.6, color=INK, labelpad=2)
guides(ax_e, "y")
letter(0.08, 1.97, "E")

# ------------------------------------------------------------------ F: who outranks the other sample of a Nielsen donor
OB = L["outranked_by"]; n_nd = sum(OB.values())
# (row, key, label, indent in inches, fill); the heading row has no bar
rows_f = [(6, "first", "Other sample first", 0.0, NIEL),
          (5, None, "Another sample has higher similarity:", 0.0, None),
          (4, "li_same_identifier", "• Li sample, same donor", 0.14, LI),
          (3, "li_other_identifier", "• Li sample, other identifier", 0.14, LI_M),
          (2, "nielsen_other_person", "• Nielsen sample, another person", 0.14, NIEL_M),
          (1, "other_run", "• Run outside the two cohorts", 0.14, GREY),
          (0, "not_found", "Not in the 5,000 nearest runs", 0.0, "white")]
ax_f = ax_in(COL2, 0.35, 2.25, 1.55)
for y, k, lab, indent, col in rows_f:
    fig.text((3.14 + indent) / W, y, lab, transform=blended_transform_factory(fig.transFigure, ax_f.transData), fontsize=6.3, color=INK, ha="left", va="center")
    if k is None:
        continue
    v = OB.get(k, 0)
    ax_f.barh(y, v, height=0.6, color=col, edgecolor=INK3 if col == "white" else "none", linewidth=0.5, zorder=2)
    ax_f.text(v + 0.6, y, str(v), ha="left", va="center", fontsize=6.3, color=INK2, zorder=3)
ax_f.set_xlim(0, 42); ax_f.set_ylim(-0.55, 6.55); ax_f.set_yticks([]); ax_f.set_xticks([0, 10, 20, 30, 40])
ax_f.set_xlabel(f"Nielsen donors (n = {n_nd})", fontsize=6.6, color=INK, labelpad=2)
guides(ax_f, "x")
letter(3.1, 1.97, "F")

fig.savefig(PREFIX + ".png", dpi=600)
fig.savefig(PREFIX + ".pdf")
print("wrote", PREFIX + ".png and .pdf")
