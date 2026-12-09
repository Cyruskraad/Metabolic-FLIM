"""Render example figures from measured outputs. See CONTROLS.md for the four inputs."""

import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Patch
from PIL import Image
from scipy import stats
from scipy.ndimage import maximum_filter, minimum_filter

BLUE = "#1E65A2"
TEAL = "#007C74"
ORANGE = "#C84F16"
PINK = "#B72570"
INK = "#132C41"
GRAY = "#597080"
GOLD = "#FFB652"
PAPER = "#F2F6F8"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#A7B4BE",
        "axes.linewidth": 0.7,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.titleweight": "bold",
        "axes.titlesize": 9,
        "axes.titlelocation": "left",
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "legend.frameon": False,
        "legend.fontsize": 7,
        "pdf.fonttype": 42,
        "lines.linewidth": 1.25,
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.2,
    }
)


def page(h, title, subtitle):
    fig = plt.figure(figsize=(7.4, h))
    fig.text(0.045, 1 - 0.14 / h, title, fontsize=13, fontweight="bold", va="top")
    fig.text(0.045, 1 - 0.43 / h, subtitle, fontsize=7.7, va="top", color=GRAY)
    return fig


def save(fig, out, key, foot):
    fig.text(
        0.045, 0.12 / fig.get_figheight(), foot, fontsize=7.1, color=GRAY, va="bottom"
    )
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{key}.{ext}", dpi=200, facecolor="white")
    plt.close(fig)


def grid(ax, title):
    ax.set_title(title, pad=8)
    ax.set_axisbelow(True)
    ax.grid(axis="y", linewidth=0.5, color="#DFE6EA")


def bar(ax, pixels, label):
    ax.plot(
        [0.06, 0.06 + pixels],
        [0.065, 0.065],
        color="white",
        lw=2.0,
        solid_capstyle="butt",
        transform=ax.transAxes,
    )
    ax.text(
        0.06,
        0.092,
        label,
        fontsize=6.8,
        color="white",
        transform=ax.transAxes,
        bbox=dict(facecolor="#0C1B28", alpha=0.85, pad=0.3, edgecolor="none"),
    )


def read(f):
    with Image.open(f) as im:
        return np.array(im)


def field_image(suite, rec, token, channel="NADH"):
    base = suite / "Gallery"
    if rec.branch == "high":
        base = (
            base
            / "HighRes_FLIM"
            / "Sample_Datasets"
            / "_".join(rec.label.split("_")[1:4])
        )
    else:
        base = base / "LowRes_FLIM" / "Sample_Datasets"
    return read(base / channel / rec.label / f"{rec.label}_{token}.tiff")


def image_panel(ax, suite, rec, intensity=False):
    with np.load(
        suite / "Gallery" / "Reference" / rec.branch / rec.label / "scene.npz"
    ) as s:
        lab = s["labels"]
        if intensity:
            x = field_image(suite, rec, "Events")
            ax.imshow(
                x,
                cmap="gray",
                vmin=0,
                vmax=np.percentile(x, 99.5),
                interpolation="none",
            )
        else:
            x = field_image(suite, rec, "tau_Av_Amp").astype(float) * 1e9
            cm = plt.get_cmap("viridis").with_extremes(bad="#111E2C")
            ax.imshow(
                np.ma.masked_where(lab == 0, x),
                cmap=cm,
                vmin=0.5,
                vmax=1.5,
                interpolation="none",
            )
            line = maximum_filter(lab, 3) != minimum_filter(lab, 3)
            rgba = np.zeros((*lab.shape, 4))
            rgba[line & (lab > 0)] = [0.93, 0.98, 1, 0.92]
            if rec.branch == "high":
                rgba[s["nuclei"]] = [0.18, 0.48, 0.98, 0.92]
                rgba[s["network"] & ~minimum_filter(s["network"], 3)] = [
                    1,
                    0.65,
                    0.19,
                    0.83,
                ]
            else:
                for key, color in [
                    ("low_photon", [1, 0.68, 0.18, 1]),
                    ("failed_fit", [1, 0.16, 0.59, 1]),
                ]:
                    m = s[key]
                    rgba[maximum_filter(m, 3) & ~minimum_filter(m, 3)] = color
            ax.imshow(rgba, interpolation="none")
        if rec.branch == "high":
            bar(ax, 10 / 80, "10 µm")
        else:
            bar(ax, 0.10, "100 µm")
    ax.set_axis_off()


def gallery(suite, out, layout):
    data = pd.read_csv(suite / "Gallery" / "fields.csv")
    fig = page(
        6.65,
        f"{layout} gallery",
        "NAD(P)H amplitude-weighted lifetime within the reference masks. Each field is a separate simulated specimen.",
    )
    g = fig.add_gridspec(
        2,
        4,
        left=0.045,
        right=0.955,
        top=0.845,
        bottom=0.19,
        hspace=0.24,
        wspace=0.08,
        height_ratios=[1, 2],
    )
    for i, r in enumerate(data.itertuples()):
        ax = fig.add_subplot(g[0, i] if i < 4 else g[1, (i - 4) * 2 : (i - 3) * 2])
        image_panel(ax, suite, r)
        tag = (
            f"{r.arm}  ·  dish {r.dish}"
            if i < 4
            else f"{r.arm}  ·  {r.cells} reference cells"
        )
        ax.set_title(chr(65 + i) + "   " + tag, fontsize=8.0)
    fig.legend(
        handles=[
            Patch(color=c, label=t)
            for c, t in [
                ("#307AF9", "Nucleus"),
                ("#E4941E", "Network"),
                ("#FFAD2D", "Low counts"),
                ("#FC2996", "Failed fit"),
            ]
        ],
        loc="lower center",
        ncols=4,
        bbox_to_anchor=(0.5, 0.125),
    )
    cb = fig.colorbar(
        plt.cm.ScalarMappable(norm=Normalize(0.5, 1.5), cmap="viridis"),
        cax=fig.add_axes([0.30, 0.080, 0.40, 0.015]),
        orientation="horizontal",
    )
    cb.set_ticks(
        [0.5, 0.75, 1, 1.25, 1.5], labels=["0.5", "0.75", "1.0", "1.25", "1.5 ns"]
    )
    save(
        fig,
        out,
        "gallery",
        "Synthetic fitted maps   /   0.4 µm per pixel above and 3.33 µm below. The shared colour scale clips only the display.",
    )


def effect(out, cells, fields, score, layout):
    d = pd.read_csv(score / "registration.csv")
    row = pd.read_csv(score / "dish_statistics.csv").iloc[0]
    s = cells.query("scenario=='Dish' and route=='reference' and measured")
    v = s.query("arm=='PBM'").cell_observed_ns
    u = s.query("arm=='Ctrl'").cell_observed_ns
    ci = stats.ttest_ind(v, u, equal_var=False).confidence_interval()
    target = 1000 * d.loc[d.arm == "PBM", "effect_ns"].iloc[0]
    fig = page(
        5.65,
        f"{layout} treatment and signal tests",
        f"Designed lifetime shift   {target:+.0f} ps     /     {len(d)} fields     /     {int(row.NDishesControl + row.NDishesTreatment)} dishes     /     {len(s):,} measured cells",
    )
    gs = fig.add_gridspec(
        2, 2, left=0.112, right=0.963, top=0.812, bottom=0.146, hspace=0.68, wspace=0.59
    )
    ax = fig.add_subplot(gs[0, 0])
    grid(ax, "A   Cells and field medians")
    rng = np.random.default_rng(5)
    groups = d[["arm", "dish"]].drop_duplicates().reset_index(drop=True)
    for i, r in groups.iterrows():
        arm, dish = r.arm, r.dish
        color = BLUE if arm == "Ctrl" else ORANGE
        sub = d[(d.arm == arm) & (d.dish == dish)]
        for off, a in zip(np.linspace(-0.17, 0.17, len(sub)), sub.itertuples()):
            y = s[s.label == a.label].cell_observed_ns
            ax.scatter(
                rng.normal(i + off, 0.056, len(y)),
                y,
                s=1,
                color=color,
                alpha=0.19,
                lw=0,
                rasterized=True,
            )
            ax.plot(
                i + off,
                a.field_median_ns,
                "o",
                color=color,
                mec="white",
                mew=0.4,
                ms=4.4,
            )
        ax.hlines(sub.iloc[0].dish_mean_ns, i - 0.35, i + 0.35, color=INK, lw=1.1)
    ax.set_xticks(
        range(len(groups)), [f"{r.arm[0]}{r.dish}" for r in groups.itertuples()]
    )
    ax.set_ylabel("NAD(P)H lifetime (ns)")
    ax.set_xlabel("Dish  ·  C control, P treated")
    ax = fig.add_subplot(gs[0, 1])
    grid(ax, "B   Between-arm difference")
    ax.axvline(0, color="#A4B6C2", lw=0.8)
    ax.axvline(target, color=TEAL, ls="--", lw=1)
    metrics = [
        ("Cells, Welch", v.mean() - u.mean(), ci.low, ci.high),
        ("Field model", row.LmmEstimate, row.LmmCILower, row.LmmCIUpper),
        (
            "Bootstrap",
            row.AcqMedianDifference,
            row.ClusterBootstrapCILower,
            row.ClusterBootstrapCIUpper,
        ),
        ("Dish means", row.DishEstimate, row.DishCILower, row.DishCIUpper),
        ("Nested model", row.NestedEstimate, row.NestedCILower, row.NestedCIUpper),
    ]
    for j, (label, e, lo, hi) in enumerate(metrics):
        c = [GRAY, BLUE, BLUE, ORANGE, ORANGE][j]
        ax.hlines(4 - j, 1000 * lo, 1000 * hi, color=c, lw=1.5)
        ax.plot(1000 * e, 4 - j, "o", ms=4.5, color=c)
    ax.set_yticks(range(4, -1, -1), [m[0] for m in metrics])
    ax.set_ylim(-0.5, 4.5)
    ax.set_xlabel("Treated minus control (ps), 95% intervals")
    ax = fig.add_subplot(gs[1, 0])
    grid(ax, "C   FAD displacement")
    planted = (d.shift_rows != 0) | (d.shift_cols != 0)
    ax.axhline(0.5, c=GRAY, ls="--", lw=0.9)
    ax.scatter(
        d["index"],
        d.ShiftMagnitude_px,
        c=np.where(planted, ORANGE, BLUE),
        s=15,
        edgecolor="white",
        lw=0.3,
    )
    ax.set_ylabel("Measured shift (px)")
    ax.set_xlabel("Field number")
    ax.set_xticks(sorted(set([1, *range(4, len(d) + 1, 4)])))
    ax.set_ylim(-0.08, max(1.2, 1.12 * d.ShiftMagnitude_px.max()))
    ax = fig.add_subplot(gs[1, 1])
    grid(ax, "D   Signal sweep")
    for b, c, marker in [("low", BLUE, "o"), ("high", TEAL, "D")]:
        z = fields.query(
            "scenario=='Sweep' and route=='classical' and branch==@b"
        ).sort_values("scale")
        ax.plot(
            range(len(z)),
            z.f1,
            color=c,
            marker=marker,
            ms=5.4 if b == "low" else 3.6,
            mfc="white" if b == "low" else c,
            label="Large field" if b == "low" else "High resolution",
        )
    ax.set_ylim(-0.05, 1.1)
    ax.set_xticks(range(4), ["0.1", "0.25", "0.5", "1"])
    ax.set_ylabel("Object F1")
    ax.set_xlabel("Relative photon level")
    ax.legend(loc="center right")
    save(
        fig,
        out,
        "dish_and_sweep",
        "The dashed line in B marks the target. Dishes are the independent units. Panel C marks the shifted field in orange.",
    )


def errors(out, cells, layout):
    fig = page(
        3.33,
        f"{layout} signal sweep",
        "Identical cell masks and true lifetimes across levels. Each exposure uses an independent photon draw.",
    )
    gs = fig.add_gridspec(
        1, 2, left=0.11, right=0.965, top=0.70, bottom=0.235, wspace=0.41
    )
    for k, (branch, route) in enumerate([("low", "classical"), ("high", "reference")]):
        ax = fig.add_subplot(gs[0, k])
        grid(
            ax,
            [
                "A   Large field · matched cells",
                "B   High resolution · reference masks",
            ][k],
        )
        z = cells.query(
            "scenario=='Sweep' and branch==@branch and route==@route and measured"
        )
        rng = np.random.default_rng(151)
        for i, level in enumerate([0.1, 0.25, 0.50, 1.0]):
            a = z[z.scale == level]
            if not len(a):
                ax.text(
                    i,
                    0.38,
                    "No\nmatch",
                    ha="center",
                    va="center",
                    transform=ax.get_xaxis_transform(),
                    color=GRAY,
                    fontsize=7.5,
                )
                continue
            for region, dx, color in (
                [("cell", 0, BLUE)]
                if k == 0
                else [("cytoplasm", -0.10, TEAL), ("mito", 0.10, ORANGE)]
            ):
                y = a[region + "_error_ps"].dropna().abs()
                ax.scatter(
                    rng.normal(i + dx, 0.072 if k == 0 else 0.014, len(y)),
                    y,
                    c=color,
                    s=5 if k == 0 else 15,
                    lw=0,
                    alpha=0.56 if k == 0 else 0.93,
                )
                if k == 0 and len(y):
                    ax.hlines(y.median(), i - 0.21, i + 0.21, color=INK, lw=1.8)
        ax.set(
            xticks=range(4),
            xticklabels=["0.1", "0.25", "0.5", "1"],
            xlim=(-0.44, 3.44),
            xlabel="Relative photon level",
            ylabel="Absolute error (ps)",
        )
        if k:
            ax.set_yscale("log")
            ax.legend(
                handles=[
                    Patch(color=TEAL, label="Cytoplasm"),
                    Patch(color=ORANGE, label="Network"),
                ],
                loc="upper right",
                ncols=2,
                fontsize=6.6,
            )
            ax.set_ylim(top=ax.get_ylim()[1] * 2.8)
    save(
        fig,
        out,
        "lifetime_error",
        "Model-free large-field masks. Horizontal bars show medians. Errors compare simulated maps with pre-sampling targets.",
    )


def gap(out, runs, score):
    fig = page(
        3.54,
        "A narrow gap between two cells",
        "The same 28 × 28 pixels and post-filter settings in each panel. Only the two-pixel closing step changes.",
    )
    g = fig.add_gridspec(
        1, 3, left=0.05, right=0.95, top=0.70, bottom=0.145, wspace=0.12
    )
    meta = pd.read_csv(score / "closing.csv").set_index("mode")
    ref = read(runs / "Closing" / "reference_pair_crop.tif")
    for i, (key, title) in enumerate(
        [
            ("reference", "A   Reference"),
            ("with_closing", "B   With closing"),
            ("without_closing", "C   Without closing"),
        ]
    ):
        m = read(runs / "Closing" / (key + "_pair_crop.tif"))
        labels = (
            [1, 2]
            if i == 0
            else [int(meta.loc[key, f"ref{j}DominantPrediction"]) for j in [1, 2]]
        )
        ids = list(dict.fromkeys(k for k in labels if k))
        cmap = {
            k: ("#BB552F" if len(ids) == 1 else [BLUE, TEAL][j])
            for j, k in enumerate(ids)
        }
        ax = fig.add_subplot(g[i])
        ax.set_title(title)
        rgb = np.empty((*ref.shape, 3))
        rgb[:] = matplotlib.colors.to_rgb("#101E2C")
        rgb[m > 0] = matplotlib.colors.to_rgb("#657381")
        for k, color in cmap.items():
            rgb[m == k] = matplotlib.colors.to_rgb(color)
            y, x = np.argwhere(m == k).mean(axis=0)
            ax.text(
                x,
                y,
                str(k),
                color="white",
                weight="bold",
                ha="center",
                va="center",
                fontsize=8,
            )
        ax.imshow(rgb, interpolation="none")
        bar(ax, 6 / m.shape[1], "20 µm")
        ax.axis("off")
    save(
        fig,
        out,
        "closing",
        "Numbers are local object labels. Both segmentation variants use the same raw photon map, opening and watershed.",
    )


def verification(out, cells, fields, layout):
    f = fields.query("scenario=='Gallery' and route!='reference'")
    c = cells.query("scenario=='Gallery'")
    fig = page(
        5.32,
        f"{layout} reference checks",
        "Object matching uses one-to-one intersection over union of at least 0.5. Each point in A represents one field.",
    )
    g = fig.add_gridspec(
        2, 3, left=0.091, right=0.966, top=0.815, bottom=0.155, wspace=0.47, hspace=0.72
    )
    groups = [
        ("low", "classical", "LF"),
        ("low", "ai", "CP"),
        ("high", "classical", "HR"),
        ("high", "ai", "UN"),
    ]
    for i, title in enumerate(["A   Detection", "B   Matched overlap"]):
        ax = fig.add_subplot(g[0, i])
        grid(ax, title)
        for j, (b, r, t) in enumerate(groups):
            z = f if i == 0 else c
            sub = z[(z.branch == b) & (z.route == r)]
            if i == 0:
                ax.scatter(
                    j + np.linspace(-0.09, 0.09, len(sub)),
                    sub.f1,
                    s=13,
                    color=TEAL if r == "ai" else BLUE,
                )
            elif len(sub.iou.dropna()):
                ax.boxplot(
                    [sub.iou.dropna()],
                    positions=[j],
                    widths=0.48,
                    showfliers=False,
                    medianprops={"color": ORANGE},
                    boxprops={"color": INK},
                )
        ax.set(
            xticks=range(4),
            xticklabels=[t for b, r, t in groups],
            xlim=(-0.5, 3.5),
            ylim=(-0.03, 1.08) if i == 0 else (0.45, 1.03),
            ylabel=["Object F1", "Matched IoU"][i],
        )
    ax = fig.add_subplot(g[0, 2])
    grid(ax, "C   Large-field lifetime")
    for route, color in [("reference", GRAY), ("classical", BLUE)]:
        a = c.query("branch=='low' and route==@route and measured")
        ax.scatter(
            a.NADH_cell_ns,
            a.cell_observed_ns,
            c=color,
            s=4,
            alpha=0.55,
            lw=0,
            label=("True masks" if route == "reference" else "Model-free"),
        )
    ax.legend(
        loc="upper left",
        fontsize=5.6,
        handletextpad=0.05,
        markerscale=1.5,
        borderpad=0.1,
    )
    limits = [
        min(ax.get_xlim()[0], ax.get_ylim()[0]),
        max(ax.get_xlim()[1], ax.get_ylim()[1]),
    ]
    ax.plot(limits, limits, ls="--", color=TEAL, lw=0.7)
    ax.set(
        xlim=limits, ylim=limits, xlabel="True lifetime (ns)", ylabel="Measured (ns)"
    )
    ax = fig.add_subplot(g[1, 0])
    grid(ax, "D   Lifetime error")
    a = c.query("branch=='high' and route=='reference' and measured")
    for j, key in enumerate(["cytoplasm", "mito", "perinuclear", "peripheral"]):
        ax.scatter(
            j + np.linspace(-0.11, 0.11, len(a)),
            a[key + "_error_ps"],
            s=10,
            color=TEAL,
            lw=0,
        )
    ax.axhline(0, color=GRAY, lw=0.7)
    ax.set(
        xticks=range(4),
        xticklabels=["Cyto", "Net", "Peri-N", "Rim"],
        ylabel="Signed error (ps)",
    )
    ax = fig.add_subplot(g[1, 1])
    if "placed_um" in a and a.placed_um.notna().any():
        grid(ax, "E   Centreline length")
        hi = a.placed_um.max() * 1.05
        ax.plot([0, hi], [0, hi], ls="--", lw=0.8, color=GRAY)
        ax.scatter(a.placed_um, a.MitoNetworkLength_um, c=TEAL, s=13)
        ax.set(xlabel="Placed (µm)", ylabel="Measured (µm)", xlim=(0, hi), ylim=(0, hi))
    else:
        grid(ax, "E   High-res coverage")
        z = (
            c.query("branch=='high' and route=='reference'")
            .groupby("label")
            .measured.agg(["size", "sum"])
        )
        ax.bar(range(len(z)), z["size"], color="#C2D6E2", label="Total")
        ax.bar(range(len(z)), z["sum"], color=TEAL, label="Measured")
        ax.set_ylim(0, max(z["size"]) * 1.35)
        ax.legend(
            fontsize=6.1,
            loc="upper center",
            ncols=2,
            handlelength=0.8,
            columnspacing=0.65,
        )
        ax.set(
            xlabel="Field",
            ylabel="Cells",
            xticks=range(len(z)),
            xticklabels=range(1, len(z) + 1),
        )
    ax = fig.add_subplot(g[1, 2])
    grid(ax, "F   QC on true masks")
    q = c.query("branch=='low' and route=='reference'")
    actual = [q.low_photon.sum(), q.failed_fit.sum()]
    found = [
        q.loc[q.low_photon == 1, "qc_flagged"].sum(),
        q.loc[q.failed_fit == 1, "qc_flagged"].sum(),
    ]
    for dx, values, color, label in [
        (-0.17, actual, GRAY, "Injected"),
        (0.17, found, TEAL, "Flagged"),
    ]:
        ax.bar(np.arange(2) + dx, values, width=0.33, color=color, label=label)
    ax.set(
        xticks=[0, 1],
        xticklabels=["Low counts", "Failed fit"],
        ylabel="Cells",
        ylim=(0, max(actual + [1]) * 1.43),
    )
    ax.legend(
        loc="upper center", ncols=2, fontsize=6.4, handlelength=1, columnspacing=0.8
    )
    save(
        fig,
        out,
        "verification",
        "LF and HR are model-free routes. CP is Cellpose and UN is U-Net. Peri-N and rim are 3 µm bands.",
    )


def photons(suite, out, layout):
    table = pd.read_csv(suite / "Gallery" / "fields.csv")
    fig = page(
        5.7,
        f"{layout} photon maps",
        "Paired control fields. Each panel shows registered photons per pixel, with an independent display maximum.",
    )
    grid = fig.add_gridspec(
        2, 3, left=0.045, right=0.955, top=0.815, bottom=0.115, hspace=0.31, wspace=0.10
    )
    for i, branch in enumerate(["high", "low"]):
        rec = table[table.branch == branch].iloc[0]
        for j, ch in enumerate(["NADH", "FAD"]):
            ax = fig.add_subplot(grid[i, j])
            x = field_image(suite, rec, "Events", ch)
            ceiling = np.percentile(x, 99.5)
            ax.imshow(x, cmap="gray", vmin=0, vmax=ceiling, interpolation="none")
            ax.text(
                0.96,
                0.055,
                f"0 to {ceiling:,.0f}",
                color="white",
                ha="right",
                transform=ax.transAxes,
                fontsize=7,
                bbox=dict(facecolor="#0C1B28", alpha=0.85, pad=1.5, edgecolor="none"),
            )
            bar(ax, 0.125 if not i else 0.1, "10 µm" if not i else "100 µm")
            ax.set_axis_off()
            ax.set_title(
                chr(65 + 3 * i + j)
                + "   "
                + ("NAD(P)H" if j == 0 else "FAD")
                + " counts"
            )
        ax = fig.add_subplot(grid[i, 2])
        image_panel(ax, suite, rec)
        ax.set_title(chr(67 + 3 * i) + "   NAD(P)H lifetime")
    save(
        fig,
        out,
        "photons",
        "Counts are clipped at the 99.5th percentile for display. Lifetime colours and reference outlines follow the gallery.",
    )


def render(suite, runs, score, out):
    conf = json.loads((suite / "SYNTHETIC.json").read_text())
    layout = conf["design"]["layout"].title()
    cells = pd.read_csv(score / "cell_scores.csv")
    fields = pd.read_csv(score / "field_scores.csv")
    out.mkdir(parents=True, exist_ok=False)
    gallery(suite, out, layout)
    photons(suite, out, layout)
    effect(out, cells, fields, score, layout)
    errors(out, cells, layout)
    verification(out, cells, fields, layout)
    if (score / "closing.csv").is_file():
        gap(out, runs, score)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("suite", "runs", "score", "out"):
        cli.add_argument(key, type=Path)
    render(**vars(cli.parse_args()))
