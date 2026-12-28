"""Render vector figures from individual decisions and the chemistry example.

Run python figures/kdd_charts.py output_dir with matplotlib installed.
"""

import datetime
import json
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

# Match the original Matplotlib heatmap and radar plots, including the serif numerals.
INK = "#101010"
MUTED = "#363636"
GREEN = "#00642D"
BLUE = "#215990"
RULE = "#CDCDCD"
RUST = "#A53C28"


def save(fig, directory, name):
    directory.mkdir(exist_ok=True, parents=True)
    fig.savefig(directory / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


def levels(summary, directory):
    fig = plt.figure(figsize=(7.02, 2.30))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 506), ylim=(166, 0))
    ax.axis("off")

    def label(x, y, s, size=7.7, c=INK, b=False, align="center"):
        ax.text(x, y, s, fontsize=size, color=c, ha=align, va="center", weight="bold" if b else "normal")

    def line(x, y, x2, y2, color=RULE, lw=0.55, **kw):
        ax.plot([x, x2], [y, y2], color=color, lw=lw, **kw)

    label(121, 7, "(a) Initial pass rate by openness", 9.0, INK, True)
    label(380, 7, "(b) Change after the first follow-up", 9.0, INK, True)
    label(2, 27, "Level", 7.4, INK, True, "left")
    for x, t in zip([95, 154, 213], ["O1  Fixed", "O2  Open", "O3  Pending"]):
        label(x, 27, t, 7.1, INK, True)
    for x, t in [(267, "Tasks"), (298, "P0"), (335, "P1"), (489, "Δ (pp)")]:
        label(x, 27, t, 7.1, INK, True)
    X = lambda v: 385 + 2.72 * v
    for v in [-10, 0, 10, 20, 30]:
        label(X(v), 27, str(v).replace("-", "−"), 7.1, MUTED, v == 0)
    cmap = LinearSegmentedColormap.from_list(
        "rates", ["#F7FBFF", "#D5E6F3", "#85BCDC", "#225F9B", "#08306B"]
    )
    mat = {(r["level"], r["openness"]): r for r in summary["levels"]}
    comp = {r["group"]: r for r in summary["paired"]}
    for i, t in enumerate(["API recall", "API use", "Reasoning", "Branching", "Pipelines"]):
        k = "L" + str(i + 1)
        y = 47.5 + i * 26
        highlight = k == "L4"
        if highlight:
            ax.add_patch(Rectangle((254, y - 12.5), 251, 25, color="#EAF5E9", lw=0))
        label(2, y, k, 7.8, INK, True, "left")
        label(17, y, t, 7.35, INK, False, "left")
        for j, x in enumerate([95, 154, 213]):
            rec = mat[k, "O" + str(j + 1)]
            n = rec["tasks"]
            pct = rec["passes"] / rec["n"] if n else 0
            bg = cmap((pct - 0.30) / 0.605) if n else "#F5F5F5"
            ax.add_patch(Rectangle((x - 29.5, y - 13), 59, 26, facecolor=bg, lw=0))
            fg = "white" if pct >= 0.68 else "#000000"
            label(x, y - 4, f"{pct * 100:.1f}%" if n else "—", 8.35, fg, True)
            label(x, y + 5.5, f"{n} task" + ("s" if n != 1 else ""), 6.65, fg if n else MUTED)
        rec = comp[k]
        label(267, y, str(rec["tasks"]), 7.5, MUTED)
        for x, key in [(298, "p0"), (335, "p1")]:
            label(x, y, f"{100 * rec[key] / rec['n']:.1f}%", 7.5, GREEN if highlight else INK, highlight)
        if i < 4:
            line(255, y + 13, 505, y + 13, lw=0.40)
    for v in [-10, 0, 10, 20, 30]:
        line(
            X(v),
            35,
            X(v),
            164,
            MUTED if v == 0 else RULE,
            0.75 if v == 0 else 0.45,
            ls="-" if v == 0 else ":",
        )
    for i in range(5):
        y = 47.5 + i * 26
        r = comp[f"L{i + 1}"]
        d = r["change"]
        c = GREEN if i == 3 else (RUST if d < 0 else BLUE)
        line(X(r["lower"]), y, X(r["upper"]), y, c, 1.65 if i == 3 else 1.05)
        ax.scatter([X(d)], [y], s=34 if i == 3 else 21, c=c, edgecolor="white", linewidth=0.55, zorder=5)
        label(489, y, f"{d:+.1f}".replace("-", "−"), 8.3, c, True)
    save(fig, directory, "heatmap")


def timeline(summary, directory):
    rows = summary["timeline"]
    origin = datetime.date(2025, 12, 1)

    def days(s):
        return (datetime.date.fromisoformat(s) - origin).days

    def point(r):
        return days(r["version_date"]), 100 * int(r["passed"]) / int(r["n"])

    fig = plt.figure(figsize=(7.02, 2.98))
    ax = fig.add_axes([0.043, 0.112, 0.947, 0.764], xlim=(-35, 401), ylim=(37, 95))
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_axisbelow(True)
    ax.set_yticks([40, 50, 60, 70, 80, 90])
    ax.grid(axis="y", lw=0.5, color=RULE)
    ticks = [days(f"2026-{m:02d}-01") for m in range(2, 13, 2)]
    ax.set_xticks([0] + ticks, ["Dec 2025", "Feb 2026", "Apr", "Jun", "Aug", "Oct", "Dec"])
    ax.tick_params(length=0, pad=3.7, labelsize=7.35, colors=MUTED)
    ax.text(
        0,
        1.095,
        "Adjudicated pass rate (%)",
        fontsize=9,
        weight="bold",
        color=INK,
        transform=ax.transAxes,
        va="center",
    )
    ax.plot([0.715, 0.755], [1.095, 1.095], color=GREEN, lw=1.35, transform=ax.transAxes, clip_on=False)
    ax.text(
        0.765,
        1.095,
        "Best observed to date",
        fontsize=7.6,
        transform=ax.transAxes,
        va="center",
        color=GREEN,
    )
    best = []
    for r in sorted(rows, key=lambda r: (point(r)[0], -point(r)[1])):
        if not best or point(r)[1] > point(best[-1])[1]:
            best.append(r)
    xs, ys = map(list, zip(*(point(r) for r in best)))
    ax.step(xs + [max(point(r)[0] for r in rows)], ys + [ys[-1]], where="post", color="#328B51", lw=1.1)
    # Offsets in printer's points, without changing any dates or scores.
    pos = {
        "DeepSeek V3.2": (-1, 8, "center"),
        "GPT-5.2 Codex": (-7, 9, "right"),
        "Kimi K2.5": (8, -2, "left"),
        "Claude Opus 4.6": (-7, 2, "right"),
        "MiniMax M2.5": (6, 1, "left"),
        "GPT-5.3 Codex": (6, 0, "left"),
        "GPT-5.4": (5, -6, "left"),
        "Kimi K2.6": (5, -3, "left"),
        "MiniMax M3": (-5, -6, "right"),
        "Qwen3.7 Plus": (-2, 9, "center"),
        "GPT-5.6 Sol": (-8, -8, "center"),
        "Claude Opus 5": (0, 9, "center"),
        "GLM 5.3": (0, -9, "center"),
        "GPT-6 Astra": (-4, -8, "center"),
        "Claude Opus 5.5": (-6, 0, "right"),
        "Kimi K3.1 Pro": (-7, -3.5, "right"),
        "Qwen4 Max": (8, -12, "right"),
        "GLM 5.4": (5, 9, "right"),
        "MiniMax M4": (0, -10, "right"),
        "DeepSeek V4.1 Flash": (-5, -5, "right"),
    }
    assert set(pos) == {r["configuration"] for r in rows}
    labels = []
    for r in rows:
        key = r["configuration"]
        x, y = point(r)
        dx, dy, align = pos[key]
        label = key.replace("Claude ", "")
        if r in best:
            label += f"  {y:.1f}"
        c = GREEN if r in best else BLUE
        ax.scatter([x], [y], marker="o", s=30 if r in best else 20, color=c,
                   edgecolor="white", linewidth=0.60, zorder=6)
        labels.append(
            ax.annotate(
                label,
                (x, y),
                xytext=(dx, dy),
                textcoords="offset points",
                va="center",
                ha=align,
                color=GREEN if r in best else INK,
                fontsize=7.25,
                weight="bold" if r in best else "normal",
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.4},
                zorder=4,
            )
        )
    fig.canvas.draw()
    boxes = [l.get_window_extent(fig.canvas.get_renderer()).expanded(1.01, 1.05) for l in labels]
    for i, box in enumerate(boxes):
        for j in range(i):
            if box.overlaps(boxes[j]):
                print("Inspect adjacent labels", labels[i].get_text(), labels[j].get_text())
        if not fig.bbox.contains(box.xmin, box.ymin) or not fig.bbox.contains(box.xmax, box.ymax):
            print("Inspect margin", labels[i].get_text())
    save(fig, directory, "timeline")


def ranking(summary, directory):
    """Draw the first L5Q32 example using RDKit vector paths and the recorded order."""
    from fontTools.pens.recordingPen import RecordingPen
    from fontTools.svgLib.path import parse_path
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path as Vector

    fig = plt.figure(figsize=(7.02, 1.93))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 506), ylim=(139, 0))
    ax.axis("off")

    def text(x, y, t, sz=7.5, color=INK, b=False, align="center"):
        ax.text(x, y, t, fontsize=sz, ha=align, va="center", weight="bold" if b else "normal", color=color)

    colors = {"#000000": INK, "#FF0000": "#A93621", "#33CCCC": "#007D77", "none": "none"}

    def structure(x, paths):
        for path, fc, ec in paths:
            pen = RecordingPen()
            parse_path(path, pen)
            pts, codes = [], []
            for op, coords in pen.value:
                if op in ("closePath", "endPath"):
                    if op == "closePath":
                        pts.append(pts[0])
                        codes.append(Vector.CLOSEPOLY)
                    continue
                cmd = {
                    "moveTo": Vector.MOVETO,
                    "lineTo": Vector.LINETO,
                    "qCurveTo": Vector.CURVE3,
                    "curveTo": Vector.CURVE4,
                }[op]
                for px, py in coords:
                    pts.append((x + 0.294 * (px - 90), 15 + 0.294 * (py - 50)))
                    codes.append(cmd)
            ax.add_patch(
                PathPatch(Vector(pts, codes), fc=colors[fc], ec=colors[ec], lw=0.77, joinstyle="round")
            )

    # Give Fluorobenzene enough room at the same type size as the other names.
    centers = [126, 189, 252, 308, 364, 420, 476]
    assert len(summary["example"]) == len(centers)
    text(2, 10, "L5Q32", 9, INK, True, "left")
    text(2, 23, "Top 5 of 12 molecules", 7.3, INK, False, "left")
    text(2, 36, "Rank by turn", 7.4, MUTED, True, "left")
    for y, tag in [(50, "QED"), (61, "TPSA (Å²)")]:
        text(2, y, tag, 7.1, MUTED, False, "left")
    for y in (43, 68, 118, 138):
        ax.plot(
            [1, 505],
            [y, y],
            color=MUTED if y in (43, 138) else "#909090",
            lw=0.65 if y in (43, 138) else 0.45,
        )
    for j, key in enumerate(("Opus 4.6", "Qwen4 Max", "GPT-6 Astra", "All three")):
        y = [77, 93, 109, 128][j]
        text(2, y, "P2" if j == 3 else "P1", 7.6, GREEN if j == 3 else MUTED, True, "left")
        text(22, y, key, 7.8, GREEN if j == 3 else INK, j == 3, "left")
        for x, mol in zip(centers, summary["example"]):
            rank = mol["ranks"][j]
            if rank == 1:
                ax.add_patch(Rectangle((x - 25, y - 7), 50, 14, fc="#DCECF8" if j < 3 else "#DCF1DF", lw=0))
            text(
                x,
                y,
                str(rank) if rank else "–",
                8.3,
                (BLUE if j < 3 else GREEN) if rank == 1 else (INK if rank else "#707070"),
                rank == 1 or (j == 3 and bool(rank)),
            )
    for x, mol in zip(centers, summary["example"]):
        structure(x, mol["paths"])
        text(x, 36, mol["name"], 7.0, INK, True)
        text(x, 50, f"{mol['qed']:.4f}", 7.15, MUTED)
        text(x, 61, f"{mol['tpsa']:.2f}", 7.15, MUTED)
    save(fig, directory, "ranking")


def render(summary, directory):
    with mpl.rc_context(
        {"font.family": "DejaVu Serif", "pdf.fonttype": 42, "font.size": 8, "pdf.compression": 9}
    ):
        timeline(summary, directory)
        levels(summary, directory)
        if "example" in summary:
            ranking(summary, directory)


def from_decisions():
    import csv
    import numpy as np

    base = Path(__file__).resolve().parents[1]
    def read(name):
        with (base / "results" / name).open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))

    settings = read("configurations.csv")
    meta = {x["display"]: x["configuration"] for x in settings}
    ranked = {x["configuration"] for x in settings if x["main"] == "1"}
    records = read("outcomes.csv")
    keyed = {(x["scope"], x["configuration"], x["task_id"]): x for x in records
             if x["scope"] in {"P0", "dialogue_P0", "P1"}}
    main = [x for x in records if x["scope"] == "P0" and x["configuration"] in ranked]
    topics = sorted({x["task_id"] for x in main})
    models = sorted({x["configuration"] for x in records if x["scope"] == "P1"})
    first = {x["configuration"] for x in records if x["scope"] == "dialogue_P0"}
    panel = sorted({x["task_id"] for x in records if x["scope"] == "P1"})
    if len(keyed) != sum(x["scope"] in {"P0", "dialogue_P0", "P1"} for x in records):
        raise ValueError("Duplicate plot input")
    if len(main) != len(topics) * len(ranked):
        raise ValueError("Incomplete model comparison")
    levels, paired, timeline = [], [], []
    for v in read("timeline.csv"):
        m = meta[v["configuration"]]
        if m not in ranked:
            continue
        counts = [int(keyed["P0", m, k]["primary"]) for k in topics]
        timeline.append(dict(configuration=v["configuration"], version_date=v["version_date"],
                             passed=sum(counts), n=len(counts)))
    def paired_change(keys, label):
        # Both turns and all models travel together in each task resample.
        x, y = (np.array([[int(keyed["dialogue_P0" if t=="P0" and m in first else t, m, k]["primary"])
                           for m in models] for k in keys]) for t in ("P0", "P1"))
        delta = (y-x).mean(axis=1)
        draws = np.random.default_rng(42).choice(delta, size=(10000,len(delta))).mean(axis=1)
        lo, hi = np.quantile(draws, [0.025, 0.975])
        return dict(group=label, tasks=len(keys), n=x.size, p0=int(x.sum()), p1=int(y.sum()),
                    change=100*delta.mean(), lower=100*lo, upper=100*hi)

    # Weight the O1-O2 difference by each level's share of all benchmark tasks.
    rng = np.random.default_rng(20261223)
    adjusted = 0.0
    draws = np.zeros(10000)
    for level in sorted({k[:2] for k in topics}):
        weight = sum(k.startswith(level+"Q") for k in topics) / len(topics)
        for o in ("O1", "O2", "O3"):
            group = [x for x in main if x["task_id"].startswith(level+"Q") and x["openness"] == o]
            ids = sorted({x["task_id"] for x in group}, key=lambda k: int(k.split("Q")[1]))
            levels.append(dict(level=level, openness=o, tasks=len(ids),
                               n=len(group), passes=sum(int(x["primary"]) for x in group)))
            if o in ("O1", "O2"):
                values = [np.mean([int(keyed["P0",m,k]["primary"]) for m in ranked]) for k in ids]
                coefficient = weight if o == "O1" else -weight
                adjusted += coefficient * np.mean(values)
                draws += coefficient * rng.choice(values, (len(draws), len(ids))).mean(axis=1)
        keys = [k for k in panel if k.startswith(level+"Q")]
        paired.append(paired_change(keys, level))
    lo, hi = np.quantile(draws, [0.025, 0.975])
    intervals = dict(adjusted_gap_pp=dict(change=100*adjusted, lower=100*lo, upper=100*hi),
                     follow_up_pp=paired_change(panel, "all"))
    example = json.loads((base/"figures/ranking_example.json").read_text())
    return dict(levels=levels, paired=paired, timeline=timeline, example=example, intervals=intervals)


if __name__ == "__main__":
    summary = from_decisions()
    directory = Path(sys.argv[1])
    render(summary, directory)
    (directory / "intervals.json").write_text(json.dumps(summary["intervals"], indent=2) + "\n")
