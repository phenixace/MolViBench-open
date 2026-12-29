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

INK = "#17344B"
MUTED = "#465F72"
BLUE = "#2D638E"
TEAL = "#08756E"
RULE = "#C7D6E0"
RUST = "#B35030"
PALE = "#ECF3F8"
MINT = "#E3F3F0"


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

    label(1, 7, "(a)  Initial pass rate by openness", 8.85, INK, True, "left")
    label(255, 7, "(b)  Change after the first follow-up", 8.85, INK, True, "left")
    line(1, 16, 242, 16, lw=0.65)
    line(255, 16, 505, 16, lw=0.65)
    label(2, 27, "Level", 7.4, INK, True, "left")
    for x, t in zip([95, 154, 213], ["O1  Fixed", "O2  Open", "O3  Pending"]):
        label(x, 27, t, 7.1, INK, True)
    for x, t in [(267, "Tasks"), (298, "P0"), (335, "P1"), (489, "Δ (pp)")]:
        label(x, 27, t, 7.1, INK, True)
    X = lambda v: 385 + 2.72 * v
    for v in [-10, 0, 10, 20, 30]:
        label(X(v), 27, str(v).replace("-", "−"), 7.1, MUTED, v == 0)
    cmap = LinearSegmentedColormap.from_list(
        "rates",
        [
            (0, "#F7FAFD"),
            (0.3, "#DAEAF4"),
            (0.52, "#B1D0E5"),
            (0.67, "#91B7D0"),
            (0.73, "#46749B"),
            (1, "#1F507B"),
        ],
    )
    mat = {(r["level"], r["openness"]): r for r in summary["levels"]}
    comp = {r["group"]: r for r in summary["paired"]}
    for i, t in enumerate(["API recall", "API use", "Reasoning", "Branching", "Pipelines"]):
        k = "L" + str(i + 1)
        y = 47.5 + i * 26
        highlight = k == "L4"
        if highlight:
            ax.add_patch(Rectangle((254, y - 12.5), 251, 25, color=MINT, lw=0))
        label(2, y, k, 7.8, TEAL if highlight else INK, True, "left")
        label(17, y, t, 7.35, TEAL if highlight else INK, highlight, "left")
        for j, x in enumerate([95, 154, 213]):
            rec = mat[k, "O" + str(j + 1)]
            n = rec["tasks"]
            pct = rec["passes"] / rec["n"] if n else 0
            bg = cmap((pct - 0.32) / 0.505) if n else "#F3F5F7"
            ax.add_patch(Rectangle((x - 29, y - 12.5), 58, 25, facecolor=bg, lw=0))
            fg = "white" if pct >= 0.68 else INK
            label(x, y - 4, f"{pct * 100:.1f}%" if n else "—", 8.35, fg, True)
            label(x, y + 5.5, f"{n} task" + ("s" if n != 1 else ""), 6.65, fg if n else MUTED)
        rec = comp[k]
        label(267, y, str(rec["tasks"]), 7.5, MUTED)
        for x, key in [(298, "p0"), (335, "p1")]:
            label(x, y, f"{100 * rec[key] / rec['n']:.1f}%", 7.5, TEAL if highlight else INK, highlight)
        if i < 4:
            line(255, y + 13, 505, y + 13, lw=0.40)
    for v in [-10, 0, 10, 20, 30]:
        line(
            X(v),
            35,
            X(v),
            164,
            "#8298AA" if v == 0 else RULE,
            0.75 if v == 0 else 0.45,
            ls="-" if v == 0 else ":",
        )
    for i in range(5):
        y = 47.5 + i * 26
        r = comp[f"L{i + 1}"]
        d = r["change"]
        c = TEAL if r["lower"] > 0 else (RUST if r["upper"] < 0 else BLUE)
        line(X(r["lower"]), y, X(r["upper"]), y, c, 1.35 if i == 3 else 0.92)
        for endpoint in (r["lower"], r["upper"]):
            line(X(endpoint), y - 2.35, X(endpoint), y + 2.35, c, 0.85)
        ax.scatter([X(d)], [y], s=34 if i == 3 else 21, c=c, edgecolor="white", linewidth=0.55, zorder=5)
        label(489, y, f"{d:+.1f}".replace("-", "−"), 8.3, c, True)
    save(fig, directory, "heatmap")


def timeline(summary, directory):
    """Track the best observed score within each group, by model date."""
    rows = summary["timeline"]
    origin = datetime.date(2025, 12, 1)

    def days(s):
        return (datetime.date.fromisoformat(s) - origin).days

    def point(r):
        return days(r["version_date"]), 100 * int(r["passed"]) / int(r["n"])

    # The open-weight group is the nine checkpoints in the model-size analysis.
    open_names = {
        "DeepSeek V3.2",
        "DeepSeek V4.1 Flash",
        "Kimi K2.5",
        "Kimi K2.6",
        "Kimi K3.1 Pro",
        "GLM 5.3",
        "GLM 5.4",
        "MiniMax M2.5",
        "MiniMax M3",
    }

    def group(r):
        return r["configuration"] in open_names

    fig = plt.figure(figsize=(7.02, 2.65))
    ax = fig.add_axes([0.037, 0.106, 0.954, 0.786], xlim=(-35, 416), ylim=(36, 96))
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_yticks([40, 50, 60, 70, 80, 90])
    ax.grid(axis="y", color=RULE, lw=0.5)
    ax.tick_params(length=0, pad=3, labelsize=7.35, colors=MUTED)
    ax.set_xticks(
        [0] + [days(f"2026-{m:02d}-01") for m in range(2, 13, 2)],
        ["Dec 2025", "Feb 2026", "Apr", "Jun", "Aug", "Oct", "Dec"],
    )
    ax.text(
        0,
        1.09,
        "First-turn pass rate (%)",
        va="center",
        transform=ax.transAxes,
        color=INK,
        fontsize=8.8,
        weight="bold",
    )
    style = {
        False: (BLUE, "o", "Other hosted models", "-"),
        True: (TEAL, "D", "Open-weight models", (0, (4, 2))),
    }
    best = []
    for g, x in [(True, 0.496), (False, 0.77)]:
        color, marker, title, ls = style[g]
        ax.plot(
            [x, x + 0.058],
            [1.09] * 2,
            transform=ax.transAxes,
            color=color,
            linestyle=ls,
            lw=1.05,
            clip_on=False,
        )
        ax.plot(
            [x + 0.029],
            [1.09],
            marker=marker,
            ms=5.4,
            mec="white",
            mew=0.7,
            color=color,
            transform=ax.transAxes,
            clip_on=False,
        )
        ax.text(x + 0.069, 1.09, title, fontsize=7.55, va="center", color=INK, transform=ax.transAxes)
        records = []
        for r in sorted([r for r in rows if group(r) == g], key=point):
            if not records or point(r)[1] > point(records[-1])[1]:
                records.append(r)
        best.extend(records)
        xs, ys = map(list, zip(*(point(r) for r in records)))
        end = max(point(r)[0] for r in rows) + 10
        ax.step(xs + [end], ys + [ys[-1]], where="post", color=color, lw=1.05, ls=ls, zorder=2)
    # Use the unrounded scores at the two dates discussed in RQ1.
    for day in [days("2026-07-31"), end]:
        low, high = [
            max(point(r)[1] for r in best if group(r) == g and point(r)[0] <= day) for g in (True, False)
        ]
        ax.plot([day, day], [low, high], color="#A8BCCB", lw=0.56, zorder=2.5)
        for y in [low, high]:
            ax.plot([day - 2.2, day + 2.2], [y, y], color="#A8BCCB", lw=0.62)
        ax.annotate(
            f"{high - low:.1f} pp",
            (day, (high + low) / 2),
            xytext=(3.4, -2.5 if day != end else 0),
            textcoords="offset points",
            va="center",
            ha="left",
            fontsize=7.1,
            color="#60798D",
            zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.55),
        )
    pos = {
        "DeepSeek V3.2": (2, 9, "center"),
        "GPT-5.2 Codex": (-7, 5, "right"),
        "Kimi K2.5": (7, -7, "left"),
        "Claude Opus 4.6": (-7, 1, "right"),
        "MiniMax M2.5": (7, 2, "left"),
        "GPT-5.3 Codex": (6, -1, "left"),
        "GPT-5.4": (6, -2, "left"),
        "Kimi K2.6": (7, -7, "left"),
        "MiniMax M3": (-6, -5, "right"),
        "Qwen3.7 Plus": (-2, 8, "center"),
        "GPT-5.6 Sol": (-6, -7, "right"),
        "Claude Opus 5": (0, 9, "center"),
        "GLM 5.3": (-2, -9, "center"),
        "GPT-6 Astra": (5, 0, "left"),
        "Claude Opus 5.5": (-6, 0, "right"),
        "Kimi K3.1 Pro": (-5, -11.5, "right"),
        "Qwen4 Max": (-1, -10, "center"),
        "GLM 5.4": (-11.5, 8, "center"),
        "MiniMax M4": (1, -9, "center"),
        "DeepSeek V4.1 Flash": (-6, -5, "right"),
    }
    assert set(pos) == {r["configuration"] for r in rows}
    labels = []
    for r in rows:
        name = r["configuration"]
        x, y = point(r)
        dx, dy, align = pos[name]
        color, marker, _, _ = style[group(r)]
        label = name.removeprefix("Claude ")
        key = name in {"Claude Opus 4.6", "Claude Opus 5", "GLM 5.4", "DeepSeek V3.2", "Kimi K2.6"}
        if key:
            label += f"  {y:.1f}"
        ax.scatter(
            [x],
            [y],
            marker=marker,
            s=(37 if key else 24) * (0.81 if group(r) else 1),
            color=color,
            edgecolor="white",
            linewidth=0.65,
            zorder=6,
        )
        labels.append(
            ax.annotate(
                label,
                (x, y),
                xytext=(dx, dy),
                textcoords="offset points",
                va="center",
                ha=align,
                color=color if key else INK,
                fontsize=7.25,
                weight="bold" if key else "normal",
                zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.32),
            )
        )
    fig.canvas.draw()
    boxes = [l.get_window_extent(fig.canvas.get_renderer()).expanded(1.015, 1.05) for l in labels]
    for i, b in enumerate(boxes):
        if not (fig.bbox.contains(b.xmin, b.ymin) and fig.bbox.contains(b.xmax, b.ymax)):
            print("Inspect margin", labels[i].get_text())
        for j in range(i):
            if b.overlaps(boxes[j]):
                print("Inspect adjacent labels", labels[i].get_text(), labels[j].get_text())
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
        ax.text(
            x, y, t, fontsize=sz, ha=align, va="center", weight="bold" if b else "normal", color=color
        )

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
            color="#92AABB" if y in (43, 138) else RULE,
            lw=0.65 if y in (43, 138) else 0.45,
        )
    ax.add_patch(Rectangle((1, 118.5), 504, 19, fc=MINT, lw=0))
    ax.plot([19, 19], [71, 115], color=RULE, lw=0.6)
    for j, key in enumerate(("Opus 4.6", "Qwen4 Max", "GPT-6 Astra", "All three")):
        y = [77, 93, 109, 128][j]
        if j in (1, 3):
            text(2, y, "P2" if j == 3 else "P1", 7.6, TEAL if j == 3 else BLUE, True, "left")
        text(25, y, key, 7.8, TEAL if j == 3 else INK, j == 3, "left")
        for x, mol in zip(centers, summary["example"]):
            rank = mol["ranks"][j]
            if rank == 1:
                ax.add_patch(Rectangle((x - 22, y - 6.7), 44, 13.4, fc=BLUE if j < 3 else TEAL, lw=0))
            text(
                x,
                y,
                str(rank) if rank else "–",
                8.3,
                "white" if rank == 1 else (INK if rank else "#849BAB"),
                rank == 1 or (j == 3 and bool(rank)),
            )
    for x, mol in zip(centers, summary["example"]):
        structure(x, mol["paths"])
        text(x, 36, mol["name"], 7.0, INK, True)
        text(x, 50, f"{mol['qed']:.4f}", 7.15, MUTED)
        text(x, 61, f"{mol['tpsa']:.2f}", 7.15, MUTED)
    save(fig, directory, "ranking")


def transition_counts(keyed, models, fresh, tasks):
    """Use the dialogue baseline when available, otherwise the scored P0 response."""
    import collections

    def judgments(r):
        return (
            r["primary"],
            r["judge"],
            r["judge"] if r["rule_state"] == "insufficient" else r["rules"],
        )

    totals = [collections.Counter() for _ in range(3)]
    for model in models:
        first = "dialogue_P0" if model in fresh else "P0"
        for task in tasks:
            a = judgments(keyed[first, model, task])
            b = judgments(keyed["P1", model, task])
            if any(v not in ("0", "1") for v in a + b):
                raise ValueError("Incomplete dialogue judgment")
            for counts, before, after in zip(totals, a, b):
                counts[before + after] += 1
                if a[0] == "0" and b[0] == "1":
                    counts["corrected_" + before + after] += 1
    return dict(n=len(models) * len(tasks), counts=totals)


def followups(summary, directory):
    block = summary["transitions"]
    counts = block["counts"]
    n = block["n"]
    fixes = counts[0]["01"]
    names = ("Human (H)", "Astra", "Astra-Adj.")
    width, height = 244, 186
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis("off")

    def text(x, y, title, size=7.5, color=INK, bold=False, align="center"):
        ax.text(
            x,
            y,
            title,
            fontsize=size,
            color=color,
            weight="bold" if bold else "normal",
            ha=align,
            va="center",
        )

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, fc=color, lw=0))

    text(1, 6, f"(a)  First follow-up in {n} conversations", 8.45, INK, True, "left")
    ax.plot([1, 243], [15, 15], lw=0.62, color=RULE)
    for x, k, c in [
        (1, "Method", INK),
        (102, "Pass → Fail", RUST),
        (176, "Fail → Pass", TEAL),
        (229, "Net", INK),
    ]:
        text(x, 24.5, k, 7.5, c, True, "left" if x == 1 else "center")
    zero = 144
    scale = min(82 / max(c["10"] for c in counts), 61 / max(c["01"] for c in counts))
    for i, (name, c) in enumerate(zip(names, counts)):
        y = 41 + 19 * i
        text(1, y, name, 7.55, bold=i == 0, align="left")
        for k, sign, color in (("10", -1, RUST), ("01", 1, TEAL)):
            length = c[k] * scale
            box(zero, y - 6.3, sign * length, 12.6, color)
            inside = length > len(str(c[k])) * 5.2 + 3
            text(
                zero + sign * (length / 2 if inside else length + 7),
                y,
                str(c[k]),
                7.7,
                "white" if inside else color,
                True,
            )
        change = c["01"] - c["10"]
        text(229, y, f"{change:+d}".replace("-", "−"), 8.25, TEAL if change > 0 else RUST, True)
    ax.plot([zero, zero], [33, 88], lw=0.8, color="white")
    text(1, 103, f"(b)  How the {fixes} corrections were scored", 8.3, INK, True, "left")
    ax.plot([1, 243], [112, 112], lw=0.62, color=RULE)
    keys = ("00", "10", "01", "11")
    for idx, label in enumerate(["Both fail", "Pass → Fail", "Fail → Pass", "Both pass"]):
        text(80 + 46.6 * idx, 123, label, 6.7, TEAL if idx == 2 else INK, True)
    for i, name in enumerate(names[1:]):
        y = 144 + i * 26
        text(1, y, name, 7.55, align="left")
        for j, k in enumerate(keys):
            value = counts[i + 1]["corrected_" + k]
            x = 80 + 46.6 * j
            shade = min(1.0, value / (fixes * 0.5))
            anchors = [MINT, "#ACE0D7", TEAL] if k == "01" else [PALE, "#B8D1E5", BLUE]
            fill = LinearSegmentedColormap.from_list("cases", anchors)(float(shade))
            box(x - 22.8, y - 12, 45.6, 24, fill)
            text(x, y, str(value), 9, "white" if shade > 0.78 else INK, True)
    save(fig, directory, "followups")


def render(summary, directory):
    with mpl.rc_context(
        {"font.family": "DejaVu Serif", "pdf.fonttype": 42, "font.size": 8, "pdf.compression": 9}
    ):
        timeline(summary, directory)
        levels(summary, directory)
        followups(summary, directory)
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
    keyed = {
        (x["scope"], x["configuration"], x["task_id"]): x
        for x in records
        if x["scope"] in {"P0", "dialogue_P0", "P1"}
    }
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
    transitions = transition_counts(keyed, models, first, panel)
    for v in read("timeline.csv"):
        m = meta[v["configuration"]]
        if m not in ranked:
            continue
        counts = [int(keyed["P0", m, k]["primary"]) for k in topics]
        timeline.append(
            dict(
                configuration=v["configuration"],
                version_date=v["version_date"],
                passed=sum(counts),
                n=len(counts),
            )
        )

    def paired_change(keys, label):
        # Both turns and all models travel together in each task resample.
        x, y = (
            np.array(
                [
                    [
                        int(keyed["dialogue_P0" if t == "P0" and m in first else t, m, k]["primary"])
                        for m in models
                    ]
                    for k in keys
                ]
            )
            for t in ("P0", "P1")
        )
        delta = (y - x).mean(axis=1)
        draws = np.random.default_rng(42).choice(delta, size=(10000, len(delta))).mean(axis=1)
        lo, hi = np.quantile(draws, [0.025, 0.975])
        return dict(
            group=label,
            tasks=len(keys),
            n=x.size,
            p0=int(x.sum()),
            p1=int(y.sum()),
            change=100 * delta.mean(),
            lower=100 * lo,
            upper=100 * hi,
        )

    # Weight the O1-O2 difference by each level's share of all benchmark tasks.
    rng = np.random.default_rng(20261223)
    adjusted = 0.0
    draws = np.zeros(10000)
    for level in sorted({k[:2] for k in topics}):
        weight = sum(k.startswith(level + "Q") for k in topics) / len(topics)
        for o in ("O1", "O2", "O3"):
            group = [x for x in main if x["task_id"].startswith(level + "Q") and x["openness"] == o]
            ids = sorted({x["task_id"] for x in group}, key=lambda k: int(k.split("Q")[1]))
            levels.append(
                dict(
                    level=level,
                    openness=o,
                    tasks=len(ids),
                    n=len(group),
                    passes=sum(int(x["primary"]) for x in group),
                )
            )
            if o in ("O1", "O2"):
                values = [np.mean([int(keyed["P0", m, k]["primary"]) for m in ranked]) for k in ids]
                coefficient = weight if o == "O1" else -weight
                adjusted += coefficient * np.mean(values)
                draws += coefficient * rng.choice(values, (len(draws), len(ids))).mean(axis=1)
        keys = [k for k in panel if k.startswith(level + "Q")]
        paired.append(paired_change(keys, level))
    lo, hi = np.quantile(draws, [0.025, 0.975])
    intervals = dict(
        adjusted_gap_pp=dict(change=100 * adjusted, lower=100 * lo, upper=100 * hi),
        follow_up_pp=paired_change(panel, "all"),
    )
    example = json.loads((base / "figures/ranking_example.json").read_text())
    return dict(
        levels=levels,
        paired=paired,
        timeline=timeline,
        example=example,
        intervals=intervals,
        transitions=transitions,
    )


if __name__ == "__main__":
    summary = from_decisions()
    directory = Path(sys.argv[1])
    render(summary, directory)
    (directory / "intervals.json").write_text(json.dumps(summary["intervals"], indent=2) + "\n")
