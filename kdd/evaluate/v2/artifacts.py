"""Read back the actual files used by the tasks requiring artifacts."""

import csv
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

from rdkit import Chem

from .chemistry import canon, properties, similarities


def run_export(key, args, invoke):
    """invoke receives materialized positional arguments and returns a native value."""
    with TemporaryDirectory() as folder:
        root = Path(folder)
        if key == "L4Q63":
            source, target = root / "input.csv", root / "output.csv"
            with source.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow(["SMILES"])
                writer.writerows([[s] for s in args[0]])
            invoke([str(source), str(target)])
        elif key in ("L2Q28", "L2Q29", "L2Q30"):
            ext = {"L2Q28": "sdf", "L2Q29": "pdb", "L2Q30": "mol"}[key]
            target = root / f"molecule.{ext}"
            invoke([args[0], str(target)])
        else:
            return invoke(list(args))
        if not target.is_file() or target.is_symlink() or target.stat().st_size > 2_000_000:
            raise ValueError("Missing or invalid exported file")
        if key == "L4Q63":
            text = target.read_text(encoding="utf-8-sig")
            reader = csv.DictReader(StringIO(text), strict=True)
            return {"header": reader.fieldnames, "rows": list(reader)}
        if ext == "sdf":
            records = list(Chem.SDMolSupplier(str(target)))
            m = records[0] if len(records) == 1 else None
        elif ext == "mol":
            m = Chem.MolFromMolFile(str(target))
        else:
            m = Chem.MolFromPDBFile(str(target))
        if m is None:
            raise ValueError("Unreadable molecular file")
        return Chem.MolToSmiles(m)


def csv_export(source, target):
    rows = {}
    with open(source, encoding="utf-8-sig", newline="") as stream:
        for r in csv.DictReader(stream):
            try:
                s = canon(r["SMILES"])
            except ValueError:
                continue
            rows[s] = {"SMILES": s, **properties(s)}
    with open(target, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=["SMILES", "MW", "LogP", "TPSA", "QED"], extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(sorted(rows.values(), key=lambda r: -r["QED"]))


def plot(strings, heat=False):
    import matplotlib as mpl
    from matplotlib.backends.backend_svg import FigureCanvasSVG
    from matplotlib.figure import Figure

    sim = similarities(strings)
    scores = [properties(s)["QED"] for s in strings]
    fig = Figure(figsize=(6, 5), layout="constrained")
    FigureCanvasSVG(fig)
    positions = list(range(len(strings)))
    result = dict(index=positions, qed=scores, method="Morgan radius 2, 2048 bits, Tanimoto")
    if heat:
        ax, side = fig.subplots(1, 2, width_ratios=[12, 1], sharey=True)
        ax.imshow(sim, vmin=0, vmax=1, aspect="auto")
        ax.set_title("Tanimoto similarity")
        ax.set(xticks=positions, yticks=positions)
        side.imshow([[v] for v in scores], vmin=0, vmax=1, aspect="auto")
        side.set(xticks=[], title="QED")
        result["similarity"] = sim.tolist()
    else:
        x = ((sim.sum(axis=1) - 1) / (len(strings) - 1)).tolist()
        ax = fig.subplots()
        ax.scatter(x, scores)
        for i in positions:
            ax.annotate(str(i), (x[i], scores[i]), (3, 3), textcoords="offset points")
        ax.set(xlabel="Mean Tanimoto similarity", ylabel="QED")
        result["mean_similarity"] = x
    with mpl.rc_context({"svg.hashsalt": "molvibench-v2", "svg.fonttype": "none"}):
        buf = StringIO()
        fig.savefig(buf, format="svg", metadata={"Date": None})
    result["svg"] = buf.getvalue()
    return result
