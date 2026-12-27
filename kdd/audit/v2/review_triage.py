"""Classify execution errors and dependency failures."""

import re

from audit.v2 import review_nulls as nulls, review_outputs as base

PIN = "2025.03.3"
OTHER = ("2024.09.6", "2026.03.1")
CLASSES = {
    "Mol",
    "RWMol",
    "Atom",
    "Bond",
    "RingInfo",
    "ChemicalReaction",
    "MCSResult",
    "ExplicitBitVect",
    "FilterCatalogParams",
    "SigFactory",
    "Conformer",
    "QueryAtom",
    "QueryBond",
    "SparseBitVect",
    "MolBundle",
    "FingerprintGenerator64",
    "SanitizeFlags",
    "SubstructMatchParameters",
    "EmbedParameters",
    "MolDraw2DCairo",
    "MolDraw2DSVG",
}
LIBRARIES = {"rdkit", "selfies", "numpy", "sklearn", "pandas", "matplotlib"}


def library(name):
    return name.split(".")[0] in LIBRARIES


def signature(row):
    """Use direct errors or a proven return inside the handler, never earlier catches."""
    if row.get("error"):
        typ, _, msg = row["error"].partition(" · ")
    elif row.get("value") is None and row.get("cause", {}).get("kind") == "caught":
        err = row["cause"]["error"]
        typ, msg = err["type"], err["message"]
    else:
        return ""
    if typ == "AttributeError":
        m = re.fullmatch(r"(?:module|type object) '([\w.]+)' has no attribute '(\w+)'", msg)
        if not m:
            m = re.fullmatch(r"'([\w.]+)' object has no attribute '(\w+)'", msg)
        if m and (library(m[1]) or m[1] in CLASSES):
            return f"attribute {m[1]}.{m[2]}"
    if typ == "ImportError":
        m = re.match(r"cannot import name '(\w+)' from '([\w.]+)'", msg)
        if m and library(m[2]):
            return f"import {m[2]}.{m[1]}"
    if typ == "ModuleNotFoundError":
        m = re.match(r"No module named '([\w.]+)'", msg)
        # Missing an entire dependency can be an environment issue.
        if m and "." in m[1] and library(m[1]):
            return "module " + m[1]
    if typ == "ArgumentError" and "did not match C++ signature" in msg:
        m = re.search(r"Python argument types in\s+([\w.]+)\(([^)\n]*)\)", msg)
        # Do not blame code for the fixture's choice of SMILES, container, or arity.
        if m and (library(m[1]) or m[1].split(".")[0] in CLASSES):
            types = {a.strip() for a in m[2].split(",")}
            if types.intersection(CLASSES) and not types.intersection(
                {"str", "list", "dict", "tuple", "NoneType"}
            ):
                return f"signature {m[1]}({m[2]})"
    return ""


def classify(entry, result, card):
    if entry["length"]:
        return "length"
    if entry["turn"] == "chemistry":
        return "qa"
    if result.get("source") != entry["turn"]:
        return "previous"
    rows = result.get("rows", [])
    if not rows:
        return "no_code"
    if result.get("unbound") or all(
        "level_function()" in x.get("error", "") and "positional argument" in x["error"] for x in rows
    ):
        return "unbound"
    if any("error" in x for x in rows):
        return "error"
    if any(x.get("value") is None for x in rows):
        return "null"
    if not result.get("binding", {}).get("comparable", True):
        if result["binding"].get("summary"):
            return "summary"
        return "interface"
    if card["pending"] or len(card["examples"]) != len(rows) or any("matches" not in x for x in rows):
        return "no_reference"
    if any(x["matches"] is False for x in rows):
        return "different"
    if base.auto(entry["task"], entry["turn"], card, rows):
        return "pass"
    return "matched"


def worker_for(version):
    if version not in OTHER:
        raise ValueError(version)
    assert nulls.WORKER.count("rdBase.rdkitVersion!='" + PIN + "'") == 1
    return nulls.WORKER.replace(
        "rdBase.rdkitVersion!='" + PIN + "'", "rdBase.rdkitVersion!='" + version + "'"
    )


def decide(sigs, outcomes):
    if any(not values or len(values) != len(sigs) for values in outcomes):
        return "unverified_api"
    impacted = [n for n, s in enumerate(sigs) if s]
    if not impacted:
        return "unverified_api"
    if all(v[n] == sigs[n] for n in impacted for v in outcomes):
        return "api_fail"
    if any(
        v[n] == "returned" or (sigs[n].startswith("attribute rdkit.") and v[n] != sigs[n])
        for n in impacted
        for v in outcomes
    ):
        return "version"
    return "unverified_api"
