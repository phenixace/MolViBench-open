"""Resolve review-only argument shapes from the signature, task and original inputs.

No execution results or reference answers are used to select a contract. A missing
experimental condition is labelled explicitly, never treated as a lossless repack.
"""

import ast
from evaluate.interfaces import resolve
import re
from dataclasses import dataclass, field

REVISION = "binding-1"
PAIR_TASKS = {
    "L1Q34",
    "L1Q36",
    "L1Q38",
    "L2Q1",
    "L2Q2",
    "L2Q3",
    "L2Q6",
    "L2Q36",
    "L2Q55",
    "L2Q56",
    "L2Q57",
    "L3Q2",
    "L3Q3",
    "L3Q6",
    "L3Q16",
    "L3Q17",
    "L3Q18",
    "L3Q19",
    "L3Q20",
    "L3Q21",
    "L3Q22",
    "L3Q23",
    "L3Q24",
    "L3Q28",
    "L3Q35",
    "L3Q36",
    "L3Q37",
    "L3Q38",
    "L3Q44",
    "L3Q56",
    "L3Q57",
    "L3Q60",
    "L3Q61",
    "L3Q62",
    "L3Q64",
    "L3Q70",
    "L3Q72",
    "L4Q57",
    "L4Q61",
    "L4Q68",
    "L4Q72",
    "L5Q6",
    "L5Q10",
    "L5Q48",
    "L5Q55",
    "L5Q56",
    "L5Q60",
    "L5Q63",
    "L5Q64",
}
KEYS = {
    "L1Q38": [("smiles", "smarts")],
    "L2Q36": [("smiles", "threshold")],
    "L2Q56": [("molecules", "scaffold")],
    "L3Q16": [("aromatic_smiles", "alkyl_halide_smiles"), ("aromatic", "alkyl_halide")],
    "L3Q20": [("acid", "alcohol"), ("acid_smiles", "alcohol_smiles")],
    "L3Q23": [("product", "templates")],
    "L3Q28": [("substrate", "nucleophile"), ("electrophile", "nucleophile")],
    "L3Q44": [("molecule", "templates")],
    "L5Q6": [("fragment", "library")],
    "L5Q54": [
        ("train_smiles", "train_activity", "predict_smiles"),
        ("train_molecules", "train_activities", "predict_molecules"),
    ],
    "L5Q60": [("scaffold", "r_groups"), ("scaffold", "rgroups")],
}
# A default reagent can be reasonable under P0, but a different reagent changes
# the problem. Keep the original reference for context only in that case.
SINGLE = {
    "L1Q38": (1, 'SMARTS only, no test molecule'),
    "L2Q56": (0, 'Molecule list only. The function determines the scaffold.'),
    "L3Q6": (0, 'Alkyl chloride only. Water is fixed.'),
    "L3Q16": (0, 'Aromatic substrate only. The function selects the alkylating agent.'),
    "L3Q17": (0, 'Aromatic substrate only. The function selects the acylating agent.'),
    "L3Q19": (1, 'Alkene only. The function chooses the diene.'),
    "L3Q20": (0, 'Acid only. The function chooses the alcohol.'),
    "L3Q21": (0, 'Acid only. The function chooses the amine.'),
    "L3Q28": (0, 'Substrate only. The function chooses the nucleophile.'),
    "L3Q64": (0, 'Inhibitor only. Cysteine is fixed.'),
    "L3Q72": (0, 'Generated set only, no novelty reference set'),
    "L5Q10": (0, 'Queries only, no candidate library'),
}


@dataclass
class Binding:
    args: list
    note: str
    comparable: bool = True
    library: bool = False
    kwargs: dict = field(default_factory=dict)
    mol_indices: tuple = ()
    dataframe: bool = False
    mol_lists: bool = False
    conversion: str = ""
    resolved: bool = False

    @property
    def mol_first(self):
        return self.mol_indices == (0,)

    @property
    def mol_shape(self):
        if self.mol_lists:return "two_mol_lists"
        return "mols:" + ",".join(map(str, self.mol_indices)) if self.mol_indices else None

    def info(self):
        return dict(
            note=self.note,
            comparable=self.comparable,
            revision=REVISION,
            **({"resolved": True} if self.resolved else {}),
            **({"conversion": self.conversion} if self.conversion else {}),
            **({"library": True} if self.library else {}),
            **({"dataframe": True} if self.dataframe else {}),
            **({"mol_lists": True} if self.mol_lists else {}),
            **({"kwargs": self.kwargs} if self.kwargs else {}),
            **({"mol_first": True} if self.mol_first else {}),
            **({"mol_indices": list(self.mol_indices)} if self.mol_indices and not self.mol_first else {}),
        )

    def calls(self):
        from audit.review_calls import describe
        if self.conversion:
            calls = []
            for args in self.args:
                expr = [repr(x) for x in args]
                types = [type(x).__name__ for x in args]
                if self.conversion == "mol":
                    expr[0], types[0] = f"Chem.MolFromSmiles({args[0]!r})", "Mol"
                elif self.conversion == "mol_list":
                    expr[0], types[0] = f"[Chem.MolFromSmiles(s) for s in {args[0]!r}]", "list[Mol]"
                elif self.conversion == "coordinates":
                    expr[1:] = [f"np.asarray({x!r}, dtype=float)" for x in args[1:]]
                    types[1:] = ["ndarray"] * (len(args)-1)
                elif self.conversion == "fingerprints":
                    expr = [f"rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(Chem.MolFromSmiles({x!r}))" for x in args]
                    types = ["ExplicitBitVect"] * len(args)
                calls.append(dict(types=", ".join(types), text="level_function(" + ", ".join(expr) + ")"))
            return calls
        if self.mol_lists:
            return [dict(types='2 arguments · list[Mol], list[Mol]',text="level_function("+", ".join(f"[Chem.MolFromSmiles(s) for s in {v!r}]" for v in a)+")") for a in self.args]
        calls=[describe(a, self.kwargs, mol_indices=self.mol_indices) for a in self.args]
        if self.dataframe:
            for info,a in zip(calls,self.args):
                info["text"]=info["text"].replace(repr(a[0]),"pd.DataFrame("+repr(a[0])+")",1)
                info["types"]=info["types"].replace("dict","DataFrame",1)
        return calls


def halogen_binding(stage, src, args, *, alternate=False):
    """Choose a reagent from the signature, without inspecting any product."""
    if not args or any(len(row) != 1 for row in args) or stage not in ("P0", "P1"):
        return None
    f = next((x for x in reversed(ast.parse(src).body)
              if isinstance(x, ast.FunctionDef) and x.name == "level_function"), None)
    if not f or any(x is None for x in f.args.kw_defaults):
        return None
    pos = f.args.posonlyargs + f.args.args
    if not pos or len(pos) - len(f.args.defaults) > 2:
        return None
    name = pos[0].arg
    body = ast.unparse(f)
    if len(pos) == 1:
        # Explicitly documented one-argument tuple form with a string fallback.
        if (alternate and stage == "P0" and f"halogen = {name}[1]" in body
                and f"smiles = {name}[0]" in body and "halogen = 'Br'" in body):
            return Binding([((s, "Cl"),) for s, in args], 'Passed the substrate and chlorine in a tuple as declared')
        return None
    if pos[1].arg != "halogen":
        return None
    defaults = [None] * (len(pos) - len(f.args.defaults)) + f.args.defaults
    default = defaults[1]
    symbol = default.value if isinstance(default, ast.Constant) else None
    if alternate:
        if stage != "P0":
            return None
        element = "Br" if default is None or symbol in ("Cl", "Cl2") else "Cl"
    else:
        if default is not None and (stage == "P0" or symbol in ("Cl", "Cl2")):
            return None
        element = "Cl"
    if symbol in ("Cl2", "Br2"):
        element += "2"
    is_mol = ((f"isinstance({name}, Chem.Mol)" in body and f"isinstance({name}, str)" not in body) or
              (pos[0].annotation is not None and ast.unparse(pos[0].annotation) in ("Chem.Mol", "Mol")))
    note = ('P0 leaves the halogen open. This example uses ' if stage == "P0" else 'As specified in the follow-up, ') + f" halogen={element!r}"
    if is_mol:
        note += ', with an RDKit Mol substrate as declared'
    return Binding([(s, element) for s, in args], note, mol_indices=(0,) if is_mol else ())


def diels_alder_binding(stage, src, args, *, alternate=False):
    """P0 leaves the order open. P1 explicitly requires the diene first."""
    if stage != "P0" or not args or any(len(row) != 2 for row in args):
        return None
    f = next((node for node in reversed(ast.parse(src).body)
              if isinstance(node, ast.FunctionDef) and node.name == "level_function"), None)
    if not f or any(x is None for x in f.args.kw_defaults):
        return None
    names = [p.arg for p in f.args.posonlyargs + f.args.args]
    required = len(names) - len(f.args.defaults)
    if names == ["mol", "diene", "dienophile"] and required == 3:
        # No third independent reactant is provided. Never score this probe.
        checks = {ast.unparse(n) for n in ast.walk(f) if isinstance(n, ast.Call)}
        if not all(f"isinstance({name}, Chem.Mol)" in checks for name in names):
            return None
        role = 'diene' if alternate else 'dienophile'
        return Binding(
            [(d if alternate else a, d, a) for d, a in args],
            f'An extra mol argument is unspecified. To diagnose the error, a copy of {role} was used for mol, with all three arguments passed as RDKit Mol objects.',
            comparable=False, mol_indices=(0, 1, 2),
        )
    if alternate or len(names) < 2 or required > 2:
        return None
    if names[1] not in ("diene", "diene_smiles") or names[0] not in (
        "alkene", "alkene_smiles", "dienophile", "dienophile_smiles", "smiles"
    ):
        return None
    return Binding([(a, d) for d, a in args], 'Passed the dienophile first, then the conjugated diene, as declared.')


def cluster_binding(stage, src, args):
    """Supply k only when needed. Never use a TypeError or the result to pick a call."""
    if not args or any(len(row) != 1 for row in args):
        return None
    fn = next((f for f in reversed(ast.parse(src).body)
               if isinstance(f, ast.FunctionDef) and f.name == "level_function"), None)
    if not fn:
        return None
    pos = fn.args.posonlyargs + fn.args.args
    if not pos:
        return None
    names = {"k", "n_clusters", "num_clusters"}
    defaults = [None] * (len(pos) - len(fn.args.defaults)) + fn.args.defaults
    params = list(zip(pos, defaults)) + list(zip(fn.args.kwonlyargs, fn.args.kw_defaults))
    found = [(j, p.arg, default) for j, (p, default) in enumerate(params) if j and p.arg in names]
    if len(found) != 1:
        return None
    index, name, default = found[0]
    if any(j and j != index and d is None for j, (_, d) in enumerate(params)):
        return None
    if default is not None and (
        stage == "P0" or isinstance(default, ast.Constant) and default.value == 3
    ):
        return None
    note = (f'The function requires {name}. P0 leaves the cluster count open, so the example uses three clusters.'
            if stage == "P0" else f'Passed {name}=3 as requested')
    if index == 1 and len(pos) > 1:
        return Binding([(molecules, 3) for (molecules,) in args], note)
    if index >= len(fn.args.posonlyargs):
        return Binding(args, note, kwargs={name: 3})
    return None


def missing_input(k, src):
    if k == "L5Q64" and ("train_smiles" in src or "train_molecules" in src):
        return 'The function needs a molecule or SMILES. The supplied fingerprints cannot recover the original molecules.'
    if k == "L5Q48" and "position" in src:
        return 'The function requires 3D pharmacophore coordinates. Names and 2D SMARTS do not specify them.'
    return ""


def adapt(k, stage, src, args):
    plan = resolve(k, stage, src, args)
    if plan:
        return Binding(plan.args, plan.note, conversion=plan.conversion, resolved=True)
    if stage=="P0" and k in {"L5Q54","L5Q55","L5Q56","L5Q63","L5Q58"} and args:
        plan=activity_inputs(k,src,args)
        if plan or k=="L5Q58":
            return plan
    if k.startswith("L3Q") and stage == "P0":
        from audit import review_l3
        if plan := review_l3.plan(k, stage, src, args):
            return plan
    if k == "L3Q19" and stage == "P0":
        plan = diels_alder_binding(stage, src, args)
        if plan:
            return plan
    if k == "L3Q13":
        return halogen_binding(stage, src, args)
    if k == "L2Q49":
        return cluster_binding(stage, src, args)
    if k not in PAIR_TASKS | {"L2Q69", "L5Q54", "L5Q59", "L5Q61"} or not args:
        return None
    n = len(args[0])
    if n < 2 or any(len(row) != n for row in args):
        return None
    f = next(
        (x for x in ast.parse(src).body if isinstance(x, ast.FunctionDef) and x.name == "level_function"),
        None,
    )
    if f is None or f.args.vararg or any(x is None for x in f.args.kw_defaults):
        return None
    params = f.args.posonlyargs + f.args.args
    count = len(params)
    if stage=="P0" and k in ("L5Q59","L5Q61") and n==3 and count>=3 and count-len(f.args.defaults)<=2:
        # Only the later turn supplies a filter table. Do not bind it to a cutoff or a file path.
        third=params[2].arg
        if third in {"top_n","similarity_threshold","output_path","cutoff","query_names","fp_type","admet_rules"}:
            if k=="L5Q59":
                return Binding([(lib,q) for lib,q,_ in args],'P0 supplies only library and query. Filter and output options retain their defaults.',False)
            mol_lists="isinstance(mol, Chem.Mol)" in src and params[0].arg=="active_query_mols" or "MolToSmiles(mol) for mol in query_molecules" in src
            return Binding([([q],lib) for q,lib,_ in args],'Passed a one-element query list with default screening parameters.',False,mol_lists=mol_lists)
    if k=="L5Q10" and stage=="P0" and n==2 and count >= 2 and count-len(f.args.defaults)<=1:
        # P0 supplies one set. A later candidate pool is not a numerical cutoff.
        if params[1].arg in {"similarity_threshold","threshold","reference","query"}:
            return Binding([(a,) for a,b in args], 'P0 supplies only the molecule set. Threshold and optional query retain their defaults.')
    if not count or count - len(f.args.defaults) <= n <= count:
        return None
    p = params[0].arg
    body = ast.unparse(f)
    keys = {x.value for x in ast.walk(f) if isinstance(x, ast.Constant) and isinstance(x.value, str)}

    def bind(note, fn, comparable=True):
        return Binding([fn(*row) for row in args], note, comparable)

    def single(note, fn, comparable=True):
        return bind(note, lambda *a: (fn(*a),), comparable)

    def mapping(names):
        return single('Packed fields into one dictionary', lambda *a: dict(zip(names, a, strict=True)))

    if k == "L2Q69" and n == 3 and count == 2:
        return bind('Combined both reactant lists into a tuple', lambda a, b, t: ((a, b), t))
    if k == "L4Q72" and n == 2 and count in (1, 4):

        def expand(s, g):
            return s, *(g[i] for i in (1, 2, 3))

        if count == 4:
            return bind('Unpacked three R-group lists by index', expand)
        names = (
            ("core_scaffold", "rgroup1", "rgroup2", "rgroup3")
            if "core_scaffold" in keys
            else ("scaffold", "r1", "r2", "r3")
        )
        return single('Passed the scaffold and three R-group sets as named fields', lambda *a: dict(zip(names, expand(*a), strict=True)))
    if count == 2 and k == "L5Q54" and n == 3:
        return bind('Paired training molecules with activities', lambda a, b, c: (list(zip(a, b, strict=True)), c))
    if k in ("L5Q59", "L5Q61") and n == 3 and count in (1, 2):
        note = "Passed the query and library as declared, with the program's threshold"
        if k == "L5Q61":
            if count == 2:
                return bind(
                    note, lambda q, lib, _: ([q] if p.endswith("s") or "list" in p else q, lib), False
                )
            qkey, lkey = (
                ("queries", "library") if "queries" in keys else ("query_molecules", "library_molecules")
            )
            return single(note, lambda q, lib, _: {qkey: [q], lkey: lib}, False)
        if count == 2:
            return bind(note, lambda lib, q, _: (lib, q), False)
        if "library" in keys:
            name = "query" if "query" in keys else "query_smiles"
            return single(note, lambda lib, q, _: {"library": lib, name: q}, False)
        if "library_smiles_list" in body:
            return single(note, lambda lib, q, _: (q, lib), False)
        if "library_path" in body:
            records = []
            for i, (_, q, _) in enumerate(args):
                path = f"library{i}.smi"
                value = {"library_path": path, "query_smiles": q} if "library_path" in keys else (q, path)
                records.append((value,))
            return Binding(records, "Wrote one library entry per line to a temporary .smi file, using the program's threshold", False, True)
        return None
    if count != 1:
        return None
    for names in KEYS.get(k, []):
        if set(names) <= keys and len(names) == n:
            return mapping(names)
    if k not in PAIR_TASKS or n != 2:
        return None
    if k == "L3Q24" and ".split('->')" in body:
        return single('Used the declared reaction arrow', lambda a, b: ".".join(a) + "->" + ".".join(b))
    if k == "L3Q24" and (
        f"isinstance({p}, str)" in body
        or not re.search(r"(?:reactants|lhs)\s*,\s*(?:products|rhs)\s*=\s*" + p + r"\b", body)
    ):
        return single('Combined reactants and products into a reaction SMILES', lambda a, b: ".".join(a) + ">>" + ".".join(b))
    if k == "L5Q48":
        if "features" in keys:
            if "position" in keys and "isinstance(feature, str)" not in body:
                return None
            return single(
                'Feature names only, without patterns', lambda name, pattern: {"features": [name]}, False
            )
        if (
            re.search(r"isinstance\(" + p + r", dict\)", body)
            and "pharmacophore" in keys
            and "MolFromSmarts(" + p + ")" not in body
        ):
            return single(
                'Passed named pharmacophore patterns without an extra library',
                lambda name, pattern: {"pharmacophore": pattern},
                False,
            )
        return single('Passed 2D SMARTS without separate feature names', lambda name, pattern: pattern, stage == "P0")
    if k in ("L5Q55", "L5Q56", "L5Q63"):
        if re.search(r"smiles_list, (?:activity_list|labels) = " + p + r"\b", body):
            return single('Packed molecule and label lists in a tuple', lambda a, b: (a, b))
        key = "label" if k == "L5Q55" else "activity"
        if (
            "smiles" in keys
            and key in keys
            and ("DataFrame" in body or "dict" in body)
            and not ("isinstance(item, (list, tuple))" in body and "isinstance(item, dict)" not in body)
        ):
            return single(
                'Built records in original molecule and label order',
                lambda a, b: [{"smiles": x, key: y} for x, y in zip(a, b, strict=True)],
            )
        return single('Paired molecules and labels in input order', lambda a, b: list(zip(a, b, strict=True)))
    if (
        k == "L2Q56"
        and "scaffold_smiles," in body
        or (k == "L3Q28" and "nucleophile_smiles, electrophile_smiles =" in body)
    ):
        return single('Packed a tuple in the declared order', lambda a, b: (b, a))
    if k in SINGLE:
        if ".split('.')" in body and k.startswith("L3") and k != "L3Q72":
            return single('Combined two reactants in dot-separated SMILES', lambda a, b: a + "." + b)
        packed = (
            re.search(r"isinstance\(" + p + r", [^)\n]*(?:tuple|list)", body)
            or p.endswith(("pair", "reactants", "inputs", "input_data"))
            or re.search(r"\w+, \w+ = " + p + r"\b", body)
        )
        if (not packed or k in {"L3Q72", "L5Q10"}) and stage == "P0":
            idx, note = SINGLE[k]
            fixed = k in ("L3Q6", "L3Q64") and all(row[1] == args[0][1] for row in args)
            return single(note, lambda a, b: (a, b)[idx], fixed)
    if k == "L3Q56" and "old_scaffold" in keys:
        return single(
            'Supplied molecule and new scaffold. The function also needs the original scaffold, unavailable separately.',
            lambda a, b: {"molecule": a, "new_scaffold": b},
            False,
        )
    if k == "L4Q61" and f"isinstance({p}, Chem.Mol)" in body and f"isinstance({p}, str)" in body:
        return single('Only one molecule was supplied. Check whether a two-molecule side-chain swap is possible.', lambda a, b: a, False)
    if k == "L5Q60" and "scaffolds" in keys and "attachment_points" in keys:
        return single(
            'Scaffold and R-groups supplied without separate atom indices', lambda a, b: {"scaffolds": [a], "r_groups": b}, False
        )
    if k == "L5Q64" and ("train_smiles" in keys or "train_molecules" in keys):
        return None
    if k == "L3Q62" and ".split('.')" in body:
        return single('Combined two reactants in dot-separated SMILES', lambda a, b: a + "." + b)
    if re.search(r"isinstance\(" + p + r", list\)", body) and not re.search(
        r"isinstance\(" + p + r", [^)]*tuple", body
    ):
        return single('Combined two arguments in a list', lambda a, b: [a, b])
    return single('Combined two arguments in a tuple', lambda a, b: (a, b))


def activity_inputs(k,src,args):
    """Pack the supplied labels with their molecules, leaving optional parameters alone."""
    fn=next((n for n in reversed(ast.parse(src).body) if isinstance(n,ast.FunctionDef) and n.name=="level_function"),None)
    if not fn or fn.args.vararg or any(v is None for v in fn.args.kw_defaults):return None
    names=[v.arg for v in fn.args.posonlyargs+fn.args.args]
    if not names:return None
    required=len(names)-len(fn.args.defaults)
    code=ast.unparse(ast.parse(src))
    if k=="L5Q58" and required<=1 and all(len(a)==1 and isinstance(a[0],str) for a in args):
        if ((names[0]=="smiles_list" and "isinstance(smiles_list, str)" not in code
             and re.search(r"isinstance\(smiles_list, (?:\()?list",code))
             or (names[0]=="population" and "population: List[str]" in code)):
            return Binding([([s],) for (s,) in args],'The population is a list of seeds, each a complete SMILES.')
        return None
    if len(names)<2:return None
    # A record-based MMP analysis may take fragmentation options after the data.
    # Passing the activities as the second positional argument overrides the cutoff.
    if (k == "L5Q56" and required <= 1 and names[0] in {"data", "records", "molecules_data"}
            and names[1] in {"max_frag_heavy_ratio", "min_pairs", "max_group_size", "max_cuts"}
            and all(len(row) == 2 and len(row[0]) == len(row[1]) for row in args)):
        return Binding(
            [(list(zip(lib, labels, strict=True)),) for lib, labels in args],
            'Paired molecules and activities in input order with default fragment filters and statistics.',
        )
    if k=="L5Q54" and required<=2 and names[0]=="train_data" and names[1] in {"test_data","test_smiles","new_smiles"}:
        if "train_data['activity']" in code and "train_data['smiles']" in code:
            frame="train_data['activity'].values" in code
            return Binding([({"smiles":a,"activity":b},c) for a,b,c in args],
                           'Passed smiles and activity columns and a separate prediction list.',dataframe=frame)
        if "for item in train_data" in code and "item.get('smiles')" in code:
            return Binding([([{"smiles":s,"activity":y} for s,y in zip(a,b,strict=True)],c) for a,b,c in args],
                           'Passed a list of training dictionaries and a separate prediction set.')
    if (k in {"L5Q55","L5Q63"} and required<=1 and names[0]=="data" and
        names[1] in {"test_fraction","test_size","frac_train","smiles_col"}):
        if "pd.DataFrame" in code:
            return Binding([({"smiles":a,"activity":b},) for a,b in args],
                           'Passed a DataFrame with smiles and activity columns and the default split.',dataframe=True)
        if "data.get('smiles'" in code and "data.get('activity'" in code:
            return Binding([({"smiles":a,"activity":b},) for a,b in args],
                           'Passed a column dictionary with the default split.')
    return None


def execution_plan(key, stage, source, inputs):
    """Use only comparable, fully specified calls in the execution diagnostic."""
    from evaluate.interfaces import Plan

    try:
        binding = adapt(key, stage, source, inputs)
    except (SyntaxError, ValueError, RecursionError):
        return None
    if not binding or not binding.comparable or binding.kwargs or binding.library:
        return None
    if binding.dataframe or binding.mol_lists or binding.mol_indices not in ((), (0,)):
        return None
    conversion = "mol" if binding.mol_indices else binding.conversion
    return Plan(binding.args, binding.note, conversion)
