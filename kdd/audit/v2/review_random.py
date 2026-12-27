"""Generate repeated trials for tasks with stochastic outputs."""
import ast

from audit.v2 import review_outputs as base, review_nulls

TASKS = {f"L2Q{q}" for q in (15, 16, 17, 18, 35, *range(37, 45))} | {
    "L3Q40", "L3Q41", "L3Q42", "L3Q43", "L4Q54", "L4Q56"
}
# Fixed probes by task, shared by all submitters. They never replace the sealed examples.
PROBES = {
    "L2Q39": ("COC", "NCO", "CC(C)O", "CC(C)CO", "CC(C)CN", "CC(C)(C)CO"),
    "L2Q38": ("Cc1ccccc1", "CCc1ccccc1"),
    "L2Q40": ("CC(C)CO",),
    "L3Q41": ("CC(C)CO",),
}
SEEDS = 60
VERSION = "random-1"
PARAMS = {"num_atoms_to_perturb":1, "num_bonds_to_perturb":1, "max_bond_order":3, "max_atom_valence":4}


def supplemental_params(k, stage, src):
    if k not in ("L3Q40","L3Q41","L3Q42","L3Q43") or stage != "P0":
        return {}
    f = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name=="level_function")
    names = [a.arg for a in f.args.args]
    if not names or names[0] != "mol" or not set(names[1:]) <= PARAMS.keys():
        return {}
    return {name: PARAMS[name] for name in names[1:]}


def inputs(k, s):
    original = list(dict.fromkeys(tuple(a) for a in base.cases(k, 42, s)))
    more = [(m,) for m in PROBES.get(k, ()) if (m,) not in original]
    return original + more, len(original)


def seed_arg(src, nargs):
    tree = ast.parse(src)
    f = next(n for n in reversed(tree.body) if isinstance(n, ast.FunctionDef) and n.name == "level_function")
    pos = [a.arg for a in f.args.posonlyargs + f.args.args]
    names = pos[max(nargs, len(f.args.posonlyargs)):] + [a.arg for a in f.args.kwonlyargs]
    return next((key for key in ("seed", "random_seed") if key in names), "")


def seeded_worker(arg, offset=0, trace=False):
    if arg not in ("", "seed", "random_seed"):
        raise ValueError("Unknown seed keyword")
    block = "    random.seed(42+i)\n    np.random.seed(42+i)"
    assert base.WORKER.count(block) == 1
    worker = (review_nulls.WORKER if trace else base.WORKER).replace(block, f"""    seed=(i+{offset})%{SEEDS}
    random.seed(seed)
    np.random.seed(seed)
    rdBase.SeedRandomNumberGenerator(seed)""")
    # review_shapes inserts the SMILES -> Mol conversion immediately before this call.
    if arg:
        worker = worker.replace("return func(*args)", f"return func(*args,{arg}=seed)")
    return worker


def review_signal(signal, choice):
    return (choice == "no" and signal in ("swap", "swap_rejected", "alternative")) or (
        choice == "yes" and signal in ("counterexample", "check_edit")
    )
