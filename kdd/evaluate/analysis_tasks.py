"""Reproducible worked examples for data analysis and multi-objective tasks."""

import random
from functools import lru_cache
from itertools import combinations

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors as D
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

from .chemistry import fp, mol, passes, properties, substitute
from .methods import MORGAN


def scaffold_split(strings, seed):
    """Subset-sum over whole scaffold groups gives the closest nonempty 20% test set."""
    groups = {}
    for i, s in enumerate(strings):
        groups.setdefault(MurckoScaffoldSmiles(smiles=s), []).append(i)
    order = list(groups.values())
    random.Random(seed).shuffle(order)
    choices = {0: []}
    for group in order:
        for n, indices in list(choices.items()):
            choices.setdefault(n + len(group), indices + group)
    n = len(strings)
    split = min((i for i in choices if 0 < i < n), key=lambda i: abs(i - n / 5))
    test = sorted(choices[split])
    return sorted(set(range(n)) - set(test)), test


def supervised(key, stage, seed, strings, *args):
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
    from sklearn.metrics import r2_score

    train, test = scaffold_split(strings, seed)
    result = dict(train=train, test=test, seed=seed)
    if key == "L3Q71":
        return result
    y = np.asarray(args[0])

    def features(pool):
        features = np.array([list(fp(s)) for s in pool])
        if key == "L5Q54":
            features = np.column_stack([features, [list(properties(s).values()) for s in pool]])
        return features

    x = features(strings)
    is_class = key == "L5Q55"
    learner = RandomForestClassifier if is_class else RandomForestRegressor
    model = learner(n_estimators=40, n_jobs=1, random_state=seed).fit(x[train], y[train])
    pred = model.predict(x[test])
    result.update(
        model=learner.__name__,
        trees=40,
        features=MORGAN,
        truth=y[test].tolist(),
        predicted=pred.tolist(),
        validation="20% scaffold-grouped holdout, no tuning",
    )
    if is_class:
        result["accuracy"] = float(np.mean(pred == y[test]))
    else:
        result["rmse"] = float(np.sqrt(np.mean((pred - y[test]) ** 2)))
        result["r2"] = float(r2_score(y[test], pred))
    if key == "L5Q54":
        result.update(
            descriptors=list(properties(strings[0])), new=model.predict(features(args[1])).tolist()
        )
    return result


def domain(key, stage, seed, train, query):
    def distance(a, b):
        x, y = map(np.asarray, (a, b))
        return 1 - np.logical_and(x, y).sum() / max(1, np.logical_or(x, y).sum())

    loo = [min(distance(u, v) for j, v in enumerate(train) if i != j) for i, u in enumerate(train)]
    limit = float(max(loo))
    distances = [float(min(distance(u, v) for v in train)) for u in query]
    return dict(
        method="nearest Tanimoto distance, maximum leave-one-out training distance",
        boundary=limit,
        distances=distances,
        inside=[x <= limit for x in distances],
    )


def fragments(s):
    m = mol(s)
    choices = {}
    for bond in m.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        parts = Chem.GetMolFrags(
            Chem.FragmentOnBonds(m, [bond.GetIdx()], dummyLabels=[(0, 0)]), asMols=True
        )
        if len(parts) != 2:
            continue
        for core, change in [parts, parts[::-1]]:
            if core.GetNumHeavyAtoms() > change.GetNumHeavyAtoms():
                choices[Chem.MolToSmiles(core)] = Chem.MolToSmiles(change)
    return choices


def matched_pairs(key, stage, seed, first, second):
    strings, activities = ([first, second], [0, 0]) if key == "L3Q57" else (first, second)
    pieces = [fragments(s) for s in strings]
    pairs = []
    for i, j in combinations(range(len(strings)), 2):
        for core in sorted(pieces[i].keys() & pieces[j].keys()):
            a, b = pieces[i][core], pieces[j][core]
            if a != b:
                pairs.append(dict(indices=[i, j], core=core, removed=a, added=b))
                if key == "L5Q56":
                    pairs[-1]["delta"] = activities[j] - activities[i]
    method = (
        "one non-ring single bond cut, shared core larger than variable fragment, * marks attachment"
    )
    if key == "L3Q57":
        return dict(method=method, transforms=pairs)
    return dict(method=method, best=max(pairs, key=lambda r: abs(r["delta"]), default=None))


def violations(s):
    p = properties(s)
    return sum(p[k] > limit for k, limit in [("MW", 500), ("LogP", 5), ("HBD", 5), ("HBA", 10)])


def improve(key, stage, seed, s):
    rng = random.Random(seed)
    history = []
    for _ in range(10):
        m = mol(s)
        atoms = list(range(m.GetNumAtoms()))
        rng.shuffle(atoms)
        variants = []
        for i in atoms:
            for symbol in ("C", "O", "N", "F"):
                if m.GetAtomWithIdx(i).GetSymbol() == symbol:
                    continue
                rw = Chem.RWMol(m)
                rw.ReplaceAtom(i, Chem.Atom(symbol))
                if not Chem.SanitizeMol(rw, catchErrors=True):
                    variants.append(Chem.MolToSmiles(rw))
            if variants:
                break
        proposal = rng.choice(variants)
        accepted = violations(proposal) < violations(s)
        history.append(dict(current=s, proposal=proposal, accepted=accepted))
        if accepted:
            s = proposal
    return dict(final=s, history=history)


def growth(key, stage, seed, strings):
    pool = sorted({p for s in strings for p in substitute(s, ["C", "N", "O", "F"])})
    kept = [s for s in pool if passes(s, "PAINS")]
    return dict(
        generated=pool, kept=kept, best=min(kept, key=lambda s: abs(D.MolLogP(mol(s)) - 2), default=None)
    )


def evolve(key, stage, seed, s):
    """An elitist genetic algorithm over substituents at two sites on the input."""
    from rdkit.Contrib.SA_Score.sascorer import calculateScore

    rng = random.Random(seed)
    base = mol(s)
    sites = [a.GetIdx() for a in base.GetAtoms() if a.GetAtomicNum() == 6 and a.GetTotalNumHs()][:2]
    alphabet = [None, "F", "Cl", "N", "O", "C"]

    @lru_cache(None)
    def score(genes):
        rw = Chem.RWMol(base)
        for site, symbol in zip(sites, genes):
            if symbol:
                rw.AddBond(site, rw.AddAtom(Chem.Atom(symbol)), Chem.BondType.SINGLE)
        Chem.SanitizeMol(rw)
        return dict(
            smiles=Chem.MolToSmiles(rw), QED=D.qed(rw), LogP=D.MolLogP(rw), SA=calculateScore(rw)
        )

    def costs(genes):
        r = score(genes)
        return (-r["QED"], abs(r["LogP"] - 2), r["SA"])

    def dominates(a, b):
        return all(x <= y for x, y in zip(costs(a), costs(b))) and costs(a) != costs(b)

    def front(pop):
        return list(
            {score(g)["smiles"]: score(g) for g in pop if not any(dominates(t, g) for t in pop)}.values()
        )

    def random_gene():
        return tuple(rng.choice(alphabet) for _ in sites)

    pop = [tuple(None for _ in sites)] + [random_gene() for _ in range(9)]
    initial = front(pop)
    history = [[score(g)["smiles"] for g in pop]]
    for _ in range(5):
        elite = sorted(pop, key=lambda g: sum(dominates(t, g) for t in pop))[:5]
        pop = elite.copy()
        for _ in range(5):
            a, b = rng.sample(elite, 2)
            child = list(a[:1] + b[1:])
            child[rng.randrange(len(sites))] = rng.choice(alphabet)
            pop.append(tuple(child))
        history.append([score(g)["smiles"] for g in pop])
    return dict(initial=initial, final=front(pop), history=history, generations=5)
