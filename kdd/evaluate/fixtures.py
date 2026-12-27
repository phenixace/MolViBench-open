"""Cases that require domain-specific inputs. All keys use the original task IDs."""
import re
from copy import deepcopy
from pathlib import Path


# At least one relevant input before filling remaining slots by stratified sampling.
ANCHORS = {
    1: {
        12: 'OCC', 6: 'c1ccccc1', 7: 'CCO', 8: 'CC(=O)O', 9: 'CCN', 10: 'CCCl',
        18: 'C1CCCCC1', 19: 'C1CCCC1', 20: 'c1ccncc1', 23: '[NH4+]',
        26: 'C' * 40, 30: 'C[C@H](F)O', 35: 'C1CC', 39: 'c1ccncc1',
        40: 'CCS', 41: 'COP(=O)(O)O', 42: '[Na+].[Cl-]',
        53: 'C[C@H](F)O', 54: 'C/C=C/C', 55: '[2H]CCO', 60: 'C1CCCCCCCCCCC1',
        61: 'C1CC', 72: 'C' * 20, 73: 'C' * 40,
    },
    3: {
        1: 'CCO', 7: 'CCO', 8: 'CC=O', 9: 'CC(=O)O', 10: 'CC(=O)C',
        11: 'CCO', 12: 'C=C', 13: 'C=C', 14: 'C#C', 15: 'C#C', 29: 'CC(Br)CC',
        55: 'CC(C)(C)OC(=O)Nc1ccccc1', 63: 'C1CCCCCCCCCCC1',
    },
    4: {
        1: 'c1ccccc1', 2: 'CC(=O)O', 3: 'Nc1ccccc1', 4: 'Clc1ccccc1',
        5: 'c1ccccc1', 6: 'C=CC', 7: 'CCO', 8: 'CC(=O)CC', 9: 'c1ccccc1',
        10: 'C1CCCCC1', 11: 'CC(C)Cc1ccc(C(C)C(=O)Oc2ccccc2)cc1',
        13: 'C[C@H](O)CC', 14: 'c1ccccc1', 15: 'CC(=O)O', 16: 'c1ccccc1CN',
        17: 'CC(=O)OCC', 18: 'CC#CC', 19: 'c1ccncc1', 20: 'CC=CC',
        21: 'CC(=O)CC', 22: 'CCO', 23: 'c1ccccc1', 24: 'Nc1ccccc1',
        25: 'CC(=O)O', 26: 'CC=O', 27: 'CCCl', 28: 'c1ccccc1',
        29: 'CC(=O)OCC', 30: 'CC#N', 31: 'Oc1ccccc1', 32: 'CC=CC',
        33: 'CCCO', 34: 'c1ccccc1', 35: 'C=CC(=O)C', 36: 'c1ccncc1',
        37: 'CC(=O)CC', 38: 'CCN', 39: 'CCO', 40: 'c1ccccc1',
        41: 'CC=O', 42: 'CC#C', 43: 'CC(=O)O', 44: 'Oc1ccccc1',
        45: 'CC(=O)OCC', 46: 'Oc1ccccc1', 47: 'CCN', 48: 'C1CCOC1',
        49: 'c1ccncc1', 50: 'c1ccc(CC(F)Cl)cc1',
    },
}

# Additional positives prevent a single example from determining a conditional task.
SECOND = {
    3: {
        1: 'CCCO', 7: 'CCCO', 8: 'CCC=O', 9: 'CCC(=O)O', 10: 'CCC(=O)C',
        11: 'CCCO', 12: 'CC=C', 13: 'CC=C', 14: 'C#CC', 15: 'C#CC',
        29: 'CC(Br)C', 55: 'CC(C)(C)OC(=O)NCC',
    },
    4: {
        2: 'CCC(=O)O', 3: 'CCN', 4: 'CCBr', 7: 'CCCO', 8: 'CC(=O)C',
        11: 'CCCCCCCCCCc1ccc(Oc2ccccc2)cc1', 13: 'C[C@H](F)CC', 15: 'CCC(=O)O',
        17: 'CCC(=O)OC', 18: 'CC#C', 19: 'Cc1ccncc1', 20: 'C=CC',
        21: 'CC(=O)C', 22: 'CCCO', 24: 'CCN', 25: 'CCC(=O)O', 26: 'CCC=O',
        27: 'CCCCl', 29: 'CCC(=O)OC', 30: 'CCC#N', 31: 'Cc1ccc(O)cc1',
        32: 'CC=C', 33: 'CCO', 36: 'Cc1ccncc1', 37: 'CC(=O)C', 39: 'CCCO',
        41: 'CCC=O', 42: 'CC#CC', 43: 'CCC(=O)O', 45: 'CC(=O)OC',
        46: 'CCO', 48: 'C1CCOCC1', 49: 'Cc1ccncc1',
    },
}

AMIDE = '[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]'
REVERSE = {'hydrolysis': '[C:1](=O)[O:2][C:3]>>[C:1](=O)[OH].[OH:2][C:3]'}
EQUIV = [('CCO', 'OCC'), ('CCO', 'CCN'), ('CCO', 'COC'),
         ('c1ccccc1', 'C1=CC=CC=C1'), ('C[C@H](F)O', 'C[C@@H](F)O')]
ISOMERS = [('CCO', 'COC'), ('C[C@H](F)O', 'C[C@@H](F)O'),
           ('CCO', 'OCC'), ('CCO', 'CCN'), ('CC(C)C', 'CCCC')]
PATTERNS = [('CCO', '[OH]'), ('CCC', '[OH]'), ('NCCN', '[#7]'),
            ('c1ccccc1', 'cc'), ('CCO', '[#16]')]
BENZENE = [('c1ccccc1',), ('C1=CC=CC=C1',)]
FIXED = {
    (1, 34): EQUIV, (1, 36): ISOMERS, (1, 50): ISOMERS,
    (1, 37): [('CCO', 'CO'), ('CCO', 'N'), ('CC(=O)O', 'C(=O)O')],
    (1, 38): PATTERNS,
    (1, 52): [('CCO.[Na+].[Cl-]',), ('[Na+].[Cl-].CCO.CCCC',),
              ('[Na+].[Cl-]',), ('CCO',), ('[Na+].CC(=O)[O-]',)],
    **{(2, q): BENZENE for q in range(7, 13)},
    (2, 13): [('Cc1ccccc1',), ('c1ccccc1C',)],
    (2, 14): [('Oc1ccccc1',), ('c1ccccc1O',)],
    (2, 25): [('CCO', 'CCO'), *EQUIV],
    **{(2, q): [(s,) for s in ('CCO', 'CCN', 'CC(C)O', 'C1CCCCC1', 'CCOC')] for q in (28, 29, 30)},
    (2, 36): [('CCO', 1000.), ('CCO', -1000.), ('CCCC', 1000.), ('CCCC', -1000.)],
    (2, 39): [('CNO',), ('NCO',), ('COC',), ('CCN',), ('CNC',)],
    (2, 60): [('[Na+].[O-]c1ccccc1',), ('CC(=O)[O-].[Na+]',), ('C=C(O)C',), ('CCO',)],
    (2, 45): EQUIV,
    (2, 56): [(['Cc1ccccc1', 'Oc1ccccc1', 'Fc1ccccc1'], 'c1ccccc1')],
    (2, 62): [('CCO', '[OH:1]>>[Cl:1]'), ('CC', '[OH:1]>>[Cl:1]'),
              ('Oc1ccccc1', '[OH:1]>>[Cl:1]')],
    (2, 65): [('[*:1]c1ccc([*:2])cc1', {1: ['C', 'CC', 'O'], 2: ['F', 'Cl']})],
    (2, 68): [(s,) for s in ('AGL', 'R', 'IPT', 'G', 'ACDEF')],
    (2, 69): [(['CC(=O)O', 'CCC(=O)O'], ['CN', 'NCC'], AMIDE)],
    (2, 72): PATTERNS,
    (3, 4): BENZENE, (3, 5): BENZENE,
    **{(3, q): [('CC(=O)O', 'CCO'), ('CCC(=O)O', 'CO'), ('CCC', 'CCO')] for q in (2, 20)},
    **{(3, q): [('CC(=O)O', 'CCN'), ('CCC(=O)O', 'CN'), ('CCC', 'CCN')] for q in (3, 21)},
    (3, 6): [('CCCl', 'O'), ('CCCBr', 'O'), ('CCC', 'O')],
    (3, 16): [('c1ccccc1', 'CCl'), ('c1ccccc1', 'CCCl'), ('CC', 'CCl')],
    (3, 17): [('c1ccccc1', 'CC(=O)Cl'), ('CC', 'CC(=O)Cl')],
    (3, 18): [('CCO', 'CCBr'), ('CO', 'CCBr'), ('CC', 'CCBr')],
    (3, 19): [('C=CC=C', 'C=C'), ('C=CC=C', 'CC=C'), ('CC', 'CC')],
    **{(3, q): [(['CC(=O)O', 'CCN'], AMIDE), (['CCCC', 'CN'], AMIDE)] for q in (22, 25)},
    (3, 23): [('CC(=O)OCC', REVERSE), ('CC', REVERSE)],
    (3, 24): [(['CC(=O)O', 'CCO'], ['CC(=O)OCC', 'O']), (['CCO'], ['CC'])],
    (3, 28): [('CC=O', 'CN'), ('CCC=O', 'CN'), ('CC', 'CN')],
    (3, 35): [('C([C@@H](F)Cl)O', 'C([C@H](F)Cl)O'), ('CCO', 'CCN')],
    (3, 36): [('[C@@H](F)(C)[C@@H](O)C', '[C@@H](F)(C)[C@H](O)C'), ('CCO', 'CCN')],
    (3, 37): [('C=C[O-]', '[CH2-]C=O'), ('CCO', 'CCN')],
    (3, 38): [('CC(=O)CC', 'CC(O)=CC'), ('CCO', 'CCN')],
    (3, 39): ISOMERS,
    (3, 52): [('CCBr.O>>CCO.Br',), ('C=C.BrBr>>BrCCBr',),
              ('CCBr>>C=C.Br',), ('C=CCO>>CCC=O',)],
    (3, 53): [('CC(=O)O.CCO>>CC(=O)OCC.O',), ('C=C.[H][H]>>CC',)],
    (3, 56): [('CC(=O)Nc1ccccc1', '[*:1]c1ccncc1'), ('CC', '[*:1]c1ccncc1')],
    (3, 60): [('Brc1ccccc1', 'OB(O)c1ccccc1'), ('CC', 'CC')],
    (3, 61): [('c1ccc(N=[N+]=[N-])cc1', 'C#Cc1ccccc1'), ('CC', 'CC')],
    (3, 62): [('Brc1ccccc1', 'CC(C)N'), ('CC', 'CC')],
    (4, 12): [('CCN',), ('CCCl',), ('CCC',), ('CCCO',), ('c1ccccc1N',)],
    (4, 58): [(['[3*]OC', '[16*]c1ccccc1', '[4*]CC'], 'COc1ccccc1'),
              (['[3*]OC', '[16*]c1ccccc1', '[4*]CC'], 'CCOC')],
    (4, 59): [(['CCO', 'C1CC', 'C C O', 'N', 'C(C'],)],
    (4, 60): [('CCO', ['[OH:1]>>[Cl:1]', '[NH2:1]>>[OH:1]']),
              ('CCN', ['[OH:1]>>[Cl:1]', '[NH2:1]>>[OH:1]'])],
    (4, 61): [('c1ccc(NC(=O)C)cc1', 'c1ccnc(O)c1'), ('Cc1ccccc1', 'OC1CCCCC1')],
    (4, 63): [(str(Path(__file__).with_name("inputs").resolve() / "mixed.csv"),)],
    (4, 68): ISOMERS,
    (4, 72): [('[*:1]c1ccc([*:2])cc1[*:3]', {1: ['C', 'CC', 'F'], 2: ['O', 'N', 'Cl'], 3: ['C', 'OC']})],
    (5, 12): [(['C', 'OCC(O)C(O)C(O)C(O)C(O)CO'],), (['CCO', 'O', 'CCN'],)],
    (5, 14): [(['CCO', 'C' * 40],), (['C' * 35, 'C' * 36],)],
    (5, 15): [(['C' * 12, 'C' * 13],), (['C' * 14, 'CCCC', 'CCO'],)],
    (5, 37): [
        (['CCO', 'c1ccccc1', 'CC(=O)O', 'c1ccncc1', 'Oc1ccccc1', 'CCCC', 'CCN', 'Fc1ccccc1'],),
        (['CCO', 'CO', 'CCCO', 'CCCl', 'C1CCCCC1', 'NC1CCCCC1', 'CC(=O)N', 'CCC(=O)N'],),
        (['O=C(O)c1ccccc1O', 'c1ccncc1', 'CCC', 'CCCC', 'CCCCl', 'COC', 'CCN', 'CCO', 'CCBr'],),
    ],
    (5, 42): [(['c1ccncc1', 'c1ccccc1', 'c1ccc2[nH]ccc2c1'],)],
    (5, 46): [(['Cc1ccccc1', 'Fc1ccccc1', 'Oc1ccccc1'],)],
    (5, 45): [('O=C(O)c1ccccc1O',), ('CC(=O)Oc1ccccc1C(=O)O',)],
    (5, 60): [('c1ccc([*:1])c([*:2])c1', [['F', 'Cl', 'O', 'N', 'C'], ['C(=O)O', 'C(=O)N', 'F']])],
}


def task_cases(filepath, sampled, limit):
    path = Path(filepath)
    match = re.fullmatch(r"level(\d+)/temp(\d+)\.py", f"{path.parent.name}/{path.name}")
    if not match:
        return None
    level, q = map(int, match.groups())
    cases = FIXED.get((level, q))
    if level == 2 and q in (31, 32, 33):
        ext = {31: 'sdf', 32: 'pdb', 33: 'mol'}[q]
        cases = [(str(p.resolve()),) for p in sorted(Path(__file__).with_name("inputs").glob(f"*.{ext}"))]
        if not cases:
            raise FileNotFoundError(f"No {ext} test inputs")
    if q in ANCHORS.get(level, {}):
        smiles = [ANCHORS[level][q], 'CCC']
        if q in SECOND.get(level, {}):
            smiles.append(SECOND[level][q])
        smiles.extend(sampled)
        cases = [(s,) for s in dict.fromkeys(smiles)]
    if cases is not None:
        return [(deepcopy(list(args)), {}) for args in cases[:limit]]
    return None


def execute_case(execute, level, q, path, name, args, kwargs, timeout, seed):
    """Check the exported molecule itself for file-writing tasks, in a fresh directory."""
    if level != 2 or q not in (28, 29, 30):
        return execute(path, name, deepcopy(args), deepcopy(kwargs), timeout, seed=seed)

    from tempfile import TemporaryDirectory
    from rdkit import Chem

    extension = {28: 'sdf', 29: 'pdb', 30: 'mol'}[q]
    with TemporaryDirectory() as folder:
        target = Path(folder) / f"output.{extension}"
        result = execute(path, name, [args[0], str(target)], {}, timeout, seed=seed)
        if not result['success']:
            return result
        result['output'] = None
        if target.is_symlink() or not target.is_file() or target.stat().st_size > 2_000_000:
            return result
        try:
            if q == 28:
                records = list(Chem.SDMolSupplier(str(target)))
                mol = records[0] if len(records) == 1 else None
            elif q == 29:
                mol = Chem.MolFromPDBFile(str(target))
            else:
                mol = Chem.MolFromMolFile(str(target))
            if mol is not None:
                result['output'] = Chem.MolToSmiles(mol)
        except (OSError, ValueError, RuntimeError):
            pass
        return result
