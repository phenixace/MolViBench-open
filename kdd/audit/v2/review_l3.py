"""L3 blind replay contracts. Choose from the task and code, never from trial outputs."""

import ast

REACTIONS = set(range(1, 30)) | {44, 52, 53, 54, 55, 56, 57, 60, 61, 62, 64}
TASKS = {f"L3Q{x}" for x in REACTIONS}
REVISION = "l3-input-1"


def plan(k, stage, src, args):
    from audit.v2.review_binding import Binding

    if stage != "P0" or not args or k not in TASKS:
        return None
    fn = next((f for f in reversed(ast.parse(src).body)
               if isinstance(f, ast.FunctionDef) and f.name == "level_function"), None)
    if not fn or any(x is None for x in fn.args.kw_defaults):
        return None
    names = [p.arg for p in fn.args.posonlyargs + fn.args.args]
    required = len(names) - len(fn.args.defaults)
    body = ast.unparse(fn)
    name = names[0] if names else ""
    n = len(args[0])
    if not all(len(a)==n for a in args):
        return None

    def bind(convert, note, mols=(), comparable=True):
        return Binding([convert(*a) for a in args], note, comparable, mol_indices=mols)

    if n == 1:
        if k in ("L3Q7","L3Q10") and names == ["mol"] and "MolFromSmiles" not in body and (
                "Chem.Mol(mol)" in body or "mol.GetSubstructMatch(" in body):
            return bind(lambda s:(s,), 'Passed an RDKit Mol as declared', (0,))
        if k == "L3Q26":
            if "substrate_smiles, halogen_smiles = " + name in body and "tuple" in body:
                return bind(lambda s:((s,"ClCl"),), 'Passed alkane and ClCl as a tuple')
            if names == ["mol","radical","substituent"] and required == 3 and "Chem.Mol" in body:
                return bind(lambda s:(s,"[Cl]","[Cl]"), 'Diagnostic only · Supplied alkane, chlorine radical and substituent as Mol objects', (0,1,2),False)
        if k == "L3Q27":
            if names == ["aryl_smiles","electrophile_smiles"] and required == 2:
                return bind(lambda s:(s,"Br"), 'Added electrophile Br as declared for P0 aromatic bromination')
            if names == ["reactants","electrophile"] and 'infer_pair(' in src:
                return bind(lambda s:(s,"Br"), 'Passed substrate and Br as in the documented example')
            if names == ["input_data"] and "substrate_smiles, electrophile = input_data" in body:
                return bind(lambda s:((s,"Br"),), 'Passed a tuple with Br as electrophile in the second slot')
        if k == "L3Q29" and names == ["mol1","mol2"] and "base molecule" in body:
            return bind(lambda s:(s,"[OH-]"), 'Diagnostic only · Added a base and passed both inputs as Mol objects', (0,1),False)
        if k == "L3Q54" and names == ["mol","amino_group_idx"]:
            from rdkit import Chem
            def site(s):
                m=Chem.MolFromSmiles(s)
                nitrogen,=[a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()==7]
                return s,nitrogen
            return bind(site,'Passed a Mol and the zero-based index of the sole nitrogen',(0,))
        if k == "L3Q55" and names == ["mol","boc_group"]:
            return bind(lambda s:(s,"CC(C)(C)OC=O"),'Diagnostic only · Passed a Mol and Boc fragment SMILES for matching',(0,),False)
        return None
    if n != 2:
        return None
    if k=="L3Q16" and names==["input_mol","alkylating_agent","catalyst"] and "AlCl3" in body:
        return bind(lambda a,b:(a,b,"AlCl3"),'Passed both substrates as Mol objects with the supported AlCl3 catalyst',(0,1),False)
    if k=="L3Q23" and len(names)==2 and all(isinstance(b,dict) and len(b)==1 for _,b in args):
        if ".split(':', 1)" in body and names[1] in ("named_reverse_smarts","reaction_smarts"):
            return bind(lambda a,b:(a,":".join(next(iter(b.items())))), 'Joined the template name and SMARTS with a colon')
        if (names[1]=="reverse_reaction_smarts" and "ReactionFromSmarts(reverse_reaction_smarts)" in body
                and "reverse_reaction_smarts.items()" not in body):
            return bind(lambda a,b:(a,next(iter(b.values()))),'Diagnostic only · The interface accepts one SMARTS without a template name',(),False)
    if k=="L3Q24" and names==["reaction","check_charge"] and "check_charge=True" in body:
        return bind(lambda a,b:((a,b),),'Combined the two lists into a tuple with default charge checks')
    if k=="L3Q25" and all(isinstance(a,list) for a,b in args):
        x=next((s for s in ("reactants","reactants_smiles") if f"not isinstance({s}, str)" in body),None)
        if x and f"isinstance({x}, (list" not in body and f"isinstance({x}, list" not in body:
            return bind(lambda a,b:(".".join(a),b),'Joined reactants with a dot and retained the template')
    if k=="L3Q28" and names in (["smiles_nucleophile","smiles_electrophile"],["nucleophile","electrophile"]):
        return bind(lambda a,b:(b,a),'Passed the nucleophile before the carbonyl substrate as declared')
    if k=="L3Q61" and len(names)==1 and "alkyne_smiles, azide_smiles = "+name in body:
        return bind(lambda a,b:((b,a),),'Placed the alkyne before the azide in the tuple as declared')
    if k=="L3Q62" and names==["input_mol","input_halide","input_amine","catalyst","base","solvent","temp","time"]:
        # No unique third molecule or conditions. Supply type-valid placeholders solely
        # to identify unavailable functions. Never treat this as a scored synthesis.
        if all(x in body for x in ["Pd(OAc)2","K2CO3","DMF"]):
            return bind(lambda a,b:(a,a,b,"Pd(OAc)2","K2CO3","DMF",0,0),
                        'Diagnostic only · Reused the aryl halide as the extra mol and supplied typed placeholders. Exclude this from product scoring.',(0,1,2),False)
    if k=="L3Q56":
        from rdkit import Chem
        from rdkit.Chem.Scaffolds import MurckoScaffold
        def core(s):
            return MurckoScaffold.MurckoScaffoldSmiles(smiles=s)
        if names in (["molecule","old_scaffold","new_scaffold"],["mol_smiles","core_smiles","new_core_smiles"]):
            return bind(lambda a,b:(a,core(a),b),'Supplied the original ring scaffold by parameter name')
        if names==["input_data"] and "get('old_scaffold')" in body:
            return bind(lambda a,b:({"molecule":a,"old_scaffold":core(a),"new_scaffold":b},),'Supplied the original ring scaffold in a dictionary')
        if names==["mol","new_scaffold","side_chain_atoms"]:
            def side(a,b):
                return a,b,[atom.GetIdx() for atom in Chem.MolFromSmiles(a).GetAtoms() if not atom.IsInRing()]
            return bind(side,'Added the exocyclic side-chain index with both molecules as Mol objects',(0,1))
    return None
