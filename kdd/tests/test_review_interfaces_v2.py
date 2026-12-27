import unittest
from unittest.mock import patch

from audit.v2 import review_binding as binding, review_outputs as out, review_exports as exports
from audit.v2.review_conformers import reconcile
from audit.v2.review_calls import typed
from audit.v2.review_triage import classify


class ReviewInterfaceTests(unittest.TestCase):
    def test_scaffold_disjointness_is_separate_from_target_size(self):
        from audit.v2.review_scaffolds import partition, closest_test
        strings = ["CCO", "c1ccccc1", "CCN", "Oc1ccccc1", "c1ccncc1"]
        indices = partition(strings, [[1, 3, 4], [0, 2]])
        by_name = partition(strings, {"train": strings[1::2] + [strings[4]], "test": ["NCC", "OCC"]})
        self.assertEqual(indices["test"], by_name["test"])
        self.assertEqual(indices["overlap"], [])
        self.assertFalse(by_name["indexed"])
        self.assertEqual(closest_test([6, 5, 1]), [1])
        self.assertEqual(closest_test([7, 4, 1]), [1])
        self.assertEqual(closest_test([5, 5]), [5])
        self.assertEqual(partition(strings, [[0, 2, 3], [1, 4]])["overlap"], ["c1ccccc1"])
        self.assertEqual(partition(strings, [[0, 1, 3], [2, 4]])["overlap"], [""])
        for invalid in ([[0, 1, 2, 3, 4], []], [[0, 1, 2], [2, 4]], [[0, 1], [3, 4]]):
            self.assertIn("error", partition(strings, invalid))
        self.assertIn("error", partition(strings, dict(train_idx=[0,2], test_idx=[1,3,4],
                                                       train=[1,3,4], test=[0,2])))

    def test_reaction_replay_uses_roles_and_preserves_later_turns(self):
        alkene = [("CC=O", "CN")]
        for params in ("nucleophile, electrophile", "smiles_nucleophile, smiles_electrophile"):
            src = f"def level_function({params}): pass"
            self.assertEqual(binding.adapt("L3Q28", "P0", src, alkene).args, [("CN", "CC=O")])
            self.assertIsNone(binding.adapt("L3Q28", "P1", src, alkene))
        src = "def level_function(aryl_smiles, electrophile_smiles): pass"
        self.assertEqual(binding.adapt("L3Q27", "P0", src, [("c1ccccc1",)]).args, [("c1ccccc1", "Br")])
        self.assertIsNone(binding.adapt("L3Q27", "P0", src, [("c1ccccc1", "Cl")]))
        self.assertIsNone(binding.adapt("L3Q27", "P1", src, [("c1ccccc1",)]))
        src = "def level_function(reaction, check_charge=True): pass"
        args = [(["[Na+]"], ["[Na]"])]
        self.assertEqual(binding.adapt("L3Q24", "P0", src, args).args, [(args[0],)])

    def test_explicit_hydrogen_view_is_lossless(self):
        from audit.v2.review_hydrogens import canonical, annotate
        self.assertEqual(canonical("[H]OC([H])([H])C([H])([H])[H]"), "CCO")
        self.assertEqual(canonical("[H][C@](F)(Cl)Br"), canonical("F[C@@H](Cl)Br"))
        self.assertNotEqual(canonical("[H][C@](F)(Cl)Br"), canonical("F[C@H](Cl)Br"))
        for x,y in [("[2H]O[H]","O"),("[3H]O[H]","O"),("[H:1]C","C"),("[H][H]","[H]"),
                    ("[H-]","[H]"),("[H][NH3+]","N"),("[H]/C(F)=C(/Cl)Br","[H]/C(F)=C(\\Cl)Br")]:
            self.assertNotEqual(canonical(x), canonical(y))
        with self.assertRaises(ValueError):
            canonical("CCO comment")
        row = {"value": ["[H]OC", "[H]OC"], "matches": False}
        annotate("L3Q9", {"rows": [row]}, {"examples": [([ "CO" ], ["CO"])]})
        self.assertEqual(row["value"], ["[H]OC", "[H]OC"])
        self.assertEqual(row["normal_h"]["unchanged"], 2)
        self.assertFalse(row["normal_h"]["same"])
        self.assertFalse(row["matches"])

    def test_diels_alder_order_is_inferred_only_when_unspecified(self):
        args = [("C=CC=C", "C=C"), ("C=CC=C", "CC=C")]
        for params in ("smiles, diene_smiles='C=CC=C', return_all=False",
                       "alkene, diene='C=CC=C'", "dienophile_smiles, diene_smiles='C=CC=C'"):
            src = f"def level_function({params}): pass"
            plan = binding.adapt("L3Q19", "P0", src, args)
            self.assertEqual(plan.args, [(s,d) for d,s in args])
            self.assertTrue(plan.comparable)
            self.assertIsNone(binding.adapt("L3Q19", "P1", src, args))
        for params in ("diene, dienophile", "diene_smiles, alkene_smiles", "a,b"):
            self.assertIsNone(binding.adapt("L3Q19", "P0", f"def level_function({params}): pass",args))

    def test_diels_alder_extra_mol_is_diagnostic_only(self):
        src = ("def level_function(mol, diene, dienophile):\n"
               "    return isinstance(mol,Chem.Mol) and isinstance(diene,Chem.Mol) and isinstance(dienophile,Chem.Mol)")
        args = [("C=CC=C", "C=C")]
        primary = binding.adapt("L3Q19","P0",src,args)
        alt = binding.diels_alder_binding("P0",src,args,alternate=True)
        self.assertFalse(primary.comparable or alt.comparable)
        self.assertEqual(primary.args, [("C=C","C=CC=C","C=C")])
        self.assertEqual(alt.args, [("C=CC=C","C=CC=C","C=C")])
        self.assertEqual(primary.calls()[0]["types"], "3 arguments · Mol, Mol, Mol")
        self.assertEqual(primary.mol_shape,"mols:0,1,2")
        self.assertIsNone(binding.adapt("L3Q19","P1",src,args))
        self.assertIsNone(binding.adapt("L3Q19","P0",src.split(":")[0]+":pass",args))

    def test_halogen_positional_examples(self):
        args = [("C=C",), ("CC=C",)]
        src = ("def level_function(mol, halogen):\n"
               "    if not isinstance(mol, Chem.Mol): return None\n"
               "    return halogen")
        primary = binding.adapt("L3Q13", "P0", src, args)
        self.assertEqual(primary.args, [("C=C", "Cl"), ("CC=C", "Cl")])
        self.assertTrue(primary.mol_first)
        self.assertEqual(primary.calls()[0], {
            "types": "2 arguments · Mol, str",
            "text": "level_function(Chem.MolFromSmiles('C=C'), 'Cl')",
        })
        alt = binding.halogen_binding("P0", src, args, alternate=True)
        self.assertEqual(alt.args[0], ("C=C", "Br"))
        self.assertIsNone(binding.adapt("L3Q13", "P0", src, alt.args))
        self.assertIsNone(binding.adapt("L3Q13", "P0", src.replace("halogen", "index"), args))
        self.assertIsNone(binding.adapt("L3Q12", "P0", src, args))

    def test_halogen_defaults_and_declared_tuple(self):
        args = [("C=C",)]
        for default, reagent in (("Br","Cl"), ("Br2","Cl2"), ("Cl","Br")):
            src = f"def level_function(smiles, halogen='{default}', all_bonds=False): pass"
            self.assertIsNone(binding.adapt("L3Q13", "P0", src, args))
            alt = binding.halogen_binding("P0", src, args, alternate=True)
            self.assertEqual(alt.args, [("C=C", reagent)])
            self.assertFalse(alt.mol_first)
            self.assertIsNone(binding.halogen_binding("P1", src, args, alternate=True))
            if default != "Cl":
                self.assertEqual(binding.adapt("L3Q13","P1",src,args).args, [("C=C", reagent)])
        src = ("def level_function(data):\n"
               "    if isinstance(data,str): halogen='Br'\n"
               "    else: smiles=data[0]; halogen=data[1]")
        self.assertIsNone(binding.adapt("L3Q13","P0",src,args))
        self.assertEqual(binding.halogen_binding("P0",src,args,alternate=True).args, [(("C=C","Cl"),)])

    def test_kmeans_requires_an_explicit_count_only_when_declared(self):
        args = [(["CCO", "CCC", "O"],), (["CCN", "CC", "N"],)]
        for name in ("n_clusters", "num_clusters", "k"):
            src = f"def level_function(data, {name}, radius=2): pass"
            plan = binding.adapt("L2Q49", "P0", src, args)
            self.assertEqual(plan.args, [(a[0], 3) for a in args])
            self.assertIn(name, plan.note)
            self.assertIsNone(binding.adapt("L2Q49", "P0", src, [(args[0][0], 4)]))
            self.assertIsNone(binding.adapt("L2Q48", "P0", src, args))
        for params in ("data", "data, n_clusters=2", "data, k=None", "data, radius",
                       "data, k, other", "data, *args", "data, *, random_state=42"):
            src = f"def level_function({params}): pass"
            self.assertIsNone(binding.adapt("L2Q49", "P0", src, args))
        for stage in ("P1", "P2"):
            src = "def level_function(data, n_clusters=2): pass"
            self.assertEqual(binding.adapt("L2Q49", stage, src, args).args[0][-1], 3)
            self.assertIsNone(binding.adapt("L2Q49", stage, "def level_function(data): pass", args))

    def test_kmeans_keyword_does_not_replace_unrelated_argument(self):
        from audit.v2.review_calls import describe

        args = [(["CC", "CO", "CN"],)]
        for params in ("data, *, n_clusters", "data, radius=2, n_clusters=2"):
            src = f"def level_function({params}): pass"
            plan = binding.adapt("L2Q49", "P1", src, args)
            self.assertEqual(plan.args, args)
            self.assertEqual(plan.kwargs, {"n_clusters": 3})
            self.assertEqual(describe(args[0], plan.kwargs)["text"],
                             "level_function(['CC', 'CO', 'CN'], n_clusters=3)")
            with patch.object(out, "_execute") as execute:
                out.execute("L2Q49", src, args, stage="P1")
                worker = execute.call_args.args[3]
                compile(worker, "<worker>", "exec")
                self.assertIn("return func(*args,**{'n_clusters': 3})", worker)

    def test_distinguish_missing_inputs_from_bad_api_calls(self):
        row = dict(error="TypeError · level_function() takes 1 positional argument but 2 were given")
        self.assertEqual(
            classify(dict(turn="P0", length=False), dict(source="P0", rows=[row]), {}), "unbound"
        )
        src = "def level_function(data): return data.get('train_smiles')"
        self.assertIsNone(binding.adapt("L5Q64", "P0", src, [([[1, 0]], [[0, 1]])]))
        self.assertIn("fingerprint", binding.missing_input("L5Q64", src))

    def test_dataframe_pairs_and_library_file(self):
        plan = binding.adapt(
            "L5Q59",
            "P0",
            "def level_function(data): return data.get('library_path')",
            [(["CC", "C"], "CO", {}), (["N"], "CN", {})],
        )
        self.assertTrue(plan.library)
        self.assertFalse(plan.comparable)
        self.assertEqual(plan.args[1], ({"query_smiles": "CN", "library_path": "library1.smi"},))
        self.assertEqual(
            binding.adapt(
                "L2Q69", "P0", "def level_function(pair,pattern): pass", [(["C"], ["O"], "rxn")]
            ).args,
            [((["C"], ["O"]), "rxn")],
        )

    def test_partial_object_no_automatic_score(self):
        src = "def level_function(pair): pass"
        args = [("CC", "CCC")]
        value = {"__object_summary__": "PngImageFile", "size": [400, 200]}
        card = dict(examples=[[list(args[0]), value]], pending=False)
        desc = dict(id="a", task="L2Q57", turn="P0", length=False)
        with (
            patch.object(out, "cases", return_value=args),
            patch.object(out, "_execute", return_value=[dict(value=value)]),
        ):
            _, rec = out.test((desc, card, dict(answer=src)))
        self.assertFalse(rec["auto"])
        self.assertEqual(classify(desc, rec, card), "summary")

    def test_explicit_signature_is_unchanged(self):
        for src in (
            "def level_function(a,b): pass",
            "def level_function(a,b=None): pass",
            "def level_function(*args): pass",
        ):
            self.assertIsNone(binding.adapt("L3Q20", "P0", src, [("CC(=O)O", "CO")]))

    def test_one_argument_keeps_both_molecules(self):
        plan = binding.adapt("L1Q34", "P0", "def level_function(pair): pass", [("CCO", "OCC")])
        self.assertEqual(plan.args, [(("CCO", "OCC"),)])
        self.assertTrue(plan.comparable)
        initial = [(["O", "CCO"], ["CCO", "O"]), (["CCO"], ["C"])]
        plan = binding.adapt("L3Q24", "P0", "def level_function(reaction): pass", initial)
        self.assertEqual(plan.args, [("O.CCO>>CCO.O",), ("CCO>>C",)])
        self.assertEqual(initial[0][0], ["O", "CCO"])

    def test_packed_dict_reordered_and_expanded(self):
        src = "def level_function(x): return x['smiles'],x['threshold']"
        self.assertEqual(
            binding.adapt("L2Q36", "P0", src, [("CCO", 0.0)]).args, [({"smiles": "CCO", "threshold": 0.0},)]
        )
        src = "def level_function(c, a, b, d): pass"
        self.assertEqual(
            binding.adapt("L4Q72", "P0", src, [("core", {3: ["C"], 2: ["N"], 1: ["F"]})]).args,
            [("core", ["F"], ["N"], ["C"])],
        )
        src = "def level_function(data): pass"
        self.assertEqual(
            binding.adapt("L5Q56", "P1", src, [(["C", "O"], [0, 1])]).args, [([("C", 0), ("O", 1)],)]
        )

    def test_mmp_records_leave_optional_fragment_cutoff_alone(self):
        src = "def level_function(data, max_frag_heavy_ratio=0.5, min_pairs=1): return data"
        args = [(["CCCCC", "CCCCO"], [0.0, 3.0])]
        plan = binding.adapt("L5Q56", "P0", src, args)
        self.assertEqual(plan.args, [([("CCCCC", 0.0), ("CCCCO", 3.0)],)])
        for sig in ("data, activities", "data, activities=None", "data, max_frag_heavy_ratio"):
            other = f"def level_function({sig}): return data"
            self.assertIsNone(binding.adapt("L5Q56", "P0", other, args))
        self.assertIsNone(binding.adapt("L5Q56", "P1", src, args))

    def test_default_conditions_not_scored_by_different_reference(self):
        src = "def level_function(acid): return acid"
        args = [("CC(=O)O", "CO")]
        card = dict(examples=[[list(args[0]), "CC(=O)O"]], pending=False)
        desc = dict(id="a", task="L3Q20", turn="P0", length=False)
        with (
            patch.object(out, "cases", return_value=args),
            patch.object(out, "_execute", return_value=[dict(value="CC(=O)O")]) as go,
        ):
            _, rec = out.test((desc, card, dict(answer=src)))
        self.assertEqual(go.call_args.args[2], [("CC(=O)O",)])
        self.assertFalse(rec["auto"])
        self.assertNotIn("matches", rec["rows"][0])
        self.assertEqual(classify(desc, rec, card), "interface")
        self.assertEqual(rec["calls"][0]["text"], "level_function('CC(=O)O')")
        self.assertEqual(binding.adapt("L3Q20", "P1", src, args).args, [(args[0],)])

    def test_file_modes_and_one_consistent_contract(self):
        code = "def level_function(mol): pass"
        self.assertEqual(exports.interfaces(code, "P0")[0], "mol_default")
        self.assertEqual(exports.interfaces(code, "P1"), ["smiles_path"])
        modes = []

        def run(worker):
            compile(worker, "test", "exec")
            modes.append(worker)
            return [dict(value="CCN"), dict(error="missing", export=dict(missing=True))]

        rows = exports.replay(run, out.WORKER, "L2Q28", code, "P0")
        self.assertEqual(len(modes), 1)
        self.assertEqual(rows[0]["value"], "CCN")
        self.assertEqual(
            exports.typed_call("CCO", "sdf", 0, "mol_default")["text"],
            "level_function(Chem.MolFromSmiles('CCO'))",
        )
        self.assertIn("result0.sdf", typed("L2Q28", "P1")[0]["text"])
        self.assertNotIn("<output path>", typed("L4Q63", "P0")[0]["text"])

    def test_mol_metadata_requires_reproduction(self):
        meta = dict(kind="Mol", mols=[dict(count=4, three=4)])
        old = dict(value="[H]C")
        self.assertEqual(reconcile(old, dict(value="[H]C", meta=meta)), meta)
        self.assertEqual(reconcile(old, dict(value="CC", meta=meta)), dict(unverified=True))
        self.assertIsNone(reconcile(dict(value=None), dict(value=None, meta=meta)))
