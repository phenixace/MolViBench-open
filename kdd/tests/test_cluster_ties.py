"""L5Q37 admits all valid linkage orders, with the requested history and replay."""
from copy import deepcopy
from unittest import TestCase

from evaluate.checks import check_cluster
from evaluate.chemistry import clustering
from evaluate.runner import assess, witness


def reverse_order(strings, linkage="single"):
    """An alternative deterministic ordering, restored to original row numbers."""
    result = clustering(strings[::-1], "Morgan", 3, linkage)
    for group in result["groups"]:
        group["members"] = sorted(len(strings) - 1 - i for i in group["members"])
        group["representative"] = len(strings) - 1 - group["representative"]
    return result


class ClusterTies(TestCase):
    def test_alternate_tie_order(self):
        for stage in ("P0", "P1", "P2"):
            args, refs = witness("L5Q37", stage, 42)
            observed = [reverse_order(strings) for strings, in args]
            result = assess("L5Q37", stage, args, refs, observed, observed, observed)
            self.assertEqual(result["state"], "pass")
            self.assertEqual(result["checks"][-1]["reason"], "valid tied linkage order and QED maxima")

    def test_preservation_and_replication_are_still_required(self):
        for stage in ("P1", "P2"):
            args, refs = witness("L5Q37", stage, 42)
            observed = [reverse_order(strings) for strings, in args]
            different = [clustering(strings, "Morgan", 3, "single") for strings, in args]
            self.assertEqual(assess("L5Q37", stage, args, refs, observed)["state"], "unverified")
            changed = assess("L5Q37", stage, args, refs, observed, different, different)
            self.assertEqual(changed["state"], "fail")

    def test_no_merge_order_splits_the_unique_nearest_pair(self):
        # Only CCO and OCC are at zero distance in the Morgan representation.
        strings = ["CCO", "OCC", "CCN", "c1ccccc1"]
        for linkage in ("single", "average", "complete"):
            invalid = dict(method="Morgan", linkage=linkage, groups=[
                dict(members=[0], representative=0),
                dict(members=[1], representative=1),
                dict(members=[2, 3], representative=3),
            ])
            failed = check_cluster(strings, invalid, "P2")
            self.assertEqual(failed.state, "fail")
            self.assertIn("no valid merge order", failed.reason)

    def test_ties_do_not_relax_qed(self):
        args, _ = witness("L5Q37", "P2", 42)
        strings, = args[-1]
        valid = reverse_order(strings)
        invalid = deepcopy(valid)
        group = next(g for g in invalid["groups"] if 4 in g["members"])
        group.update(representative=2)
        del group["qed"]
        self.assertEqual(check_cluster(strings, invalid, "P2").reason, "not a QED maximum")

    def test_all_three_linkages_accept_tied_groups(self):
        for method in ("RDK", "Morgan"):
            for linkage in ("single", "complete", "average"):
                valid = dict(method=method, linkage=linkage, groups=[
                    dict(members=[1, 2], representative=1),
                    dict(members=[0], representative=0),
                    dict(members=[3], representative=3),
                ])
                self.assertEqual(check_cluster(["CCO"] * 4, valid, "P2").state, "pass")
