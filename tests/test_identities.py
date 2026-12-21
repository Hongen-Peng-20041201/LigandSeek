"""只用微型合成记录检查可视化身份，不调用推理或 ChimeraX。"""

import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "visualization"))
from identity_table import annotate, input_table
from predictions import collect, write_tsv


def save(path, data):
    path.write_text(json.dumps(data), encoding="utf-8")


class IdentityTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.prepared = self.root / "prepared"
        self.prepared.mkdir()
        self.predictions = self.root / "predictions"
        self.predictions.mkdir()
        self.sample = {"sample_id": "test", "receptor_source": "ca2", "experimental_map": "exp.npy",
                       "identities": [{"smiles": "CCO", "ccd_id": "EOH"}, {"smiles": "CCN"}]}
        self.run = {"sample": self.sample, "command": {"command": "infer", "until": "find"}}

    def with_raw(self):
        raw = ["CCO", "OCC", "invalid", "CCN"]
        (self.root / "raw").mkdir()
        save(self.root / "raw/raw.json", {"smiles": raw})
        records = [{"input_smiles": s, "identity_index": i} for s, i in zip(raw, [0, 0, None, 1])]
        save(self.prepared / "prepare.json", {"smiles_inputs": records})
        return input_table(self.sample, self.prepared, self.run)

    def test_raw_order_and_aliases(self):
        table, aliases = self.with_raw()
        self.assertEqual([r["smiles"] for r in table], ["CCO", "OCC", "invalid", "CCN"])
        self.assertTrue(all(r["source"] == "raw.json" for r in table))
        self.assertFalse(table[2]["valid"])
        self.assertEqual(aliases["CCN"][0]["id"], "L4")
        save(self.root / "raw/raw.json", {"smiles": ["CCN", "OCC", "invalid", "CCO"]})
        with self.assertRaisesRegex(ValueError, "order"):
            input_table(self.sample, self.prepared, self.run)

    def test_sample_order_and_runtime_normalization(self):
        original = ["OCC", "CCO", "CCN"]
        sample = {"identities": [{"smiles": s} for s in original]}
        self.run["identity_inputs"] = [{"input_smiles": s, "smiles": n}
                                       for s, n in zip(original, ["CCO", "CCO", "CCN"])]
        table, aliases = input_table(sample, self.prepared, self.run)
        self.assertTrue(all(r["source"] == "sample.json" for r in table))
        self.assertEqual([r["id"] for r in aliases["CCO"]], ["L1", "L2"])
        self.run["identity_inputs"].reverse()
        with self.assertRaisesRegex(ValueError, "order"):
            input_table(sample, self.prepared, self.run)

    def collect(self):
        save(self.predictions / "run.json", self.run)
        return collect(self.sample, self.prepared, self.predictions,
                       lambda path: path.resolve(strict=True).relative_to(self.root).as_posix())

    def test_find_match_and_unscored_blob(self):
        self.with_raw()
        np.savez(self.prepared / "exp.npz", origin=np.zeros(3), voxel_size=np.ones(3),
                 canonical_shape_zyx=[2, 2, 2])
        folder = self.predictions / "find/blobs"
        folder.mkdir(parents=True)
        np.savez(folder / "F2_blobs.npz", voxel_offsets=[0, 1, 2], voxel_count=[1, 1],
                 voxel_index_global_zyx=[[0, 0, 0], [1, 1, 1]], blob_index=[0, 1])
        candidate = {"blob_id": 0, "selected": True, "center_xyz_A": [0.5] * 3}
        summary = {"sample_id": "test", "identity_smiles": ["CCO", "CCN"], "candidates": [candidate]}
        save(self.predictions / "find.json", summary)
        self.assertEqual([b["label"] for b in self.collect()["blobs"]], ["", ""])
        self.run["command"]["until"] = "match"
        candidate.update(predicted_smiles="CCO", identity_scores=[1.0, None])
        save(self.predictions / "match.json", summary)
        scene = self.collect()
        self.assertEqual([b["label"] for b in scene["blobs"]], ["0 · L1/L2(EOH)", ""])
        tsv = self.root / "ligand_identities.tsv"
        write_tsv(tsv, scene)
        with tsv.open(encoding="utf-8", newline="") as table:
            first, second = csv.DictReader(table, delimiter="\t")
        self.assertEqual(first["match_source"], "match.json")
        self.assertEqual(first["input_smiles"], "CCO | OCC")
        self.assertEqual((first["build_id"], second["high_confidence"]), ("", ""))
        candidate.update(predicted_smiles=None, identity_scores=[None, None])
        save(self.predictions / "match.json", summary)
        self.assertEqual(self.collect()["blobs"][0]["name"], "Unassigned")
        candidate["selected"] = False
        save(self.predictions / "match.json", summary)
        with self.assertRaisesRegex(ValueError, "Inconsistent Find region"):
            self.collect()

    def test_build_from_plan_with_and_without_match(self):
        table, aliases = self.with_raw()
        common = {"plan_action": "dock", "selection_source": "manual", "center_xyz_A": [1, 2, 3]}
        plan = {
            0: dict(common, predicted_smiles="CCO", chosen_smiles="CCN"),
            1: dict(common, predicted_smiles="CCO", chosen_smiles="CCCO", manual_input_smiles="OCCC"),
            2: dict(common, predicted_smiles=None, chosen_smiles="CCCO"),
            3: dict(common, predicted_smiles="CCO", chosen_smiles="CCO"),
            4: dict(common, plan_action="skip", predicted_smiles="CCO", chosen_smiles="CCN",
                    manual_input_smiles="NCC"),
        }
        poses = [{"id": i} for i in range(4)]
        rows = annotate(table, aliases, {"plan": plan}, [], poses, False)
        self.assertEqual(table[-1]["smiles"], "OCCC")
        self.assertEqual([p["name"] for p in poses], ["L4", "M1", "M1", "L1/L2(EOH)"])
        self.assertEqual([p["label"] for p in poses], ["0 · L1/L2(EOH) → L4", "1 · L1/L2(EOH) → M1",
                                                       "2 · Build M1", "3 · L1/L2(EOH)"])
        self.assertEqual(rows[0]["match_source"], "plan.json")
        self.assertEqual((rows[2]["match_id"], rows[4]["build_id"], rows[4]["build_input_smiles"]), ("", "", ""))
        plan[0]["selection_source"] = "automatic"
        with self.assertRaisesRegex(ValueError, "manual decision"):
            annotate(table, aliases, {"plan": {0: plan[0]}}, [], [], False)

    def test_known_site_has_no_find_or_match(self):
        table, aliases = input_table(self.sample, self.prepared, self.run)
        plan = {7: {"plan_action": "dock", "chosen_smiles": "CCN", "center_xyz_A": [3, 2, 1]}}
        poses = [{"id": 7}]
        row, = annotate(table, aliases, {"plan": plan}, [], poses, True)
        self.assertEqual(poses[0]["label"], "7 · Build L2")
        self.assertEqual((row["match_source"], row["match_id"], row["high_confidence"]), ("", "", None))


if __name__ == "__main__":
    unittest.main()
