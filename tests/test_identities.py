"""只用微型合成记录检查可视化身份，不调用推理或 ChimeraX。"""

import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "visualization"))
from identity_table import annotate, input_table, write_tsv
from predictions import collect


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

    def test_ordered_inputs_follow_runtime_axis(self):
        sample = dict(self.sample, smiles_inputs=[{"input_smiles": "OCC", "identity_index": 0},
                                                 {"input_smiles": "NCC", "identity_index": 1}])
        self.run["sample"] = dict(sample, identities=sample["identities"][::-1],
                                  smiles_inputs=[{"input_smiles": "OCC", "identity_index": 1},
                                                 {"input_smiles": "NCC", "identity_index": 0}])
        table, _ = input_table(sample, self.prepared, self.run)
        self.assertEqual([r["smiles"] for r in table], ["OCC", "NCC"])
        self.run["sample"]["smiles_inputs"][0]["identity_index"] = 0
        with self.assertRaisesRegex(ValueError, "run.json"):
            input_table(sample, self.prepared, self.run)

    def collect(self, regions=None):
        save(self.predictions / "run.json", self.run)
        return collect(self.sample, self.prepared, self.predictions,
                       lambda path: path.resolve(strict=True).relative_to(self.root).as_posix(), regions,
                       (np.zeros(3), np.ones(3), (2, 2, 2)))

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
        poses = [{"kind": "blob", "id": i} for i in range(4)]
        summaries = {"plan": {("blob", i): row for i, row in plan.items()},
                     "build": {("blob", i): {"status": "success"} for i in range(4)}}
        rows = annotate(table, aliases, summaries, [], [], poses, False, True)
        self.assertEqual(table[-1]["smiles"], "OCCC")
        self.assertEqual([p["name"] for p in poses], ["L4", "M1", "M1", "L1/L2(EOH)"])
        self.assertEqual([p["label"] for p in poses], ["0 · L1/L2(EOH) → L4", "1 · L1/L2(EOH) → M1",
                                                       "2 · Build M1", "3 · L1/L2(EOH)"])
        self.assertEqual(rows[0]["match_source"], "plan.json")
        self.assertEqual((rows[2]["match_id"], rows[4]["build_id"], rows[4]["build_input_smiles"]), ("", "", ""))
        plan[0]["selection_source"] = "automatic"
        with self.assertRaisesRegex(ValueError, "manual decision"):
            annotate(table, aliases, {"plan": {("blob", 0): plan[0]}}, [], [], [], False, True)

    def test_known_site_has_no_find_or_match(self):
        table, aliases = input_table(self.sample, self.prepared, self.run)
        plan = {("blob", 7): {"plan_action": "dock", "chosen_smiles": "CCN", "center_xyz_A": [3, 2, 1]}}
        poses = [{"kind": "blob", "id": 7}]
        summaries = {"plan": plan, "build": {("blob", 7): {"status": "success"}}}
        row, = annotate(table, aliases, summaries, [], [], poses, True, None)
        self.assertEqual(poses[0]["label"], "7 · Build L2")
        self.assertEqual((row["match_source"], row["match_id"], row["high_confidence"]), ("", "", None))

    def test_export_after_prepare(self):
        """刚完成 Prepare, 按 sample.json 的原始次序编号, 不要求服务器上有 ChimeraX."""
        self.predictions.rmdir()
        self.sample.update(receptor_cif="receptor.cif",
                           smiles_inputs=[{"identity_index": 1, "input_smiles": "NCC"},
                                          {"identity_index": 0, "input_smiles": "OCC"}])
        save(self.prepared / "sample.json", self.sample)
        save(self.prepared / "prepare.json", {"smiles_inputs": []})
        (self.prepared / "receptor.cif").write_text("data_test\n", encoding="utf-8")
        np.save(self.prepared / "exp.npy", np.zeros((1, 2, 2, 2)))
        np.savez(self.prepared / "exp.npz", origin=np.zeros(3), voxel_size=np.ones(3))
        export = Path(__file__).resolve().parents[1] / "visualization/visualize.py"
        command = [sys.executable, "-B", export, self.root]
        subprocess.run(command, check=True)
        materials = self.root / "visualization"
        scene = json.loads((materials / "manifest.json").read_text(encoding="utf-8"))
        self.assertTrue({"open.py", "bench.py", "ligand_identities.tsv"} <= scene["files"].keys())
        self.assertEqual([r["model_smiles"] for r in scene["identities"]], ["CCN", "CCO"])
        self.assertEqual(scene["identity_rows"], [])
        self.assertFalse(self.predictions.exists())
        self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)

    def test_independent_site_without_candidates(self):
        self.run["command"] = {"command": "plan", "candidates": None, "stereo": False}
        site = {"site_id": 0, "center_xyz_A": [1, 2, 3], "chosen_smiles": "CCC", "selection_source": "manual",
                "plan_action": "dock", "manual_input_smiles": "CCC", "sampling_seed": 0}
        save(self.predictions / "plan.json", {"sample_id": "test", "identity_smiles": ["CCO", "CCN"],
                                              "candidates": [site]})
        scene = self.collect()
        self.assertEqual(scene["sites"], [{"id": 0, "center": [1, 2, 3], "label": "0 · Plan M1", "name": "M1"}])
        row, = scene["identity_rows"]
        self.assertEqual((row["match_id"], row["build_id"], row["chosen_smiles"]), ("", "", "CCC"))
        self.assertEqual((row["high_confidence"], row["status"], row["stereo"]), (None, None, False))
        self.assertFalse(scene["blobs"])

    def test_manual_stereo_aliases(self):
        """两个原文可对应同一模型字符串, 手工模板仍单独编号和复制."""
        table, aliases = self.with_raw()
        raw = ["C[C@H](F)Cl", "C[C@@H](F)Cl"]
        plan = {("site", i): dict(chosen_smiles="CC(F)Cl", selection_source="manual", manual_input_smiles=s,
                                  plan_action="dock", center_xyz_A=[1, 2, 3]) for i, s in enumerate(raw)}
        rows = annotate(table, aliases, {"plan": plan}, [], [], [], False, True)
        self.assertEqual([r["chosen_id"] for r in rows], ["M1", "M2"])
        self.assertEqual([r["smiles"] for r in table[-2:]], raw)

    def test_site_and_blob_with_same_number(self):
        """同号 Site 和 Blob 可分别计划、排序和出图, Match 只归属原区域."""
        original = self.root / "review"
        masks = original / "find/blobs"
        masks.mkdir(parents=True)
        save(original / "run.json", {"sample": self.sample, "command": {"command": "infer", "until": "match"}})
        np.savez(self.prepared / "exp.npz", origin=np.zeros(3), voxel_size=np.ones(3), canonical_shape_zyx=[2, 2, 2])
        np.savez(masks / "F2_blobs.npz", voxel_offsets=[0, 1], voxel_count=[1],
                 voxel_index_global_zyx=[[0, 0, 0]], blob_index=[0])
        header = {"sample_id": "test", "identity_smiles": ["CCO", "CCN"]}
        blob = {"blob_id": 0, "center_xyz_A": [0.500001] * 3, "selected": True}
        save(original / "find.json", dict(header, candidates=[blob]))
        blob.update(predicted_smiles="CCO", identity_scores=[2, 1], foreground_probability=0.8)
        save(original / "match.json", dict(header, candidates=[blob]))
        self.run["command"] = {"command": "plan", "candidates": "/old/review/match.json", "stereo": True}
        site = {"site_id": 0, "center_xyz_A": [3, 4, 5], "chosen_smiles": "CCN", "manual_input_smiles": "NCC",
                "selection_source": "manual", "plan_action": "dock", "planned_docking_rank": 1, "sampling_seed": 0}
        blob.update(chosen_smiles="CCO", selection_source="automatic", plan_action="dock",
                    planned_docking_rank=2, sampling_seed=8)
        save(self.predictions / "plan.json", dict(header, candidates=[site, blob]))
        scene = self.collect(original)
        self.assertEqual(scene["sites"][0]["center"], [3, 4, 5])
        self.assertEqual(scene["blobs"][0]["center"], blob["center_xyz_A"])
        self.assertFalse(scene["poses"])
        self.assertTrue(all(r["status"] is None and r["build_smiles"] is None for r in scene["identity_rows"]))
        self.run["command"]["command"] = "build"
        results = []
        for rank, (folder, request_id) in enumerate([("site_0", "site_id"), ("0", "blob_id")], 1):
            directory = self.predictions / "build" / folder
            directory.mkdir(parents=True)
            metric = {"sample_index": rank + 5, "sdf_index": 0, "self_ranking": 0.3}
            save(directory / "ranking.json", {"pdb_id": "test", "site_id" if rank == 1 else "source_blob_index": 0,
                                              "candidate_metrics": [metric], "top1_sample_index": rank + 5,
                                              "stereo_source": "unspecified"})
            sdf = f"title\nM  END\n> <sample_index>\n{rank + 5}\n\n> <pdb_id>\ntest\n\n> <occurrence_id>\n0\n\n$$$$\n"
            (directory / "poses.sdf").write_text(sdf, encoding="utf-8")
            results.append({request_id: 0, "docking_rank": rank, "status": "success",
                            "pose_file": f"{folder}/poses.sdf", "top1_sample_index": rank + 5})
        save(self.predictions / "build.json", dict(header, results=results[::-1]))
        scene = self.collect(original)
        self.assertEqual([(p["kind"], p["id"], p["name"]) for p in scene["poses"]],
                         [("site", 0, "M1"), ("blob", 0, "L1(EOH)")])
        region, manual = scene["identity_rows"]
        self.assertEqual((region["blob_id"], region["site_id"], region["match_id"]), (0, None, "L1"))
        self.assertEqual((manual["blob_id"], manual["site_id"], manual["match_id"]), (None, 0, ""))
        self.assertEqual((manual["sampling_seed"], manual["stereo_source"]), (0, "unspecified"))
        self.assertEqual(self.collect()["identity_rows"][0]["match_source"], "plan.json")
        # 旧 8PQV 的模型轴顺序不同. 只允许按相同的精确 SMILES 调整得分列.
        earlier = dict(self.sample, identities=self.sample["identities"][::-1])
        save(original / "run.json", {"sample": earlier, "command": {"command": "infer", "until": "match"}})
        header_old = dict(header, identity_smiles=["CCN", "CCO"])
        save(original / "find.json", dict(header_old, candidates=[{"blob_id": 0, "center_xyz_A": blob["center_xyz_A"],
                                                                  "selected": True}]))
        save(original / "match.json", dict(header_old, candidates=[dict(blob, identity_scores=[1, 2])]))
        self.assertEqual(self.collect(original)["identity_rows"][0]["match_id"], "L1")
        save(original / "match.json", dict(header_old, candidates=[dict(blob, identity_scores=[2, 1])]))
        with self.assertRaisesRegex(ValueError, "Match and plan disagree"):
            self.collect(original)
        save(self.predictions / "plan.json", dict(header, candidates=[dict(site, blob_id=0), blob]))
        with self.assertRaisesRegex(ValueError, "single"):
            self.collect(original)
        save(self.predictions / "plan.json", dict(header, candidates=[site, dict(blob, selected=False)]))
        with self.assertRaisesRegex(ValueError, "Inconsistent Find region"):
            self.collect(original)
        # 若分步计划仅消费 Find, 即使原目录里有 Match 也不读取其预测.
        self.run["command"].update(candidates="/old/review/find.json")
        blob.update(predicted_smiles=None, foreground_probability=None, identity_scores=None,
                    selection_source="manual", manual_input_smiles="OCC")
        save(self.predictions / "plan.json", dict(header, candidates=[site, blob]))
        self.assertIsNone(self.collect(original)["identity_rows"][0]["match_smiles"])


if __name__ == "__main__":
    unittest.main()
