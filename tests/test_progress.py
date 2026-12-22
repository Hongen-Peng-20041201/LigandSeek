"""Exercise the installed CLI and worker reporting without models or a GPU."""

from contextlib import ExitStack, redirect_stderr, redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from ligandseek import progress
from ligandseek.__main__ import main
from ligandseek.pipeline import run_sample


class ProgressTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.output = self.root / "out"
        self.sample = self.root / "sample.json"
        self.sample.write_text(json.dumps(dict(sample_id="test", receptor_cif="r", experimental_map="e",
                                              simulated_map="s", identities=[dict(smiles="CC", type_tag="small_molecule")])))
        self.candidates = self.root / "find.json"
        blobs = [dict(blob_id=i, selected=True, probability_mean=1, identity_scores=[1],
                      center_xyz_A=[0, 0, 0], foreground_probability=1) for i in range(3)]
        self.candidates.write_text(json.dumps({"identity_smiles": ["CC"], "candidates": blobs}))
        self.stdout, self.stderr = StringIO(), StringIO()
        stack = ExitStack()
        self.addCleanup(stack.close)
        for context in (redirect_stdout(self.stdout), redirect_stderr(self.stderr),
                        patch.dict(os.environ, LIGANDSEEK_MODELS="models", LIGANDSEEK_QUIET="0"),
                        patch("ligandseek_prepare.prepare_sample", return_value=self.sample)):
            stack.enter_context(context)
        os.environ.pop("LIGANDSEEK_CPU", None)

        def execute(stage, *args):
            if stage == "build":
                return [{"status": value} for value in ("success", "partial", "failed")]
            return json.loads(self.candidates.read_text())["candidates"]

        mock = patch("ligandseek.pipeline.execute", side_effect=execute)
        self.execute = mock.start()
        self.addCleanup(mock.stop)

    def cli(self, command, *options):
        args = [command, str(self.sample), "--output", str(self.output), *options]
        if command in ("plan", "build"):
            args += ["--candidates", str(self.candidates)]
        main(args)

    def test_stages_and_outcomes(self):
        self.cli("run")
        log = self.stderr.getvalue()
        for i, name in enumerate(("Prepare", "Find", "Match", "Build"), 1):
            self.assertIn(f"[{i}/4] {name}", log)
        self.assertIn("success=1, partial=1, failed=1", log)
        self.assertIn("WARNING", log)
        self.assertIn("build.json", log)
        self.assertNotIn("\r", log)
        self.assertEqual(self.stdout.getvalue(), "")

    def test_early_stop_and_identical_files(self):
        self.cli("infer", "--until", "match")
        self.assertIn("[2/2] Match", self.stderr.getvalue())
        self.assertNotIn("Build", self.stderr.getvalue())
        before = {p.name: p.read_bytes() for p in self.output.iterdir()}
        self.output.rename(self.root / "first")
        self.stderr.truncate(0)
        self.stderr.seek(0)
        self.cli("infer", "--until", "match", "--quiet")
        self.assertEqual(self.stderr.getvalue(), "")
        self.assertEqual(before, {p.name: p.read_bytes() for p in self.output.iterdir()})

    def test_existing_output_is_preserved(self):
        """空目录、未完成的运行和完整结果都不能被复跑覆盖."""
        self.output.mkdir()
        with self.assertRaises(FileExistsError):
            self.cli("infer")
        self.assertEqual(list(self.output.iterdir()), [])
        (self.output / "run.json").write_bytes(b"{}")
        (self.output / "notes.txt").write_bytes(b"keep")
        for command in ("infer", "plan", "build"):
            with self.subTest(command=command), self.assertRaises(FileExistsError):
                self.cli(command)
            self.assertEqual({p.name: p.read_bytes() for p in self.output.iterdir()},
                             {"run.json": b"{}", "notes.txt": b"keep"})
        self.execute.assert_not_called()

        self.output = self.root / "complete"
        self.cli("run")
        results = self.output / "predictions"
        before = {p.name: p.read_bytes() for p in results.iterdir()}
        with self.assertRaises(FileExistsError):
            self.cli("run")
        self.assertEqual(before, {p.name: p.read_bytes() for p in results.iterdir()})

    def test_plan_and_empty_build(self):
        self.cli("plan")
        self.assertIn("[1/1] Plan", self.stderr.getvalue())
        self.assertIn("Planned docking requests: 3", self.stderr.getvalue())
        self.output = self.root / "build"
        self.cli("build", "--k", "0")
        self.assertIn("[1/1] Build", self.stderr.getvalue())
        self.assertIn("Skipping docking", self.stderr.getvalue())
        self.assertNotIn("0/0", self.stderr.getvalue())
        self.execute.assert_not_called()

    def test_site_docking(self):
        """两条同坐标 Site 与三个 Blob 共用预算, 同号时保留两套请求."""
        edits = self.root / "decisions.json"
        site = dict(center_xyz_A=[1.5, 2, -3], smiles="CC")
        edits.write_text(json.dumps([site, dict(site, seed=17)]))
        options = ["--decisions", str(edits), "--build-seed", "9"]
        for command in ("plan", "build"):
            self.output = self.root / f"sites-{command}"
            main([command, str(self.sample), "--output", str(self.output), *options])
            plan = json.loads((self.output / "plan.json").read_text())["candidates"]
            self.assertEqual([item["site_id"] for item in plan], [0, 1])
            self.assertEqual([item["sampling_seed"] for item in plan], [9, 17])
        self.assertEqual(self.execute.call_count, 1)
        self.assertEqual(self.execute.call_args.args[0], "build")

        saved = (self.output / "plan.json").read_bytes()
        for invalid in (dict(site, center_xyz_A=[1, 2]), dict(site, action="skip"), dict(site, blob_id=1)):
            edits.write_text(json.dumps([invalid]))
            with self.assertRaisesRegex(ValueError, "center_xyz_A"):
                main(["plan", str(self.sample), "--output", str(self.output), *options])
        edits.write_text(json.dumps([site, {"blob_id": 2, "action": "skip"}, dict(site, seed=17)]))
        with self.assertRaisesRegex(ValueError, "--candidates"):
            main(["build", str(self.sample), "--output", str(self.output), *options])
        self.assertEqual((self.output / "plan.json").read_bytes(), saved)
        for command in ("plan", "build", "infer"):
            self.output = self.root / f"mixed-{command}"
            self.cli(command, *options, "--k", "3", "--seed", "42")
            plan = json.loads((self.output / "plan.json").read_text())["candidates"]
            self.assertEqual([item["sampling_seed"] for item in plan], [42, 17, 42, None, None])
            self.assertEqual(plan[3]["reason"], "budget_exhausted")
            self.assertEqual(plan[4]["reason"], "manual_skip")
        requests = self.execute.call_args.args[2]
        self.assertEqual([r.get("site_id") for r in requests], [0, 1, None])
        self.assertEqual(requests[2]["blob_id"], 0)
        self.output = self.root / "limited"
        self.cli("plan", *options, "--k", "1")
        self.assertEqual(json.loads((self.output / "plan.json").read_text())["candidates"][1]["reason"],
                         "budget_exhausted")

    def test_decisions_before_output(self):
        """重复编号在启动任何模型前报错. 分步运行不能把所用 Find 结果一起删除."""
        edits = self.root / "decisions.json"
        edits.write_text(json.dumps([{"blob_id": 0}] * 2))
        with self.assertRaisesRegex(ValueError, "Duplicate blob_id"):
            self.cli("infer", "--decisions", str(edits))
        self.execute.assert_not_called()
        self.cli("infer", "--until", "find")
        self.candidates = self.output / "find.json"
        with self.assertRaises(FileExistsError):
            self.cli("build")
        self.assertTrue(self.candidates.is_file())

    def test_quiet_keeps_original_output(self):
        def prepare(*args):
            print("working directory")
            print("original warning", file=sys.stderr)
            return self.sample

        with patch("ligandseek_prepare.prepare_sample", side_effect=prepare), patch.dict(os.environ, LIGANDSEEK_QUIET="1"):
            self.cli("prepare")
        self.assertEqual(self.stdout.getvalue(), "working directory\n")
        self.assertEqual(self.stderr.getvalue(), "original warning\n")
        for cmd in ("prepare", "infer", "build", "plan", "run"):
            self.output = self.root / cmd
            self.cli(cmd, "--quiet")
        run_sample(self.sample, self.root / "direct", models=self.root, until="find")
        self.assertEqual(self.stderr.getvalue(), "original warning\n")

    def test_failure_propagates(self):
        self.execute.side_effect = subprocess.CalledProcessError(7, "worker")
        with self.assertRaises(subprocess.CalledProcessError) as error:
            self.cli("infer")
        self.assertEqual(error.exception.returncode, 7)
        self.assertIn("Find failed", self.stderr.getvalue())
        self.assertNotIn("Finished", self.stderr.getvalue())

    def test_child_and_log(self):
        log = self.root / "cryoatom2.log"
        data = (b"irrelevant\xff\nCryoAtom2 Stage1 (RU-Net)\r 50%|###| 2/4 [00:01]\r"
                b"CryoAtom2 Stage2 (Cryo-Net), round 1 / 3\n100%|####| 4/4 [00:02]\n")
        log.write_bytes(data)
        env = os.environ.copy()
        with progress.session("prepare", None, False), progress.delegate(env):
            result = subprocess.run([sys.executable, "-B", "-c", """
from pathlib import Path
from ligandseek import progress
import sys
with progress.worker():
    progress.step("CryoAtom2", Path(sys.argv[1]))
    progress.step("Density")
    progress.count("Regions", 32, 40)
    progress.count("Regions", 40, 40)
""", str(log)], env=env, check=True, capture_output=True)
        self.assertEqual(result.stdout, b"")
        for text in (b"RU-Net 2/4 (50%)", b"Cryo-Net round 1/3 4/4 (100%)", b"32/40 (80%)", b"40/40 (100%)"):
            self.assertIn(text, result.stderr)
        self.assertNotIn(b"irrelevant", result.stderr)
        self.assertEqual(log.read_bytes(), data)

    def test_docking_progress(self):
        requests = [{"blob_id": 5}, {"blob_id": 12}]
        results = [{"status": "failed"}, {"status": "success"}]
        with progress.session("build", None, False):
            progress.docked(results[:1], requests)
            progress.docked(results, requests)
        self.assertIn("1/2 (50%) blob 5: failed | Docking blob 12", self.stderr.getvalue())
        self.assertIn("2/2 (100%) blob 12: success", self.stderr.getvalue())

    def test_worker_failure_keeps_log(self):
        log = self.root / "smi_ted.log"
        log.write_text("original")
        with patch.dict(os.environ, _LIGANDSEEK_PROGRESS="Prepare"):
            with self.assertRaisesRegex(RuntimeError, "original error"), progress.worker():
                progress.step("SMI-TED", log)
                raise RuntimeError("original error")
        self.assertIn(str(log), self.stderr.getvalue())
        self.assertEqual(log.read_text(), "original")


if __name__ == "__main__":
    unittest.main()
