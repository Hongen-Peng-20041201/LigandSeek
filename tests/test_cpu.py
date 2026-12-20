"""Exercise CLI resource controls without loading models or running inference."""

import contextlib
import io
import os
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from ligandseek.__main__ import main
from ligandseek.cpu import limit_cpus


class CpuTests(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, {"LIGANDSEEK_MODELS": "models"}, clear=True)
        env.start()
        self.addCleanup(env.stop)
        for name in ("sched_getaffinity", "sched_setaffinity"):
            mock = patch.object(os, name, create=True)
            setattr(self, name, mock.start())
            self.addCleanup(mock.stop)
        self.sched_getaffinity.return_value = {2, 5, 9, 16}

    def test_unset_preserves_environment(self):
        os.environ.update(OMP_NUM_THREADS="7", SLURM_CPUS_PER_TASK="1")
        before = os.environ.copy()
        limit_cpus(None)
        self.assertEqual(os.environ.copy(), before)
        self.sched_getaffinity.assert_not_called()
        self.sched_setaffinity.assert_not_called()

    def test_precedence_and_lower_limits(self):
        os.environ.update(LIGANDSEEK_CPU="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="8",
                          NUMEXPR_MAX_THREADS="1", SLURM_CPUS_PER_TASK="2")
        self.sched_getaffinity.side_effect = [{2, 5, 9, 16}, {2, 5}]
        limit_cpus("2")
        self.sched_setaffinity.assert_called_once_with(0, {2, 5})
        self.assertEqual(os.environ["OMP_NUM_THREADS"], "1")
        self.assertEqual(os.environ["MKL_NUM_THREADS"], "2")
        self.assertEqual(os.environ["OPENBLAS_NUM_THREADS"], "2")
        self.assertEqual(os.environ["NUMEXPR_NUM_THREADS"], "1")

    def test_all_commands(self):
        os.environ["LIGANDSEEK_CPU"] = "1"
        for cmd in ("prepare", "run", "infer", "plan", "build"):
            args = [cmd, "input.json", "--output", "out"]
            if cmd in ("plan", "build"):
                args += ["--candidates", "find.json"]
            self.sched_getaffinity.side_effect = [{2, 5}, {2}]
            with self.subTest(cmd=cmd), patch("ligandseek_prepare.prepare_sample", return_value=Path("sample.json")) as prepare, \
                    patch("ligandseek.__main__.run_sample") as run:
                main(args)
                self.sched_setaffinity.assert_called_with(0, {2})
                self.assertEqual(prepare.called, cmd in ("prepare", "run"))
                self.assertEqual(run.called, cmd != "prepare")
                if run.called:
                    self.assertNotIn("cpu", run.call_args.kwargs)
        self.assertEqual(self.sched_setaffinity.call_count, 5)

    def test_reject_before_starting(self):
        args = ["run", "raw.json", "--output", "."]
        with patch("ligandseek_prepare.prepare_sample") as prepare, contextlib.redirect_stderr(io.StringIO()):
            for value in ("0", "-1", "2.5", "5"):
                with self.subTest(value=value), self.assertRaises(SystemExit):
                    main(args + ["--cpu", value])
            os.environ.update(SLURM_CPUS_PER_TASK="2", LIGANDSEEK_CPU="3")
            with self.assertRaises(SystemExit):
                main(args)
            self.sched_setaffinity.assert_not_called()
            for error in (PermissionError("denied"), None):
                self.sched_setaffinity.side_effect = error
                with self.assertRaises(SystemExit):
                    main(args + ["--cpu", "1"])
            prepare.assert_not_called()


@unittest.skipUnless(sys.platform == "linux", "requires Linux affinity")
class LinuxIntegration(unittest.TestCase):
    def test_child_inherits_affinity(self):
        # Keep the test runner's own affinity and environment untouched.
        subprocess.run([sys.executable, "-c", """
import os, subprocess, sys
from unittest.mock import patch
from ligandseek.__main__ import main

allowed = sorted(os.sched_getaffinity(0))
if len(allowed) >= 3:
    os.sched_setaffinity(0, {allowed[0], allowed[2]})
def check_child(**kwargs):
    assert os.sched_getaffinity(0) == {allowed[0]}
    subprocess.run([sys.executable, "-c",
        "import os, sys; assert os.sched_getaffinity(0) == {int(sys.argv[1])}; "
        "assert os.environ['OMP_NUM_THREADS'] == '1'", str(allowed[0])], check=True)
    print("Verified CLI and child CPU affinity", allowed[0])
with patch("ligandseek.__main__.run_sample", side_effect=check_child) as run:
    main(["infer", "sample.json", "--models", "models", "--output", "unused", "--cpu", "1"])
    run.assert_called_once()
"""], check=True)


if __name__ == "__main__":
    unittest.main()
