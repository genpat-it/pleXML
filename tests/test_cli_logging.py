import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory


SCRIPT = Path(__file__).resolve().parents[1] / "pleXML.py"
BUILD_ARGS = ["build", "-s", "missing.xml", "-p", "pool", "-x", "sample.xml", "-o", "bundle"]


class CliLoggingTests(unittest.TestCase):
    def test_build_failure_routing(self) -> None:
        """Check file and console diagnostics for each build verbosity mode."""
        for flags, stream in [
            ([], "stderr"),
            (["-v"], "stdout"),
            (["-q"], None),
        ]:
            with self.subTest(flags=flags), TemporaryDirectory() as directory:
                run = subprocess.run(
                    [sys.executable, SCRIPT, *BUILD_ARGS, *flags],
                    cwd=directory, text=True, capture_output=True,
                )
                self.assertEqual(run.returncode, 2)
                logfile, = Path(directory).glob("pleXML_*.log")
                log = logfile.read_text(encoding="utf-8")
                self.assertIn("[LOG] Building pool pool in bundle", log)
                self.assertIn("[ERROR] Build failed: Cannot read XML", log)
                for channel in ("stdout", "stderr"):
                    output = getattr(run, channel)
                    if channel == stream:
                        self.assertIn("[ERROR]", output)
                        self.assertEqual("[LOG]" in output, channel == "stdout")
                    else:
                        self.assertEqual(output, "")

    def test_logfile_after_subcommand(self) -> None:
        """A custom log accumulates diagnostics across default runs."""
        with TemporaryDirectory() as directory:
            logfile = Path(directory) / "pipeline.log"
            for bundle in ("one", "two"):
                run = subprocess.run(
                    [sys.executable, SCRIPT, "validate", bundle, "--logfile", logfile],
                    cwd=directory, text=True, capture_output=True,
                )
                self.assertEqual((run.returncode, run.stdout), (2, ""))
                self.assertIn("[ERROR]", run.stderr)
                self.assertNotIn("[LOG]", run.stderr)
            log = logfile.read_text(encoding="utf-8")
            for bundle in ("one", "two"):
                self.assertIn(f"[LOG] Validating bundle {bundle}", log)

    def test_quiet_appends_to_explicit_logfile(self) -> None:
        """Quiet diagnostics go only to the selected log, preserving earlier entries."""
        with TemporaryDirectory() as directory:
            logfile = Path(directory) / "pipeline.log"
            logfile.write_text("previous run\n", encoding="utf-8")
            run = subprocess.run(
                [sys.executable, SCRIPT, "--logfile", logfile, *BUILD_ARGS, "--quiet"],
                cwd=directory, text=True, capture_output=True,
            )
            self.assertEqual((run.returncode, run.stdout, run.stderr), (2, "", ""))
            log = logfile.read_text(encoding="utf-8")
            self.assertTrue(log.startswith("previous run\n"))
            self.assertIn("[LOG] Building pool pool in bundle", log)
            self.assertIn("[ERROR]", log)

    def test_verbosity_argument_errors_precede_logging(self) -> None:
        """Misplaced flags and conflicting build modes go directly to stderr."""
        for args in [
            ["-q", *BUILD_ARGS],
            ["--verbose", *BUILD_ARGS],
            ["validate", "bundle", "-q"],
            ["validate", "bundle", "--verbose"],
            [*BUILD_ARGS, "-v", "--quiet"],
            ["build", "--quiet"],
        ]:
            with self.subTest(args=args), TemporaryDirectory() as directory:
                run = subprocess.run(
                    [sys.executable, SCRIPT, *args], cwd=directory, text=True, capture_output=True,
                )
                self.assertEqual((run.returncode, run.stdout), (2, ""))
                self.assertIn("[ERROR]", run.stderr)
                self.assertEqual(list(Path(directory).iterdir()), [])

    def test_quiet_reports_log_open_failure(self) -> None:
        """A logfile open error is visible even for a quiet build."""
        with TemporaryDirectory() as directory:
            run = subprocess.run(
                [sys.executable, SCRIPT, *BUILD_ARGS, "-q", "--logfile", directory],
                cwd=directory, text=True, capture_output=True,
            )
            self.assertEqual((run.returncode, run.stdout), (2, ""))
            self.assertIn("[ERROR] Could not open log file:", run.stderr)
