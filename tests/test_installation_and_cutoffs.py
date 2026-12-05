"""Regressions for upstream FeGenie issues 12, 50 and 56; no external tools needed."""
import builtins
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("fegenie", ROOT / "FeGenie.py")
fegenie = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fegenie)


class CutoffTests(unittest.TestCase):
    def test_all_216_models_have_cutoffs_in_both_copies(self):
        tables = []
        for relative in ("hmms/iron", "iron"):
            library = ROOT / relative
            models = list(library.glob("*/*.hmm"))
            self.assertEqual(216, len(models))
            table = fegenie.load_hmm_cutoffs(str(library))
            self.assertTrue(all(model.name.split(".")[0] in table for model in models))
            tables.append(table)
        self.assertEqual(tables[0], tables[1])

    def test_restored_models_keep_original_score_values(self):
        expected = json.loads((ROOT / "tests/restored_cutoffs.json").read_text())
        self.assertEqual(24, len(expected))
        actual = fegenie.load_hmm_cutoffs(str(ROOT / "hmms/iron"))
        for name, score in expected.items():
            self.assertEqual(score, actual[name])

    def test_bad_tables_fail_before_searching(self):
        cases = [
            ("Other\t25\n", "Missing bitscore cutoffs"),
            ("Model\tNaN\n", "finite score"),
            ("Model\tinf\n", "finite score"),
            ("Model\twrong\n", "Invalid cutoff"),
            ("Model\t20\nModel\t30\n", "Duplicate cutoff"),
            ("Model\n", "two tab-separated fields"),
        ]
        for rows, error in cases:
            with self.subTest(rows=rows), tempfile.TemporaryDirectory() as directory:
                library = Path(directory)
                (library / "category").mkdir()
                (library / "category/Model.hmm").touch()
                (library / "HMM-bitcutoffs.txt").write_text("HMM\tsoft_bitscore_cutoff\n" + rows)
                with self.assertRaisesRegex(ValueError, error):
                    fegenie.load_hmm_cutoffs(str(library))

    def test_main_searches_all_models_with_decimal_scores(self):
        """Run the real HMM-search stage, stopping before unrelated downstream processing."""
        class SearchStageComplete(Exception):
            pass

        calls = []

        def fake_hmmer(command, **kwargs):
            calls.append(command)
            Path(command[command.index("--tblout") + 1]).write_text("# no hits\n")
            Path(command[command.index("-o") + 1]).write_text("HMMER output\n")

        def stage_boundary(*args, **kwargs):
            if args and args[0] == "Consolidating summary files into one master summary file":
                raise SearchStageComplete()

        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            proteins = directory / "input"
            proteins.mkdir()
            (proteins / "test.faa").write_text(">contig_1\nMCASCHAAAA\n")
            argv = ["FeGenie.py", "-bin_dir", str(proteins), "-bin_ext", "faa",
                    "-out", str(directory / "out"), "--orfs"]
            with mock.patch.dict(os.environ, {"iron_hmms": str(ROOT / "hmms/iron")}), \
                    mock.patch.object(sys, "argv", argv), \
                    mock.patch.object(fegenie.subprocess, "run", side_effect=fake_hmmer), \
                    mock.patch.object(fegenie.time, "sleep"), \
                    mock.patch.object(builtins, "print", side_effect=stage_boundary), \
                    mock.patch.object(sys, "stdout", new_callable=io.StringIO):
                with self.assertRaises(SearchStageComplete):
                    fegenie.main()
        self.assertEqual(216, len(calls))
        seen = {Path(command[-2]).name for command in calls}
        self.assertEqual({p.name for p in (ROOT / "hmms/iron").glob("*/*.hmm")}, seen)
        scores = fegenie.load_hmm_cutoffs(str(ROOT / "hmms/iron"))
        for command in calls:
            model = Path(command[-2]).name.split(".")[0]
            self.assertEqual(scores[model], command[command.index("-T") + 1])

    def test_hmmer_failure_stops_with_actionable_message(self):
        for exception, message in [(FileNotFoundError(), "Install HMMER"),
                                   (subprocess.CalledProcessError(2, "hmmsearch"), "exit 2")]:
            with mock.patch.object(fegenie.subprocess, "run", side_effect=exception):
                with self.assertRaisesRegex(SystemExit, message):
                    fegenie.run_hmmsearch("model.hmm", "proteins.faa", "out", "27.3", 1)


class ResourceTests(unittest.TestCase):
    def test_defaults_are_relative_to_script_not_working_directory(self):
        with mock.patch.dict(os.environ, {"iron_hmms": "", "rscripts": ""}):
            self.assertEqual((str(ROOT / "hmms/iron"), str(ROOT / "rscripts")),
                             fegenie.resolve_resources())

    def test_explicit_overrides_and_invalid_override(self):
        with mock.patch.dict(os.environ, {"iron_hmms": str(ROOT / "iron"), "rscripts": str(ROOT)}):
            self.assertEqual((str(ROOT / "iron"), str(ROOT)), fegenie.resolve_resources())
        with mock.patch.dict(os.environ, {"iron_hmms": "/missing-fegenie-library"}):
            with self.assertRaisesRegex(ValueError, "set iron_hmms"):
                fegenie.resolve_resources()

    def test_help_without_resources_path_registration_or_cwd_writes(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            script = directory / "standalone.py"
            script.write_text((ROOT / "FeGenie.py").read_text())
            link = directory / "launcher.py"
            link.symlink_to(script)
            cwd = directory / "cwd"
            cwd.mkdir()
            env = dict(os.environ, iron_hmms="/missing", rscripts="/missing", PATH="/usr/bin:/bin")
            for args in ([str(script), "-h"], [str(link), "--help"], [str(script)]):
                result = subprocess.run([sys.executable] + args, cwd=cwd, env=env,
                                        text=True, capture_output=True)
                self.assertEqual(0, result.returncode, result.stderr)
                self.assertIn("usage:", result.stdout + result.stderr)
                self.assertEqual([], list(cwd.iterdir()))

    def test_symlink_resolves_actual_checkout(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = Path(directory) / "FeGenie.py"
            launcher.symlink_to(ROOT / "FeGenie.py")
            with mock.patch.object(fegenie, "__file__", str(launcher)), \
                    mock.patch.dict(os.environ, {"iron_hmms": "", "rscripts": ""}):
                self.assertEqual(str(ROOT / "hmms/iron"), fegenie.resolve_resources()[0])

    def test_missing_cutoff_stops_cli_before_output_creation(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            library = directory / "hmms"
            (library / "category").mkdir(parents=True)
            (library / "category/unlisted.hmm").touch()
            (library / "HMM-bitcutoffs.txt").write_text("HMM\tsoft_bitscore_cutoff\n")
            output = directory / "output"
            env = dict(os.environ, iron_hmms=str(library))
            result = subprocess.run([sys.executable, str(ROOT / "FeGenie.py"),
                                     "-bin_dir", str(directory), "-bin_ext", "faa", "-out", str(output)],
                                    env=env, text=True, capture_output=True, cwd=directory)
            self.assertNotEqual(0, result.returncode)
            self.assertIn("unlisted.hmm", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse(output.exists())


class SetupTests(unittest.TestCase):
    def test_conda_setup_links_checkout_without_shell_activation(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            binary = directory / "conda"
            binary.write_text("#!" + sys.executable + "\n" + '''
import json, os, sys
from pathlib import Path
args = sys.argv[1:]
with open(os.environ["SETUP_LOG"], "a") as log:
    log.write(json.dumps(args) + "\\n")
prefix = Path(os.environ["TEST_CONDA_PREFIX"])
if args[0] == "create":
    (prefix / "bin").mkdir(parents=True)
elif args[0] == "run":
    code = args[args.index("-c") + 1]
    sys.argv = ["-c", args[-1]]
    sys.prefix = str(prefix)
    exec(code)
else:
    raise SystemExit("Unexpected global Conda operation")
''')
            binary.chmod(0o755)
            # Avoid extracting the bundled test archive during this installer contract test.
            tar = directory / "tar"
            tar.write_text("#!/bin/sh\nexit 0\n")
            tar.chmod(0o755)
            log = directory / "log"
            prefix = directory / "environment"
            env = dict(os.environ, PATH=str(directory) + os.pathsep + os.environ["PATH"],
                       SETUP_LOG=str(log), TEST_CONDA_PREFIX=str(prefix), FEGENIE_ENV_NAME="custom-fegenie")
            result = subprocess.run(["bash", str(ROOT / "setup-conda-env.sh")], cwd=directory,
                                    env=env, text=True, capture_output=True)
            self.assertEqual(0, result.returncode, result.stderr)
            commands = [json.loads(line) for line in log.read_text().splitlines()]
            self.assertEqual(["create", "run"], [command[0] for command in commands])
            self.assertIn("--override-channels", commands[0])
            self.assertIn("--strict-channel-priority", commands[0])
            self.assertIn("custom-fegenie", commands[0])
            self.assertEqual(ROOT / "FeGenie.py", (prefix / "bin/FeGenie.py").resolve())
            self.assertIn("conda activate custom-fegenie", result.stdout)

    def test_conda_solver_failure_stops_setup(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            binary = directory / "conda"
            binary.write_text('#!/bin/sh\necho "Solver failed" >&2\nexit 43\n')
            binary.chmod(0o755)
            env = dict(os.environ, PATH=str(directory) + os.pathsep + os.environ["PATH"])
            result = subprocess.run(["bash", str(ROOT / "setup-conda-env.sh")], cwd=directory,
                                    env=env, text=True, capture_output=True)
            self.assertEqual(43, result.returncode)
            self.assertIn("Solver failed", result.stderr)
            self.assertNotIn("Setup complete", result.stdout)

    def test_manual_setup_uses_own_directory_and_propagates_r_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            binary = directory / "Rscript"
            binary.write_text('#!/bin/sh\nprintf "%s" "$1" > "$SETUP_LOG"\nexit 42\n')
            binary.chmod(0o755)
            log = directory / "log"
            env = dict(os.environ, PATH=str(directory) + os.pathsep + os.environ["PATH"], SETUP_LOG=str(log))
            result = subprocess.run(["bash", str(ROOT / "setup.sh")], cwd=directory,
                                    env=env, text=True, capture_output=True)
            self.assertEqual(42, result.returncode)
            self.assertEqual(str(ROOT / "install_r_packages.R"), log.read_text())
            self.assertNotIn("packages installed", result.stdout)

    def test_shell_scripts_parse(self):
        for name in ("setup.sh", "setup-conda-env.sh"):
            subprocess.run(["bash", "-n", str(ROOT / name)], check=True)


if __name__ == "__main__":
    unittest.main()
