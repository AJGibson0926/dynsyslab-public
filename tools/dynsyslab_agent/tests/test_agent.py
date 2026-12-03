"""Guardrails, integrity manifest, tool scaffolding and contribution packaging. No network, no API key.
Run: python -m unittest discover -s tools/dynsyslab_agent/tests -t tools"""
from __future__ import annotations

import asyncio
import json
import tempfile
import unittest
from pathlib import Path

from dynsyslab_agent import contribute, extensions, pipeline
from dynsyslab_agent.guard import Policy, pre_tool_hook
from dynsyslab_agent.paths import Layout


def make_layout(root: Path) -> Layout:
    install = root / "Programs" / "DynSysLab"
    (install / "bin").mkdir(parents=True)
    (install / "bin" / "dynsyslab-cli.exe").write_bytes(b"cli")
    (install / "release-install.json").write_text(json.dumps({"package": "DynSysLab-0.11.1-windows-x64.zip"}))
    example = install / "resources" / "sdk" / "examples" / "native-extension"
    example.mkdir(parents=True)
    (example / "CMakeLists.txt").write_text("project(DynSysLabOscillatorExtension)\n"
                                            "dynsyslab_add_extension(dynsyslab_example_oscillator\n"
                                            "  OUTPUT_NAME \"dynsyslab-example-oscillator\" SOURCES oscillator_extension.cpp)\n")
    (example / "oscillator_extension.cpp").write_text("// example\n")
    data = root / "Documents" / "DynSysLab"
    return Layout(install=install, data=data, workspace=data / "agent-workspace", archives=data / "archives",
                  state=root / "state").ensure()


class GuardTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.lay = make_layout(Path(self.tmp.name))
        self.policy = Policy(self.lay)

    def tearDown(self):
        self.tmp.cleanup()

    def test_writes_only_in_workspace(self):
        ws = self.lay.workspace
        self.assertEqual(self.policy.check("Write", {"file_path": str(ws / "jobs" / "a.json")})[0], "allow")
        self.assertEqual(self.policy.check("Write", {"file_path": "notes/report.md"})[0], "allow")
        self.assertEqual(self.policy.check("Edit", {"file_path": str(self.lay.install / "bin" / "x.dll")})[0], "deny")
        self.assertEqual(self.policy.check("Write", {"file_path": str(ws / ".." / "escape.txt")})[0], "deny")
        self.assertEqual(self.policy.check("Write", {"file_path": "C:\\Windows\\x.txt"})[0], "deny")

    def test_reads(self):
        self.assertEqual(self.policy.check("Read", {"file_path": str(self.lay.install / "resources" / "README.md")})[0], "allow")
        self.assertEqual(self.policy.check("Read", {"file_path": str(Path.home() / ".ssh" / "id_rsa")})[0], "deny")
        self.assertEqual(self.policy.check("Grep", {"pattern": "x"})[0], "allow")

    def test_shell(self):
        cli = str(self.lay.cli)
        self.assertEqual(self.policy.check("Bash", {"command": "git push origin main"})[0], "deny")
        self.assertEqual(self.policy.check("PowerShell", {"command": "gh pr merge 4"})[0], "deny")
        self.assertEqual(self.policy.check("Bash", {"command": f'"{cli}" systems'})[0], "ask")
        self.assertEqual(self.policy.check("PowerShell", {"command": f'Remove-Item "{self.lay.install}\\bin\\x.dll"'})[0], "deny")
        posix = "/" + str(self.lay.install)[0].lower() + str(self.lay.install)[2:].replace("\\", "/")
        self.assertEqual(self.policy.check("Bash", {"command": f"rm {posix}/bin/x.dll"})[0], "deny")
        self.assertEqual(self.policy.check("PowerShell", {"command": "echo $env:DYNSYSLAB_ANTHROPIC_KEY"})[0], "deny")
        self.assertEqual(Policy(self.lay, trust_shell=True).check("Bash", {"command": "python scripts/plot.py"})[0], "allow")

    def test_hook_blocks_jobs_on_modified_core(self):
        pipeline.record_manifest(self.lay)
        hook = pre_tool_hook(self.policy, lambda: pipeline.verify_core(self.lay))
        run = {"tool_name": "mcp__dynsyslab__run_job", "tool_input": {"job": "x"}}
        self.assertEqual(asyncio.run(hook(run, "1", None)), {})
        (self.lay.install / "bin" / "dynsyslab-cli.exe").write_bytes(b"patched")
        denied = asyncio.run(hook(run, "2", None))
        self.assertEqual(denied["hookSpecificOutput"]["permissionDecision"], "deny")
        out = asyncio.run(hook({"tool_name": "Write", "tool_input": {"file_path": str(self.lay.install / "a")}}, "3", None))
        self.assertEqual(out["hookSpecificOutput"]["permissionDecision"], "deny")


class ToolAndContributionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.lay = make_layout(Path(self.tmp.name))

    def tearDown(self):
        self.tmp.cleanup()

    def test_scaffold_and_collect(self):
        self.assertEqual(pipeline.installed_version(self.lay), "0.11.1")
        with self.assertRaises(ValueError):
            extensions.tool_dir(self.lay, "../core")
        extensions.scaffold(self.lay, "phase_reduction")
        root = self.lay.workspace / "tools" / "phase_reduction"
        cmake = (root / "CMakeLists.txt").read_text()
        self.assertIn("dynsyslab_user_phase_reduction", cmake)
        self.assertIn("dynsyslab-user-phase-reduction", cmake)
        files, problems = contribute.collect(self.lay, "phase_reduction")
        self.assertTrue(any("template" in p for p in problems))
        self.assertTrue(any("example.job.json" in p for p in problems))
        (root / "README.md").write_text("# phase_reduction\nPhase reduction.\n## References\nWinfree (1967).\n")
        (root / "example.job.json").write_text("{}")
        (root / "build").mkdir()
        (root / "build" / "x.dll").write_bytes(b"binary")
        files, problems = contribute.collect(self.lay, "phase_reduction")
        self.assertEqual(problems, [])
        self.assertNotIn("x.dll", [f.name for f in files])
        info = contribute.manifest(self.lay, "phase_reduction", files, "Phase reduction", "Adds it.", "0.11.1")
        self.assertEqual(set(info["files"]), {"CMakeLists.txt", "README.md", "example.job.json", "oscillator_extension.cpp"})


if __name__ == "__main__":
    unittest.main()
