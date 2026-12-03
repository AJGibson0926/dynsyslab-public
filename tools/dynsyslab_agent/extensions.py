"""User tools: native extension DLLs kept in the workspace and built against the installed pipeline's SDK.

A tool lives in workspace/tools/<name>/ (CMakeLists.txt from the SDK example, sources, README.md with references,
example.job.json). A job uses it by listing the built DLL in its "extensions" array; post-processing stages reach
an extension method as `postprocessor:<method>` (docs/architecture/NATIVE_CORE_MIGRATION.md, docs/BUILD_NATIVE.md).
The installed pipeline is never rebuilt or relinked."""
from __future__ import annotations

import glob
import re
import shutil
import subprocess
from pathlib import Path

from .paths import Layout

NAME = re.compile(r"^[a-z][a-z0-9_]{1,47}$")
README_TEMPLATE = """# {name}

What it does, in two or three sentences.

## Use in a job

```json
"extensions": ["<absolute path of the built {name}.dll>"]
```

See `example.job.json`.

## Method and references

Cite the paper behind every algorithm here and in the source comments.

## Evidence

Which experiments used it, with archive paths and the numbers that show it works.
"""


def tool_dir(lay: Layout, name: str) -> Path:
    if not NAME.match(name):
        raise ValueError("Tool names are lowercase letters, digits and underscores, starting with a letter (2-48 chars).")
    return lay.workspace / "tools" / name


def scaffold(lay: Layout, name: str) -> str:
    """Copy the SDK's example extension into workspace/tools/<name> and rename its target."""
    target = tool_dir(lay, name)
    if target.exists():
        return f"{target} already exists; edit it in place."
    example = lay.sdk_example
    if not example.is_dir():
        return (f"The installed pipeline has no extension SDK example at {example}. Update the pipeline (/update); "
                "releases since 0.6 ship it under resources/sdk/examples/native-extension.")
    shutil.copytree(example, target, ignore=shutil.ignore_patterns("build", "*.dll"))
    cmake = target / "CMakeLists.txt"
    text = cmake.read_text(encoding="utf-8")
    text = text.replace("dynsyslab_example_oscillator", f"dynsyslab_user_{name}")
    text = text.replace("dynsyslab-example-oscillator", f"dynsyslab-user-{name.replace('_', '-')}")
    text = text.replace("DynSysLabOscillatorExtension", f"DynSysLabUser_{name}")
    cmake.write_text(text, encoding="utf-8")
    (target / "README.md").write_text(README_TEMPLATE.format(name=name), encoding="utf-8")
    return (f"Created {target} from the SDK example (target dynsyslab_user_{name}). Replace the example system or "
            "method with the new tool, keep README.md current, and add example.job.json.")


def _cmake() -> str | None:
    found = shutil.which("cmake")
    if found:
        return found
    for pattern in (r"C:\Program Files\Microsoft Visual Studio\*\*\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe",
                    r"C:\Program Files\CMake\bin\cmake.exe"):
        hits = sorted(glob.glob(pattern))
        if hits:
            return hits[-1]
    return None


def build(lay: Layout, name: str) -> tuple[bool, str]:
    """Configure and build workspace/tools/<name> with the Visual Studio generator (no developer prompt needed)."""
    source = tool_dir(lay, name)
    if not (source / "CMakeLists.txt").exists():
        return False, f"{source} has no CMakeLists.txt; create the tool with new_tool first."
    cmake = _cmake()
    if not cmake:
        return False, ("CMake and a C++ compiler are needed to build tools: install Visual Studio 2022 Build Tools "
                       "with the 'Desktop development with C++' workload (it includes CMake).")
    out = lay.state / "build" / name  # short path: MSBuild fails on paths longer than 260 characters
    steps = [[cmake, "-S", str(source), "-B", str(out), "-G", "Visual Studio 17 2022", "-A", "x64",
              f"-DDYNSYSLAB_SDK_DIR={lay.install}"],
             [cmake, "--build", str(out), "--config", "Release"]]
    log = []
    for step in steps:
        result = subprocess.run(step, capture_output=True, text=True, cwd=source)
        log.append((result.stdout or "")[-3000:] + (result.stderr or "")[-3000:])
        if result.returncode != 0:
            return False, "Build failed:\n" + "\n".join(log)[-5000:]
    dlls = [p for p in out.rglob("*.dll") if "Release" in p.parts]
    if not dlls:
        return False, "The build finished but produced no DLL:\n" + "\n".join(log)[-3000:]
    (source / "bin").mkdir(exist_ok=True)
    copied = []
    for dll in dlls:
        shutil.copy2(dll, source / "bin" / dll.name)
        copied.append(source / "bin" / dll.name)
    return True, "Built:\n" + "\n".join(str(p) for p in copied) + "\nList the DLL in a job's \"extensions\" array."


def list_tools(lay: Layout) -> str:
    rows = []
    for folder in sorted((lay.workspace / "tools").glob("*/")):
        dlls = sorted((folder / "bin").glob("*.dll"))
        rows.append(f"{folder.name}: {'built ' + str(dlls[0]) if dlls else 'not built'}")
    return "\n".join(rows) or "No tools yet. Use new_tool to start one."
