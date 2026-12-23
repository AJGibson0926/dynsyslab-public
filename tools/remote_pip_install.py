"""Remote pip install: installs exactly numpy 2.1.3 and scipy 1.14.1 for the current user from PyPI wheels, nothing else.

Run through the relay as `tool:remote_pip_install` (tools/jobs/remote_pip_install.json) to make a remote worker ready for the
remote_ok tools. Deliberately narrow: no arguments are accepted (any extra argument is refused), the package list, versions and
index are fixed here, only binary wheels are used, and no URL or requirements file is ever passed to pip. It is not a general
remote pip. `--selftest` checks the command line it would run without running it.
"""
import json
import subprocess
import sys

PACKAGES = ("numpy==2.1.3", "scipy==1.14.1")  # cp312 win_amd64 wheels exist for both on PyPI


def command():
    return [sys.executable, "-m", "pip", "install", "--user", "--only-binary=:all:", "--disable-pip-version-check", *PACKAGES]


def selftest():
    cmd = command()
    assert cmd[1:3] == ["-m", "pip"] and cmd[3] == "install"
    assert cmd[4:] == ["--user", "--only-binary=:all:", "--disable-pip-version-check", "numpy==2.1.3", "scipy==1.14.1"]
    assert not any("://" in a or a.startswith(("-r", "--index", "--extra", "-i", "-f", "--find")) for a in cmd[4:])
    print("selftest ok:", " ".join(cmd[1:]))


def main(argv):
    if argv == ["--selftest"]:
        selftest()
        return 0
    if argv:
        print("remote_pip_install takes no arguments (only --selftest)", file=sys.stderr)
        return 2
    code = subprocess.run(command()).returncode
    if code != 0:
        print(f"pip failed with exit code {code}", file=sys.stderr)
        return code
    check = subprocess.run([sys.executable, "-c", "import json,numpy,scipy;print(json.dumps({'numpy':numpy.__version__,'scipy':scipy.__version__}))"])
    return check.returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
