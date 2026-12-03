# DynSysLab Agent

A chat agent for DynSysLab that you download and run on your own Anthropic API key.

- It runs studies with the installed pipeline, which is kept read-only.
- When the pipeline lacks something, it writes and builds new tools in a separate workspace.
- It can propose a useful tool for the main pipeline. The maintainer reviews the proposal.
- Accepted tools reach every agent as an ordinary pipeline update. The agent itself never needs updating for that.

It is built on the [Claude Agent SDK](https://docs.claude.com/en/docs/agent-sdk/overview), the engine behind
Claude Code, so it reads, writes and runs code the way Claude Code does. Below are the limits on where it may write.

## Start

1. Install DynSysLab: `install.ps1` from the [latest release](https://github.com/AJGibson0926/dynsyslab-public/releases).
   The agent also offers to do this on first start.
2. Create an API key in the [Claude Console](https://platform.claude.com/settings/keys).
   - When the Console asks where your code runs, choose **"Somewhere else (use an API key)"**.
   - Turn auto-reload off under Billing if you want spending to stop when your prepaid credits run out.
3. Run `DynSysLabAgent.exe`. On first start it asks for the key, with hidden input, and can save it in Windows
   Credential Manager.
   - Alternatively, set the `DYNSYSLAB_ANTHROPIC_KEY` environment variable.
   - `DynSysLabAgent --forget-key` removes the saved key.

```powershell
DynSysLabAgent.exe --check          # verify the key and the pipeline; spends nothing
DynSysLabAgent.exe                  # chat
DynSysLabAgent.exe "Solve the Duffing double well from x = 1.2 for 50 time units and plot it"
```

| Option | Default | |
|---|---|---|
| `--budget-usd` | 5 | the session stops at this cost |
| `--model` | `claude-opus-5-5` | |
| `--effort` | `high` | |
| `--trust-shell` | off | run shell commands without asking for each one |
| `--auto-update` | off | install pipeline updates without asking |
| `--workspace` | `Documents\DynSysLab\agent-workspace` | where the agent writes |

In the chat:

| Command | What it does |
|---|---|
| `/status` | pipeline version, latest release, integrity |
| `/update` | install the latest pipeline release |
| `/tools` | your workspace tools |
| `/contributions` | review status of what you submitted |
| `/cost` | this session's spend |
| `/exit` | quit |

## Where things live

| Folder | What | Agent access |
|---|---|---|
| `%LOCALAPPDATA%\Programs\DynSysLab` | the installed pipeline, from a verified release | read and run only |
| `Documents\DynSysLab\archives` | archives the jobs write | read |
| `Documents\DynSysLab\agent-workspace` | `tools\`, `jobs\`, `scripts\`, `notes\`, `contributions\` | read and write |
| `%LOCALAPPDATA%\DynSysLab\agent` | integrity manifest, tool build folders | the agent program only |

## Your own pipeline tools

A tool is a native extension: one DLL built against the SDK that ships with the installed pipeline. It is never
compiled into the pipeline itself.

1. `new_tool` copies the SDK's example into `tools\<name>\`.
2. The agent writes the C++ (system, observable, controller or post-processing method), plus:
   - `README.md` with the papers behind the method;
   - an `example.job.json`.
3. `build_tool` builds the DLL into `tools\<name>\bin\`. This needs Visual Studio 2022 Build Tools with
   "Desktop development with C++".
4. Jobs use the tool by listing the DLL:
   - `"extensions": ["...\\tools\\<name>\\bin\\<dll>"]`;
   - a post-processing stage calls a method from the tool as `postprocessor:<method>`.

Scripts in `scripts\` (Python, MATLAB) may read archives and draw figures. Jobs cannot call them, so anything a study
depends on belongs in a tool.

## Proposing a tool for the main pipeline

`submit_contribution` first checks that the tool has a real README, references and an example job. It then shows you
every file it would send, and sends nothing unless you confirm.

- **With the GitHub CLI** installed and signed in (`gh auth login`), it opens a pull request to
  `AJGibson0926/dynsyslab-public` that adds the tool under `contrib/<name>/`.
- **Without it**, it writes a ZIP and gives you the link to a prefilled GitHub issue to attach it to.

The maintainer reviews the proposal:

- **Accepted:** it is ported into the pipeline and released. Your agent sees a new pipeline version and offers to
  install it (`/update`). You do not need to download or update the agent.
- **Declined:** the pull request is closed with a reason. `/contributions` shows the outcome.

## What protects the pipeline

- **Writes:** file edits go through a check that runs before every tool call, including subagents. It allows writes
  only inside the workspace.
- **Shell commands:**
  - Each command is shown to you to approve, unless you used `--trust-shell`.
  - Commands that push to GitHub, change keys or system settings, or touch the pipeline's folder are refused.
    Running the pipeline's own programs is allowed.
  - On Windows, Claude Code cannot isolate shell commands at the operating-system level, so these rules are a policy,
    not a sandbox.
- **Integrity:** the agent records a SHA-256 manifest of the installed pipeline when it installs a verified release.
  It refuses to run any job if a file has changed since. Reinstall with `/update`.
- **Settings:** the agent ignores your own Claude Code settings, hooks and CLAUDE.md files.
- **Key and billing:** it uses only the key you gave it. It never uses a Claude subscription login.

## Building the executable

```powershell
powershell -ExecutionPolicy Bypass -File tools/dynsyslab_agent/build_exe.ps1
```

- This produces `dist\agent\DynSysLabAgent\`, a folder of about 420 MB. Most of that is the Claude Code engine that
  the Agent SDK bundles.
- Ship it as a ZIP release asset beside the pipeline package.
- Tests: `python -m unittest dynsyslab_agent.tests.test_agent`, run from `tools/`.
