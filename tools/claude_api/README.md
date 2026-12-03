# DynSysLab on prepaid Claude API credits

Use your Console organization's prepaid API credits when your Claude subscription's weekly usage is used up, and never
pay for more. There are two ways, and you can use both:

| | Claude Code CLI on the API key | `dynsyslab_agent.py` (this folder) |
|---|---|---|
| What it is | The same Claude Code you use now, in a terminal, billed to the Console | A small agent with DynSysLab's own tools (run jobs, plot, Fourier, docs) |
| Best for | Everything, including editing DynSysLab's code | Running studies: solves, post-processing, K-ROMs, control, figures |
| Code needed | None | None (one `pip install`) |
| Spend cap | Console limits only | Console limits plus a per-run `--budget-usd` cap |

The Claude desktop app (its Code tab) cannot use API credits: it signs in only with your subscription
([docs](https://code.claude.com/docs/en/desktop.md)). Claude Code also does not switch to API billing by itself when the
subscription limit is reached; you start an API-key session when you want one
([docs](https://code.claude.com/docs/en/authentication.md)).

## 1. Once, in the Console (online, about 5 minutes)

Sign in at <https://platform.claude.com> and pick the **DynSysLab** organization (top-left).

1. **Check the credits.** Settings > Billing shows the prepaid balance (your $200).
2. **Turn auto-reload OFF.** On the same Billing page, if "Auto-reload" is on, switch it off. Auto-reload is the only
   way the Console buys credits automatically. With it off, requests stop with "credit balance is too low" when the
   balance is used up, and nothing more is charged.
   - Better still: do not keep a payment method on file at all, if the Console lets you.
3. **Set a monthly spend limit** (optional, recommended): Settings > Limits
   (<https://platform.claude.com/settings/spend-limits>). Set it to, say, $200. A request that would exceed it is
   refused ("You have reached your specified API usage limits").
4. **Create an API key**: Settings > API keys > Create key. Name it `dynsyslab-local`. Copy it once; the Console will
   not show it again. Keep it out of the repository and out of chat.

## 2. Once, on this PC

Store the key as a user environment variable (PowerShell; this persists for new terminals):

```powershell
[Environment]::SetEnvironmentVariable("DYNSYSLAB_ANTHROPIC_KEY", "sk-ant-...your key...", "User")
```

It is deliberately *not* named `ANTHROPIC_API_KEY`: Claude Code prefers that variable over your subscription
([precedence](https://code.claude.com/docs/en/authentication.md#authentication-precedence)), so a permanent
`ANTHROPIC_API_KEY` would bill every terminal session to the credits. You set the real name only in the terminal where
you want API billing (below).

For the agent script, install the SDK once:

```powershell
python -m pip install -r tools/claude_api/requirements.txt
```

## 3. When your weekly usage runs out

Open a new PowerShell in the DynSysLab folder and give this terminal (only) the key:

```powershell
$env:ANTHROPIC_API_KEY = $env:DYNSYSLAB_ANTHROPIC_KEY
```

**Option A, Claude Code itself.** Run `claude`. It asks once whether to use the API key; answer yes. `/status` shows the
billing source, and `/cost` the session's spend. Close the terminal to go back to the subscription.

**Option B, the DynSysLab agent.**

```powershell
python tools/claude_api/dynsyslab_agent.py --check
python tools/claude_api/dynsyslab_agent.py "Run the RPE free decay from r = 1.3 for 40 tau and plot r(t) and its Fourier spectrum"
python tools/claude_api/dynsyslab_agent.py --budget-usd 2 --task-file my-study.txt
```

- `--check` verifies the key and the model without generating tokens.
- Each run gets a workspace, `research/api-runs/<time>/` (git-ignored), holding its job files, archives, figures and
  `session.jsonl`, the full log with token counts.
- It stops when:
  - the per-run cap `--budget-usd` is reached (default $5, estimated conservatively from the token counts);
  - the Console balance or spend limit is used up;
  - it reaches 60 turns (`--max-turns`).
- Defaults: model `claude-opus-5-5` at effort `high` (`--effort` changes it).
- Refusal fallbacks are on: if the model declines a request on policy grounds, the API reruns it on a fallback model
  within the same call.

What the agent can do: everything DynSysLab exposes through its MCP server (`dynsyslab-cli mcp`):
- `run_job`, `validate_job`, `plan_job` (solve, post-process, K-ROMs, control, experiments, job groups);
- `list_systems`, `fourier`, `render_figure`, `doctor`, `quickstart`.

It reads the docs, the examples and earlier research jobs. It writes only in its workspace, and it cannot edit
DynSysLab's source; use option A for that.

## Costs, roughly

Claude Opus 5.5 costs $4 per million input tokens and $20 per million output tokens. A short study is often a few tens
of cents. A long one with many tool calls can be a few dollars. Repeated context is cached, at about a tenth of the
price. `session.jsonl` and the Console's Usage page show the real numbers.

## Safety notes

- The script never buys credits; the API cannot. Only Console auto-reload can, and step 1.2 turns it off.
- Billing errors are never retried. Only rate limits and server errors are retried, twice.
- The key stays in your user environment, never in a file in the repository.
- To revoke the key: Console > API keys > delete. Revoking it stops both option A and option B immediately.
