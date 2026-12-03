"""Bring-your-own-key: the user's Anthropic API key, kept in Windows Credential Manager (via keyring), never in a file.

Order: DYNSYSLAB_ANTHROPIC_KEY, then the saved key, then a hidden prompt (offered to be saved). The key is handed
only to the agent's own engine process as ANTHROPIC_API_KEY; nothing else on the machine sees it."""
from __future__ import annotations

import getpass
import os

SERVICE, ACCOUNT, WORKSPACE = "DynSysLab Agent", "anthropic-api-key", "anthropic-workspace-id"

try:
    import keyring
except ImportError:  # pragma: no cover - keyring is bundled in the executable
    keyring = None


def saved() -> str | None:
    if keyring is None:
        return None
    try:
        return keyring.get_password(SERVICE, ACCOUNT)
    except Exception:
        return None


def forget() -> bool:
    """Remove the saved key and workspace ID."""
    if keyring is None:
        return False
    removed = False
    for account in (ACCOUNT, WORKSPACE):
        try:
            keyring.delete_password(SERVICE, account)
            removed = True
        except Exception:
            pass
    return removed


def workspace_id() -> str | None:
    """The Console workspace an organization-level key acts in (sent as anthropic-workspace-id); None for workspace keys."""
    value = os.environ.get("DYNSYSLAB_ANTHROPIC_WORKSPACE")
    if value or keyring is None:
        return value
    try:
        return keyring.get_password(SERVICE, WORKSPACE)
    except Exception:
        return None


def ask_workspace() -> str | None:
    print("This API key belongs to the whole organization, not to one Console workspace, so each request must name a workspace.")
    print("Either create a key inside a workspace (Console > Settings > Workspaces > <workspace> > API keys) and run")
    print("DynSysLabAgent --forget-key, or enter the workspace's ID (Console > Settings > Workspaces; it starts with wrkspc_).")
    value = input("Workspace ID (blank to quit): ").strip()
    if not value:
        return None
    if keyring is not None:
        keyring.set_password(SERVICE, WORKSPACE, value)
        print("Saved with the key.")
    return value


def api_key(interactive: bool = True) -> str | None:
    key = os.environ.get("DYNSYSLAB_ANTHROPIC_KEY") or saved()
    if key or not interactive:
        return key
    print("The DynSysLab Agent uses your own Anthropic API key (Console > Settings > API keys).")
    print("Usage is billed to that key's organization. Paste it below (input is hidden).")
    key = getpass.getpass("API key: ").strip()
    if not key.startswith("sk-ant-"):
        print("That does not look like an Anthropic API key (they start with sk-ant-).")
        return None
    if keyring is not None and input("Save it in Windows Credential Manager for next time? [Y/n] ").strip().lower() in ("", "y", "yes"):
        keyring.set_password(SERVICE, ACCOUNT, key)
        print("Saved. Remove it any time with: DynSysLabAgent --forget-key")
    return key
