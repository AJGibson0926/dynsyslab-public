"""Verify the API key and model without generating tokens (the Models API is not billed)."""
from __future__ import annotations

import anthropic

UNSCOPED = "not scoped to a workspace"


def check_key(key: str, model: str, workspace: str | None = None, quiet: bool = False) -> int:
    """0: usable. 2: refused or unreachable. 6: an organization key that needs a workspace ID."""
    headers = {"anthropic-workspace-id": workspace} if workspace else None
    client = anthropic.Anthropic(api_key=key, max_retries=1, default_headers=headers)
    try:
        info = client.models.retrieve(model)
    except anthropic.AuthenticationError:
        if not quiet:
            print("The API key was rejected. Create one in the Console (Settings > API keys), then run with --forget-key.")
        return 2
    except anthropic.APIConnectionError as error:
        if not quiet:
            print(f"Could not reach the API: {error}")
        return 2
    except anthropic.APIStatusError as error:
        if UNSCOPED in str(error):
            if not quiet:
                print("The key is an organization key: it needs a workspace ID, or use a key created inside a workspace.")
            return 6
        if not quiet:
            print(f"The API refused the check ({error.status_code}): {getattr(error, 'message', error)}")
        return 2
    if not quiet:
        print(f"OK: key accepted; {info.id} available ({info.display_name}). No tokens were used.")
    return 0
