# Contributions

Tools proposed for the main pipeline arrive here as pull requests, usually from the DynSysLab Agent's
`submit_contribution`. Each one adds `contrib/<name>/`, which contains:

- the extension source and its `CMakeLists.txt`, built against the installed SDK;
- `README.md`, with what the tool does, its references and the evidence that it works;
- `example.job.json`;
- `contribution.json`, with the SHA-256 of each file and the pipeline version it was built against.

## Review (maintainer)

1. Read the README and the source, and build the extension against the current SDK.
2. Run `example.job.json` and check its evidence.
3. Check it against `AGENTS.md`:
   - reusable algorithms belong in the C++ core, with a documented API and CLI gate;
   - cited papers;
   - files under 500 lines;
   - provenance kept.
4. Decide:
   - **Accept:** port it into the pipeline in the private checkout, add tests and documentation, and release it
     (see the release procedure). Then label the pull request `accepted`, comment with the release that contains it,
     and close it.
     - Agents see the release as a pipeline update.
     - Merge `contrib/<name>/` itself only if the code is to ship as a bundled extension rather than a port.
   - **Decline:** label it `declined` and close it with the reason. The contributor's agent shows the reason under
     `/contributions`.

Nothing in `contrib/` is built or loaded by the pipeline until it has been ported or deliberately bundled.
