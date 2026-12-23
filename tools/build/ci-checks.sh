#!/usr/bin/env bash
# Everything the public repository checks on a push besides compiling (.github/workflows/quality.yml), plus the checks of the
# settings files, the module layers, the documentation index and its mathematics. Run it before a release; about 5 minutes.
#   bash tools/build/ci-checks.sh
set -u
cd "$(git rev-parse --show-toplevel)" || exit 1
python=(python); command -v py >/dev/null && python=(py -3.12)
failed=0
check() {
    local name=$1; shift
    local text; text=$("$@" 2>&1)
    if [ $? -eq 0 ]; then echo "ok      $name"; else echo "FAILED  $name"; echo "$text" | tail -20; failed=1; fi
}
check "architecture audit" "${python[@]}" -m quality --strict --baseline quality/architecture_baseline.json
check "interface parity" "${python[@]}" -m unittest tester.tests.test_native_ui_parity_contract
check "Python tests" "${python[@]}" -m tester --all
check "settings files" "${python[@]}" tools/build/settings-check.py
check "module layers" "${python[@]}" tools/build/layering-check.py
check "Python 3.10 syntax" "${python[@]}" tools/build/python310-check.py
check "documentation index" "${python[@]}" tools/maintenance/docs_index.py --check
exit $failed
