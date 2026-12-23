#!/usr/bin/env bash
# The tree a public release publishes: the committed files without those .gitattributes keeps private (export-ignore), with the
# documentation index of what is left. Runs the public checks on it and refuses private data. Commits and pushes nothing.
#   bash tools/build/export-public.sh TARGET [FORBIDDEN-REGEX]
# TARGET is a fresh clone of the public repository (its files are replaced and staged) or an empty folder. FORBIDDEN-REGEX names
# what must not appear besides user folders, keys and this computer's name, for example an address or an account.
set -eu
target=${1:?usage: export-public.sh TARGET [FORBIDDEN-REGEX]}
root=$(git rev-parse --show-toplevel)
mkdir -p "$target"
target=$(cd "$target" && pwd)
[ "$target" != "$root" ] || { echo "the target is this checkout"; exit 1; }
if [ -d "$target/.git" ]; then git -C "$target" rm -q -r --ignore-unmatch .
elif [ -n "$(ls -A "$target")" ]; then echo "$target is not empty and no clone"; exit 1
else git -C "$target" init -q; fi
git -C "$root" archive --format=tar HEAD | tar -xf - -C "$target"
find "$target" -mindepth 1 -type d -empty -not -path "$target/.git/*" -delete
cd "$target"
for file in $(git -C "$root" ls-files | git -C "$root" check-attr --stdin public-text | sed -n 's/: public-text: published$//p'); do
    git checkout -q HEAD -- "$file" 2>/dev/null || { rm -f "$file"; echo "left out, never published: $file"; }
done
git add -A
python=(python); command -v py >/dev/null && python=(py -3.12)
"${python[@]}" tools/build/public_links.py
"${python[@]}" tools/maintenance/docs_index.py
git add -A
pattern="Users[/\\\\]+$(whoami | sed 's/.*[\\/+]//')|BEGIN (RSA|OPENSSH|EC) PRIVATE|gh[pousr]_[A-Za-z0-9]{30}|sk-ant-[a-z0-9]+-[A-Za-z0-9_-]{20}|$(hostname)${2:+|$2}"
if git grep --cached -nIiE "$pattern"; then echo "private data in the tree: nothing is ready to publish"; exit 1; fi
git -c user.name=export -c user.email=export@example.invalid commit -q --allow-empty -m "check"
bash tools/build/ci-checks.sh || { git reset -q --soft HEAD~1 2>/dev/null || true; exit 1; }
git reset -q --soft HEAD~1 2>/dev/null || git update-ref -d HEAD
new=$(comm -13 <(git ls-tree --name-only HEAD 2>/dev/null | sort) <(git ls-files | cut -d/ -f1 | sort -u) | tr '\n' ' ')
[ -z "$new" ] || echo "NEW at the top level, look before publishing: $new"
echo "ready: $(git ls-files | wc -l) files staged in $target"
