#!/usr/bin/env bash
# Usage: bash tools/streams/new.sh NAME [BASE]
# Creates the stream's worktree (.claude/worktrees/stream-NAME, branch stream/NAME from BASE, default
# main's HEAD) and configures its own Ninja build directory (<worktree>/build/sf). Takes ~2 minutes;
# no lock, no vcpkg install. Safe to rerun: an existing worktree is only reconfigured.
set -e
. "$(dirname "$0")/common.sh"
name="$1"; base="${2:-HEAD}"
[ -n "$name" ] || { echo "usage: new.sh NAME [BASE]"; exit 2; }
wt=$(stream_dir "$name")
cd "$MAIN"
[ -d "$wt" ] || git worktree add -b "stream/$name" "$wt" "$base"
run_msvc "cmake -S \"$(cygpath -w "$wt")\" -B \"$(cygpath -w "$wt/build/sf")\" -G Ninja ^" \
  " -DCMAKE_BUILD_TYPE=Release -DDYNSYSLAB_BUILD_TESTS=ON -DDYNSYSLAB_BUILD_PYTHON=OFF ^" \
  " -DCMAKE_TOOLCHAIN_FILE=\"$VCPKG_TOOLCHAIN\" -DVCPKG_TARGET_TRIPLET=x64-windows ^" \
  " -DVCPKG_MANIFEST_INSTALL=OFF -DVCPKG_INSTALLED_DIR=$VCPKG_INSTALLED -DVCPKG_MANIFEST_DIR=$wt/native"
echo "stream $name: worktree $wt (branch stream/$name), build dir $wt/build/sf"
