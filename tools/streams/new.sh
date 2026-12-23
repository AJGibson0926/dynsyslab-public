#!/usr/bin/env bash
# Usage: bash tools/streams/new.sh NAME [BASE]
# Creates the stream's worktree (.claude/worktrees/stream-NAME, branch stream/NAME from BASE, default
# main's HEAD) and configures its own Ninja build directory (<worktree>/build/sf) with sccache as the
# compiler launcher, so its first build reuses objects any other stream already compiled. Takes ~2
# minutes; no lock, no vcpkg install. Safe to rerun: an existing worktree is only reconfigured.
# For a small fix, bash tools/streams/reuse.sh takes over a finished stream's built worktree instead.
set -e
. "$(dirname "$0")/common.sh"
name="$1"; base="${2:-HEAD}"
[ -n "$name" ] || { echo "usage: new.sh NAME [BASE]"; exit 2; }
wt=$(stream_dir "$name")
cd "$MAIN"
[ -d "$wt" ] || git worktree add -b "stream/$name" "$wt" "$base"
launcher=""
# sccache cannot cache a compile that uses a precompiled header (/Yc, /Yu). Stream builds turn the Eigen
# modules' header off, so their minutes-long compiles are cached like every other file.
# The launcher (tools/build/dsl_cc_launcher.cpp) rewrites the header paths sccache replays on a hit to this worktree's
# own, so ninja watches the right files (docs/BUILD_SPEED.md).
if [ -n "$SCCACHE" ]; then
  wrap="$(ensure_launcher "$wt");$(cygpath -m "$wt");$SCCACHE"
  launcher="\"-DCMAKE_C_COMPILER_LAUNCHER=$wrap\" \"-DCMAKE_CXX_COMPILER_LAUNCHER=$wrap\" -DCMAKE_DISABLE_PRECOMPILE_HEADERS=ON"
  # Link for development, not for shipping: incremental, no dead-code or identical-folding passes. A one-file UI edit
  # relinked DynSysLab.exe in 65 s of wall time with the default /OPT:REF,ICF and 22 s with these (docs/BUILD_SPEED.md).
  launcher="$launcher \"-DCMAKE_EXE_LINKER_FLAGS_RELEASE=/INCREMENTAL /OPT:NOREF /OPT:NOICF\" \"-DCMAKE_SHARED_LINKER_FLAGS_RELEASE=/INCREMENTAL /OPT:NOREF /OPT:NOICF\""
else echo "sccache not found (winget install Mozilla.sccache): this stream compiles everything itself"; fi
BASEDIR="$wt" run_msvc "cmake -S \"$(cygpath -w "$wt")\" -B \"$(cygpath -w "$wt/build/sf")\" -G Ninja ^" \
  " -DCMAKE_BUILD_TYPE=Release -DDYNSYSLAB_BUILD_TESTS=ON -DDYNSYSLAB_BUILD_PYTHON=OFF $launcher ^" \
  " -DCMAKE_TOOLCHAIN_FILE=\"$VCPKG_TOOLCHAIN\" -DVCPKG_TARGET_TRIPLET=x64-windows ^" \
  " -DVCPKG_MANIFEST_INSTALL=OFF -DVCPKG_INSTALLED_DIR=$VCPKG_INSTALLED -DVCPKG_MANIFEST_DIR=$wt/native"
echo "stream $name: worktree $wt (branch stream/$name), build dir $wt/build/sf"
