#!/bin/bash
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# +                                                                      +
# + This file is part of enGrid.                                         +
# +                                                                      +
# + Copyright 2008-2026 enGits GmbH                                      +
# +                                                                      +
# + enGrid is free software: you can redistribute it and/or modify       +
# + it under the terms of the GNU General Public License as published by +
# + the Free Software Foundation, either version 3 of the License, or    +
# + (at your option) any later version.                                  +
# +                                                                      +
# + enGrid is distributed in the hope that it will be useful,            +
# + but WITHOUT ANY WARRANTY; without even the implied warranty of       +
# + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        +
# + GNU General Public License for more details.                         +
# +                                                                      +
# + You should have received a copy of the GNU General Public License    +
# + along with enGrid. If not, see <http://www.gnu.org/licenses/>.       +
# +                                                                      +
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#
# Run the enGrid of THIS clone's build directory, independent of what is installed in ~/local.
#
#   src/scripts/engrid-dev.sh [-b BUILD_DIR] [--make [-jN]] [-v] [--] [engrid arguments ...]
#
#   -b, --build DIR   build directory, absolute or relative to the clone (default: $ENGRID_BUILD, else build.release)
#   --make [-jN]      run make in the build directory first (no install); -jN sets the job count (default: all cores)
#   -v                print the binary and the library used (to stderr)
#   --                end of the script's options; everything after it goes to engrid
#   -h, --help        this text
#
# Every other argument goes to engrid unchanged, so the script replaces the binary wherever one is expected:
#
#   src/scripts/engrid-dev.sh                                  # GUI
#   src/scripts/engrid-dev.sh --shell-layer CASE.egc ...       # batch modes
#   ENGRID=$PWD/src/scripts/engrid-dev.sh tests/run_batch_regression.sh
#
# Why a script: the binary in the build directory carries the build directory as its runpath, but a library search
# path set in the environment (LD_LIBRARY_PATH, which the usual profiles point at ~/local/lib) takes precedence over
# the runpath. Started plainly, build.release/engrid therefore loads the INSTALLED library from ~/local/lib and runs
# the installed code with the new executable. This script puts the build directory's library in front of the search
# path and starts the executable from there.

set -e

script_dir="$(cd -P "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
clone_dir="$(cd -P "$script_dir/../.." && pwd)"
build_dir="${ENGRID_BUILD:-build.release}"
do_make=0
make_jobs="-j$(nproc 2>/dev/null || echo 4)"
verbose=0

usage() { sed -n '/^# Run the enGrid of THIS/,/^$/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    -b|--build) [ $# -ge 2 ] || { echo "engrid-dev.sh: $1 needs a directory" >&2; exit 2; }
                build_dir="$2"; shift 2 ;;
    --build=*)  build_dir="${1#--build=}"; shift ;;
    --make)     do_make=1; shift
                if [[ $# -gt 0 && "$1" =~ ^-j[0-9]*$ ]]; then make_jobs="$1"; shift; fi ;;
    -v)         verbose=1; shift ;;
    -h|--help)  usage; exit 0 ;;
    --)         shift; break ;;
    *)          break ;;
  esac
done

case "$build_dir" in
  /*) ;;
  *)  build_dir="$clone_dir/$build_dir" ;;
esac

if [ ! -d "$build_dir" ]; then
  echo "engrid-dev.sh: no build directory $build_dir" >&2
  echo "  configured build directories of this clone:" >&2
  for d in "$clone_dir"/build*/; do [ -f "$d/CMakeCache.txt" ] && echo "    ${d%/}" >&2; done
  exit 2
fi

if [ $do_make -eq 1 ]; then
  make -C "$build_dir" --no-print-directory "$make_jobs"
fi

binary="$build_dir/engrid"
lib_dir="$build_dir/libengrid"
if [ ! -x "$binary" ] || [ ! -f "$lib_dir/liblibengrid.so" ]; then
  echo "engrid-dev.sh: $build_dir holds no built engrid (run with --make, or make in that directory)" >&2
  exit 2
fi

export LD_LIBRARY_PATH="$lib_dir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

if [ $verbose -eq 1 ]; then
  echo "engrid-dev.sh: $binary" >&2
  echo "engrid-dev.sh: $(ldd "$binary" | awk '/liblibengrid/ { print $3 }')" >&2
fi

exec "$binary" "$@"
