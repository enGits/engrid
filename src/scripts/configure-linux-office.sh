#!/usr/bin/env bash
# Configure a developer-local Clang build against the read-only office vcpkg.
set -euo pipefail

engrid_repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
export CC="${CC:-/usr/bin/clang-18}"
export CXX="${CXX:-/usr/bin/clang++-18}"
if [[ ! -x "$CC" || ! -x "$CXX" ]]; then
    echo "Clang is missing; set CC and CXX to an installed Clang pair." >&2
    exit 2
fi
case "$("$CXX" --version)" in
    *clang*) ;;
    *) echo "CXX must select Clang for this workflow." >&2; exit 2 ;;
esac
engrid_version=$("$CXX" -dumpversion)
engrid_profile="linux-$(hostname -s)-clang${engrid_version%%.*}"
engrid_build="${1:-$engrid_repo/build/$engrid_profile}"
source "${ENGRID_VCPKG_ENV:-/data1/vcpkg/env.sh}"
unset LD_LIBRARY_PATH QT_PLUGIN_PATH QML_IMPORT_PATH QML2_IMPORT_PATH

# Optional developer tools extracted locally during qualification.
engrid_tools="$engrid_build/tools/root/usr"
if [[ -x "$engrid_tools/bin/bison" ]]; then
    export PATH="$engrid_tools/bin:$PATH"
    export BISON_PKGDATADIR="$engrid_tools/share/bison"
fi
engits_cmake_configure "$engrid_repo/src" "$engrid_build" --preset linux \
    -DVCPKG_MANIFEST_INSTALL=ON \
    -DCMAKE_INSTALL_PREFIX="${ENGRID_STAGE_PREFIX:-$engrid_repo/build/stage/$engrid_profile}"
