# Building enGrid

## Requirements and dependency versions

Use a C++17 compiler, CMake 3.24+, Git and a bootstrapped vcpkg checkout.
Linux/macOS presets use Ninja. Python 3 is optional for dependency notice
collection and its tests; the enGrid executable does not require Python.

`src/vcpkg.json` pins baseline `95fa6fca4cec8e12aab6245fbd3fbb18b47c4418`:

| Dependency | Version at the baseline | Purpose |
| --- | --- | --- |
| Qt base | 6.11.1 | GUI, network, XML and OpenGL widgets |
| VTK | 9.3.0-pv5.12.1#18 | Mesh IO, filters, rendering and Qt integration |
| CGAL | 6.2.1 | Geometry queries and TetGen predicates |
| OpenVDB | 12.0.1 | Level-set offsets and shell meshing |
| CGNS | Resolved when enabled | Optional export |

VTK's Qt feature brings transitive Qt Declarative and SQL dependencies. Package
presence alone does not establish which libraries an installed executable uses.
See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for licence evidence.

Bundled TetGen 1.5 is retained. `ENGRID_TETGEN_CGAL_PREDICATES=ON` selects CGAL
predicates, matching the former Linux build; OFF selects bundled predicates.
Record this setting when comparing mesh results.

## Build isolation

Keep a separate build, installed-package and stage directory for each project,
host, compiler and profile. Do not use another product's `vcpkg_installed` or
copy entire dependency trees into its installation. Sharing read-only vcpkg
recipes and an ABI-keyed binary cache does not require sharing package installs.
Do not update or switch a shared toolchain checkout during active builds.

Every preset places its installed dependencies inside its build directory.
Keep generated builds, downloads, release evidence and validation logs out of
source control. Never configure the same build directory concurrently.

## Linux with the office toolchain

Read `/data1/vcpkg/USAGE.txt` first. The helper below sources
`/data1/vcpkg/env.sh`, uses Clang 18 by default and keeps the office vcpkg
checkout read-only. Installed packages belong to this checkout's build directory;
dependency scratch builds use a build-specific directory under local `/var/tmp`.
Downloads and archives use the office per-user, per-host caches.

Install the selected compiler, CMake, Ninja, Git, pkg-config, autoconf, automake,
libtool, NASM, Bison and Flex, plus the system prerequisites requested by the
ports. On Ubuntu, Qt requires X11/XCB/OpenGL, fontconfig, freetype and xkbcommon
development packages. An administrator can install the XCB prerequisites with:

```sh
sudo apt-get install libxcb1-dev libxcb-cursor-dev libxcb-icccm4-dev \
  libxcb-image0-dev libxcb-keysyms1-dev libxcb-randr0-dev libxcb-render0-dev \
  libxcb-render-util0-dev libxcb-shape0-dev libxcb-shm0-dev libxcb-sync-dev \
  libxcb-util-dev libxcb-xfixes0-dev libxcb-xinput-dev libxcb-xkb-dev \
  libx11-xcb-dev libxrender-dev libxi-dev libxkbcommon-dev libxkbcommon-x11-dev \
  libgl-dev libegl-dev libglu1-mesa-dev libfontconfig1-dev libfreetype-dev
```

Run from the repository root:

```sh
bash src/scripts/configure-linux-office.sh
ENGRID_BUILD="$PWD/build/linux-$(hostname -s)-clang18"
ENGRID_STAGE="$PWD/build/stage/linux-$(hostname -s)-clang18"
cmake --build "$ENGRID_BUILD" --parallel 2
ctest --test-dir "$ENGRID_BUILD" --output-on-failure
cmake --build "$ENGRID_BUILD" --target engrid_notices
cmake --install "$ENGRID_BUILD"
"$ENGRID_STAGE/bin/engrid" -h
"$ENGRID_STAGE/bin/engrid"
```

Set both `CC` and `CXX` to another installed Clang pair to select a different
version; the helper derives the directory suffix from its major version. Its
optional first argument overrides the build directory. `ENGRID_STAGE_PREFIX`
overrides the stage prefix and `ENGRID_VCPKG_ENV` selects another office setup.

After source-only changes, rerun `cmake --build` against the same build. If an
explicit reconfigure is needed without dependency restore, use
`cmake -S src -B "$ENGRID_BUILD" -DVCPKG_MANIFEST_INSTALL=OFF`.
After changing the manifest, baseline, triplet or features, run the configure
helper again to re-enable dependency installation.

## Standalone Linux toolchain

For a personal writable vcpkg checkout compatible with the pinned baseline:

```sh
export VCPKG_ROOT="$HOME/dev/toolchains/vcpkg"
cmake --preset linux -S src
cmake --build build/linux-vcpkg --parallel 2
ctest --test-dir build/linux-vcpkg --output-on-failure
cmake --build build/linux-vcpkg --target engrid_notices
cmake --install build/linux-vcpkg
./build/stage/linux/bin/engrid -h
```

For a shared read-only checkout, also redirect vcpkg's `--x-buildtrees-root` and
`--x-packages-root` to writable build-specific scratch directories. The office
helper handles this; the standalone preset does not implement office policy.
The `x64-linux-dynamic` community triplet selects shared dependencies. Installed
enGrid libraries use relative RPATHs; verify the installed library/plugin closure
with `ldd` and Qt plugin diagnostics on the intended deployment system.

## Windows

Use Visual Studio 18 2026 with desktop C++ and a Windows SDK. From the repository
root, set `VCPKG_ROOT` to a compatible checkout and run:

```powershell
$env:VCPKG_ROOT = 'C:\dev\toolchains\vcpkg'
cmake --preset windows -S src
cmake --build build/windows-vcpkg --config Release --parallel 2
ctest --test-dir build/windows-vcpkg -C Release --output-on-failure
cmake --build build/windows-vcpkg --config Release --target engrid_notices
cmake --install build/windows-vcpkg --config Release
& .\build\stage\windows\bin\engrid.exe -h
& .\build\stage\windows\bin\engrid.exe
```

The preset uses `%SystemDrive%/vcpkg-build/engrid` for short dependency scratch
paths, avoiding MSVC generated-header path limits. Override
`VCPKG_INSTALL_OPTIONS` with another short writable scratch root if necessary.
Installed packages stay in the project's build directory. Preserve completed
packages and caches when recovering an interrupted restore.

`engrid.exe` and `libengrid.dll` share the build configuration directory.
Installation resolves the native DLL import closure and deploys Qt libraries
and plugins; it does not copy all vcpkg binaries. Compiler-runtime deployment
is separate: use the supported Visual C++ Redistributable. Production installer,
clean-machine deployment, signing and release qualification remain separate work.

## macOS (experimental)

Install Xcode command-line tools, CMake and Ninja. The `macos-arm64` preset uses
`arm64-osx-dynamic`; use the same configure/build/test/install sequence as Linux
with that preset. Intel builds need a local preset using `x64-osx-dynamic` and
`x86_64`. Both architectures, app-bundle deployment, signing and notarisation
remain untested.

## Optional features and mesh verification

Release presets enable `ENGRID_USE_OPENVDB` and disable `ENGRID_USE_CGNS`.
Disabling OpenVDB removes level-set offset/shell functionality. Enabling CGNS
selects the manifest's CGNS feature and export linkage. Use a separate build
for a different feature/ABI profile.

The existing regression harness needs OpenFOAM `checkMesh`:

```sh
ENGRID="$ENGRID_STAGE/bin/engrid" \
  OUT_ROOT="$ENGRID_BUILD/regression" \
  OPENFOAM_BASHRC=/opt/openfoam11/etc/bashrc \
  bash tests/run_batch_regression.sh sphere sphere-case gui-case pipe pipe-open cube concave
```

The harness gates all nine cases on topology, closure, positive volumes and
areas, face pyramids and orientation. It reports other quality metrics against
`tests/regression_tracked.txt`; keep that reference unchanged during migration
verification. Record the checker version and predicate selection with results.
Compare topology, quality, cell
counts and checkMesh invariants with a pre-migration build; CLI help tests alone
do not qualify a mesher. Qt 6 hash iteration and newer CGAL can affect numerical
results despite deterministic hash seeding. No mesh equivalence is claimed.

Batch entry points use Qt's `offscreen` platform plugin by default. Installation
explicitly includes it alongside the GUI platform plugin; verify batch runs
using the installed executable so a missing deployed plugin is detected.

The GCC 13 Linux build and three CTest checks (notice collection and two CLI help
checks) have passed. Clang qualification is ongoing. GUI/mesh tests, clean-system
deployment and release qualification still need successful evidence.

## Dependency notices and releases

`engrid_notices` collects installed licence trees, including VTK's nested
licences, into the build's `release-evidence/`. It records exact package versions,
port revisions and hashes. This inventories installed packages, not proven
runtime dependencies. Generate notices before installation so they are copied
to `share/engrid/licenses/third-party`.

Keep each release's evidence output separate. Inspect final native imports and
Qt plugins, preserve contributor and third-party notices, and satisfy applicable
source/modification obligations before distribution. Existing qmake and Debian
packaging files remain legacy material; CMake/vcpkg is the supported workflow.
