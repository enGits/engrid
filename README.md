# enGrid
*enGrid* is a mesh generation software with CFD applications in mind. It supports automatic prismatic boundary layer grids for Navier-Stokes simulations and has a Qt based GUI.

A [Doxygen](http://www.stack.nl/~dimitri/doxygen/index.html) created source code documentation can be found here:

http://todtnau.engits.de/engrid-doc/master/html

The documentation is updated automatically and should contain the correct documentation latest one day after a commit to the **master branch**.

## Building enGrid

The current development build uses CMake presets and an isolated, pinned vcpkg
manifest: Qt 6, VTK with Qt/OpenGL support, CGAL 6 and optional OpenVDB.
See [BUILDING.md](BUILDING.md) for Windows/Linux commands, experimental macOS
configuration and validation requirements.

[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) documents dependency licences,
notice collection and separation from proprietary product distributions.

Obsolete Qt 4/VTK 5 distro setup, Netgen builders and historical installer/release
scripts have been retired. Use the CMake/vcpkg workflow above. Remaining qmake
files and plugin examples are legacy material awaiting a separate review.
The Qt 6 migration is in qualification; it is not yet a verified cross-platform release.
