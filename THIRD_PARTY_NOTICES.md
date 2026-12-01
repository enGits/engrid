# enGrid licensing and third-party evidence

Dependency evidence for the Qt 6/vcpkg build. This document is not a complete
release notice bundle or a change of licence.

## Existing project rights

`licence.txt`, `gpl.txt` and source headers state GPL-3.0-or-later for enGrid;
documentation uses the GNU FDL (see `fdl-1.3.txt`). Existing contributor
copyrights remain. Private development/repository visibility does not give
enGits permission to relicense other contributors' code as proprietary.
A proprietary edition requires review of ownership/contribution agreements,
permissions or replacement of incompatible contributions and dependencies.
Do not remove notices or relabel the existing project as proprietary.

## Components and authoritative evidence

| Component | Version/source | Licence evidence and required review |
| --- | --- | --- |
| enGrid | Current source revision | GPL-3.0-or-later, `licence.txt`, `gpl.txt`, source headers; preserve outside contributions and supply corresponding source when required |
| TetGen | Bundled 1.5, linked static target tet into libengrid | `src/tetgen/LICENSE`: AGPL-3.0-or-later or a separate WIAS commercial licence; no commercial grant is assumed |
| Predicates | Bundled `src/tetgen/predicates.cxx` | Public-domain declaration by Jonathan Richard Shewchuk in its header; retain provenance; CGAL predicates are selected by default instead |
| Qt base/modules | 6.11.1 at pinned baseline | Module-specific GPL/LGPL/commercial terms and third-party notices; collect exact installed trees rather than assuming all Qt modules share one licence |
| VTK | 9.3.0-pv5.12.1#18 | BSD-style top-level terms plus component licences; installed `share/vtk/copyright` explicitly refers to `licenses/`, which must be collected recursively |
| CGAL | 6.2.1 | GPL/LGPL and other package-specific terms; AABB geometry is compiled into enGrid, not merely a separate command-line tool; proprietary distribution needs a suitable commercial grant or replacement/review |
| OpenVDB | 12.0.1 | Port metadata declares Apache-2.0; verify the exact installed copyright and ancillary terms for this pinned package; do not assume an older release's MPL terms |
| CGNS | Only if explicitly enabled | Record exact installed version/terms when enabled |
| Boost, GMP, MPFR, TBB, compression, image/font and other libraries | Resolved transitively | Exact installed copyright/SPDX evidence, linkage and staged import inspection determine obligations; transitive does not mean exempt |
| Microsoft runtime | Toolchain-selected | Proprietary vendor redistribution review; use supported x64 Redistributable policy, not a mixture of developer CRT DLLs |

Qt-enabled VTK introduces build dependencies such as Qt Declarative and SQL
support. Their presence in the package tree is not proof they are in the
customer payload. Conversely, header-only code compiled into the application
still needs review even without a corresponding DLL.

The notice collector preserves installed metadata rather than flattening
unknown/dual licence expressions. Where a permissive alternative is intended,
record that selection explicitly during release review. Qt font/image/plugin
payloads and every final transitive DLL require review as well.

## TetGen and GPL/AGPL distribution boundary

The bundled TetGen licence is an existing material constraint: it is compiled
into enGrid through the `tet` static library. Keeping development private does
not remove its terms. Before distributing a binary, shipping a proprietary
edition, or exposing a modified mesher through a network service, review the
combined GPL/AGPL obligations and/or obtain the appropriate commercial rights.
Do not assume buying a TetGen licence also resolves enGrid contributor rights
or CGAL's licence requirements.

Primary references: [TetGen 1.5 manual/licensing](https://www.wias-berlin.de/software/tetgen/1.5/doc/manual/manual002.html),
[GNU licence FAQ](https://www.gnu.org/licenses/gpl-faq.html),
[Qt module licensing](https://doc.qt.io/qt-6/licensing.html).
Read the actual copied licence texts and obtain final legal advice for the
intended distribution and service model.

## Separation from DrNUM and DucsiFlow

This work does not change those products' manifests, baselines, source, package
install directories or release notices. Installing a GPL/AGPL build dependency
for enGrid on a developer machine does not by itself change another program's
licence. What matters is the code/libraries actually incorporated, linked or
distributed and the integration model.

Keep enGrid's build/stage/evidence roots separate. Do not copy Qt, CGAL, TetGen,
libengrid or entire vcpkg DLL directories into proprietary product installers.
Exchanging ordinary mesh/case files between independent tools is a different
situation from linking enGrid code into DrNUM. Future combined installers,
plugins, shared libraries or service integrations require a new boundary review;
separate executables alone are not a blanket legal exemption.

## Reproducible collection

After dependency restore:

```sh
cmake --build build/linux-vcpkg --target engrid_notices
```

Use the Windows build path and `--config Release` there. The stdlib-only Python
tool can also be invoked explicitly with `--installed-dir`, `--triplet`,
`--output` and optionally `--stage` to hash the actual staged files. Keep each
release's evidence output separate, so older package notices cannot be mistaken
for its current payload.

Authoritative local evidence is under
`build/<preset>/vcpkg_installed/<triplet>/share/<port>/copyright`, nested licence
directories, upstream notices and `vcpkg.spdx.json`. The generated report records
exact installed versions, port revisions, file hashes and direct/transitive
classification. Unknown/missing terms remain review items; missing notice
evidence causes collection to fail. CMake installs collected third-party texts
under `share/engrid/licenses/third-party` when they have been generated.

The internal `boost-uninstall` package installs a vcpkg build-time CMake wrapper,
not a Boost runtime library. Its installed SPDX recipe identifies MIT but the
package has no separate copyright text. For this specific helper, collection
copies the owning vcpkg checkout's `LICENSE.txt` with its hash and provenance,
and classifies it as build-only. CMake supplies `--vcpkg-root` automatically;
pass it when running the collector manually. Other missing notices still fail.

On Linux, `opengl`, `libiconv`, `pthreads`, `pthread` and `dirent` can be empty
system-library wrappers or dependency aliases. The collector accepts these
without an upstream notice only when their own vcpkg file inventory contains
solely the expected metadata, usage text or CMake wrapper. It copies and hashes
that inventory and explicitly records that no library payload was installed.
An absent inventory or any additional payload still requires licence evidence;
Windows implementations receive no such exception. This does not collect the
host system libraries' notices: inspect those separately if bundling them.

Before external distribution, require successful collection, complete VTK
notices, source/modification provenance, corresponding-source arrangements,
final binary/plugin dependency inspection, and legal approval. No commercial
release clearance is claimed by this migration.
