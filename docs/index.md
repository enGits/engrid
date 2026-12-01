# enGrid

*enGrid* is an open-source mesh generator for CFD. It builds a triangulated surface mesh from an imported geometry,
grows a prismatic boundary layer on the walls, fills the volume with tetrahedra and exports the result to
OpenFOAM, DrNUM and other solvers. A Qt GUI drives the interactive work; the batch mode runs the same chain
from the command line.

<div class="grid cards" markdown>

-   :material-download: **Getting started**

    Install enGrid, mesh a first geometry and learn the concepts the rest of the manual builds on.

    [:octicons-arrow-right-24: Installation](getting-started/installation.md)

-   :material-school: **Tutorials**

    Three worked cases shipped with the source: the damper, the sphere and the two cubes.

    [:octicons-arrow-right-24: Tutorials](tutorials/index.md)

-   :material-book-open-variant: **Reference**

    Mesh rules, sources, boundary layer, flow conditions, batch options, file formats.

    [:octicons-arrow-right-24: Reference](reference/index.md)

-   :material-scale-balance: **About**

    Licence and how this manual is built.

    [:octicons-arrow-right-24: Licence](about/licence.md)

</div>

!!! note "Work in progress"
    This manual is being written. Pages marked *to be written* are placeholders; the reference pages on mesh
    rules, sources, the boundary layer and flow conditions are the pages which the source tree carried under `doc/`.
