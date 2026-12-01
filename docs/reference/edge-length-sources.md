# Edge length sources

Besides the rules ([surface mesh rules](surface-mesh-rules.md)), which size the mesh by patch, a source sets the edge length in a region
of space. The sources are kept on the tab *sources* of the mesh parameters and stored in the case file in
`engrid/sources`, one line per source. The surface mesher, the tetrahedral fill and the prism layer take the smallest
length of all sources at a point; outside every source they do not act.

| source | line in `engrid/sources` | inside |
|---|---|---|
| sphere | `sphere: NAME; x; y; z; R; L1; L2;` | L1 at the centre, L2 at the radius |
| cone | `cone: NAME; x1; y1; z1; x2; y2; z2; R1; R2; L1; L2;` | a frustum from x1 (R1) to x2 (R2), L1 on the axis, L2 at the rim |
| box | `box: NAME; x1; y1; z1; x2; y2; z2; L;` | L |
| pipe | `pipe: NAME; x1; y1; z1; x2; y2; z2; R1; R2; L1; L2;` | an annulus between R1 and R2 around the axis x1 → x2, L1 at R1, L2 at R2 |
| geometry | `geometry: NAME; FILE; L; VOXEL; OFFSET;` | L inside the closed surface read from FILE, its boundary moved by OFFSET |

## The geometry source

- FILE is an STL, PLY, OBJ, VTP or VTK polydata file. A relative name is looked for in the case directory, then in
  the directory of the settings file of a batch run, then where enGrid runs; the dialog stores the name relative to
  the case directory when the file lies below it, so the case stays portable.
- The surface must be closed: every edge in exactly two triangles. An open surface is refused with the count of its
  open edges, since inside is undefined there.
- OFFSET (0 when left out, as in older lines) moves the boundary of the region outward by that distance, inward when
  it is negative, without a change to the file: the level set's signed distance is compared with OFFSET instead of
  zero. The band of the level set is widened to hold the offset (|OFFSET| / VOXEL + 2 voxels, at least 3), so a
  large offset at a small voxel costs memory and time; the console line names the band. The 3D view shows the
  offset surface.
- Inside and outside are decided by a level set of the surface (OpenVDB) at the voxel size VOXEL, or half the edge
  length when VOXEL is 0. The level set is built once per file and voxel, at the first query, and shared by every
  operation of the session; a query is one lookup whatever the number of triangles. The boundary of the source is
  exact to half a voxel. The build is reported on the console with the voxel, the active voxels, the memory and
  the time.

## The 3D view

The display options hold a group *edge length sources*: *show the sources* draws every source of the case (the
geometry as its surface, the primitives as their shapes) with the opacity of the spin box; the actors follow the
sources of the mesh parameters whenever the view is updated.
