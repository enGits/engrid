# Boundary layer parameters

The prismatic boundary layer of enGrid is set on the tab *boundary layer* of the mesh parameters (menu *Mesh → Edit
mesh parameters*) and built by *Mesh → Create volume mesh*. The batch driver (`engrid --batch GEOMETRY SETTINGS.xml
--layer shell`) reads the same settings from the case. The chain:

1. every wall node gets a layer thickness and a first-cell height (point fields `layer_height`, `layer_y0`);
2. a level-set shell is built around the wall patches at that thickness;
3. one thick prism layer is extruded onto the shell and the outer surface of the layer is smoothed;
4. the layer is divided along every column into N − 1 layers with the spacing recipe;
5. TetGen fills the rest of the volume against the layer top (patch `layer_top`), and the layer is merged back.

All values are stored in the case file, section `engrid/shelllayer/settings`, one `key value` per line (the rules in
`engrid/shelllayer/rules`). A case without the section meshes with the defaults below.

## Wall patches and workflow

| field | key | default | meaning |
|---|---|---|---|
| wall patches | section `engrid/blayer/settings` | none | the patches the layer grows from; with the other patches they must close the volume |
| stop after prism layer | `stop_after_layer` | off | *Create volume mesh* builds the layer and stops; the layer stays in the grid with its top patch `layer_top`, to be looked at before the fill. The batch driver ignores it (`--no-tets` does the same there). |

## Spacing (division into layers)

The thickness per wall node is derived: the recipe's stack is followed until its cell size reaches the last-layer
fraction of the desired surface edge length there. Two spacings. *Dual spacing* (`y_spacing.py`, for a mesh run as its dual, `--dual full` or *Export → OpenFOAM → dual
mesh*): the dual cells along a column are y0, y0 s, y0 s², and so on; the prism layers follow by reflection, which
makes them alternate (2 y0, 2 (s − 1) y0, ..), the price of a dual that grows by s from the wall cell on. *Direct spacing*: the first prism layer is y0
and every next layer grows by s. With the variable count (N = 0) either spacing is laid out as it is and the column takes as many layers as fit, the last
up to three scaled slightly so that the stack ends on the shell; a column shorter than the first layer gets one layer
with y0 scaled down. With a uniform count s is solved per column instead.

| field | key | default | meaning |
|---|---|---|---|
| y0 | `y0` | 0.001 | the first cell at the wall: the dual's wall cell (dual spacing) or the first prism layer (direct spacing) |
| s (growth ratio) | `s` | 1.2 | growth ratio of the dual cells from the second on, or of the prism layers; re-fitted per column |
| N (nodes per column) | `n` | 0 | 0 = as many layers as the column takes: the recipe exact in every column, the count per column, neighbouring columns of different counts closed with pyramids and tets (cap `max_layers`, 100); N ≥ 2 = N − 1 layers in every column with s re-fitted per column, no steps |
| dual spacing (y_spacing.py) | `dual_spacing` | on | ticked: the dual spacing; unticked: the direct spacing |
| thickest (× edge length) | `max_height` | 1 | the layer height per wall node is at most this × the desired edge length (0 = no ceiling); the shell layer fails beyond about 1 on ConcaveConvex and the knife, measured 2026-10-22; where it holds, the stack ends before the last-layer fraction |
| last layer (× edge length) | `last_layer` | 0.5 | the stack ends where its cell size reaches this fraction of the desired surface edge length (a reasonably isotropic top): that height is what the shell is asked for per wall node; the gap cap and the slope limiter may shorten a column, and the stack then takes fewer layers |
| rules per patch | section `engrid/shelllayer/rules` | empty | y0, s, N, last layer and thickest per patch, see below |

### Rules per patch

The rules box of the tab sets the spacing per patch with the grammar of the surface mesher's rules, one rule per
line, ended by a semicolon:

```
NAME [<AND> NAME ..] [<OR> ..] = y0 VALUE [, s VALUE] [, n VALUE] [, last_layer VALUE] [, max_height VALUE];
```

A wall node matches a rule when its patches contain every name of one `<AND>` group (so `W_cube <AND> W_pipe`
is the edge where the two meet, `W_cube <OR> W_pipe` both patches). The settings are the keys of the table above
(`n` is N, nodes per column: 0 = as many layers as the column takes, N ≥ 2 = N − 1 layers in every column of the
patch); a number alone is y0. Where several matching rules set the same setting, the finest value wins: the
smallest y0, s, last layer and thickest, the largest N. A setting no matching rule gives is the tab's field. An
unknown patch name, an unknown setting or a value out of range is reported when the dialog is closed.

```
W_pipe                        = y0 0.0005, s 1.3;
W_fin1_top <OR> W_fin1_bottom = n 6;
W_cube                        = 0.002;
```

The mesher evaluates the rules on the wall nodes and writes the point fields `layer_y0`, `layer_s` and `layer_n`
(the division reads them per column) and `layer_height` (the shell's height field); the batch log lists how many
wall nodes every rule matched. Columns of patches with different counts meet in steps, closed with pyramids and
tetrahedra like the steps of the variable count.

## Shell

The level set of the wall at the distance `layer_height`, triangulated: the surface the prism columns end on.

| field | key | default | meaning |
|---|---|---|---|
| voxel size | `voxel` | 0 | voxel of the shell's level set; 0 = a quarter of the smallest thickness, grown until the narrow band stays within 1e7 voxels (about 100 MB, two minutes per build). Where the shell fails nodes with thicknesses below two voxels (their column or top face passes through the wall, as under the roots of thin fins), those nodes and their surroundings get fine level sets of their own, built without propagation from the unsigned distance at a quarter of their thickness |
| bound the shell, lower / upper factor | `band_lo`, `band_hi` | 0.5, 2 | the shell's distance from the wall is kept between these factors of the thickness (0 = no bound) |
| level-set smoothing | `smooth` | 0 | mean-curvature smoothing iterations of the level set |
| adaptivity | `adaptivity` | 0 | adaptivity of the shell's triangulation, 0 (uniform) to 1 |
| largest slope | `max_slope` | 0.5 | largest growth of the thickness per unit distance along the wall (the slope limiter of the height field) |
| Laplacian sweeps on the shell | `mesh_smooth` | 5 | Laplacian sweeps on the triangulated shell, every move clamped into the band by the exact distance |
| relaxation of those sweeps | `mesh_relax` | 0.5 | new = (1 − w) old + w × mean of the neighbours |
| exact distance | `exact_distance` | on | a shell vertex closer to the wall than requested is moved out to the exact distance |
| add the shell as patch, shell patch name | `shell_patch` | off (empty) | keeps the shell as a patch of its own in the grid, for inspection; it is dropped before the fill |

## Layer

The columns from the wall nodes to the shell, and the smoothing of their outer surface.

| field | key | default | meaning |
|---|---|---|---|
| smoothing sweeps per pass | `top_smooth` | 50 | Laplacian sweeps per pass on the columns of the outer surface, every node put back onto the shell by the nearest point |
| rings of neighbours | `top_rings` | 3 | rings of neighbours around a failing node which are smoothed with it: the reach of the smoothing |

### Expert settings

The defaults are the measured values; the group opens by itself when a value differs from them.

| field | key | default | meaning |
|---|---|---|---|
| passes of check and smoothing | `top_passes` | 10 | passes of check and smoothing around failing prisms; a failure which stays widens its region by a ring per pass |
| validity cap (face pyramid / volume) | `top_pyramid` | 0.05 | a node whose Laplacian position leaves a prism with a face pyramid below this fraction of its volume (1/6 = a right prism, checkMesh's measure) is placed by a search on the shell instead; 0 = the plain Laplacian |
| smallest top triangle angle [deg] | `top_min_angle` | 20 | below it the prism is reported as a sliver and its node smoothed |
| knife plateau in the smoothing [deg] | `top_knife_angle` | 5 | a knife neighbour's column counts in full from this angle above the node's faces, with the sine of its margin below it |
| vector relaxations | `vector_relax` | 10 | relaxations of all layer vectors |
| vector margin [deg] | `vector_margin` | 30 | a node whose vector keeps less than this angle to its faces starts the relaxation from its max-min column |
| knife plateau in the relaxation [deg] | `vector_knife_angle` | 15 | the same plateau in the vector relaxation |
| split margin [deg] | `split_margin` | 30 | a node where no single column keeps this angle to all its faces is marked in the margin file (`shell_layer_margins.vtp`) |
| ray limit (× height) | `ray_limit` | 5 | a ray farther than this factor of the local height from the shell takes the nearest point of the shell |
| cap in gaps | `gap_fraction` | 0.5 | in a gap the height is at most this fraction of the way to the medial surface, and the shell is built again with the capped heights; 0 = off |
| cap in gaps: meeting angle [deg] | `gap_angle` | 60 | the cap applies where the wall met is within this angle of facing the column (a 90 degree corner is left alone) |
| largest area ratio | `area_ratio` | 3 | top/bottom area of a prism within [1/r, r]; out of bounds the prism's nodes are smoothed |
| largest face angle [deg] | `max_angle` | 45 | largest angle between top and base face; reported only |
| thin prism ratio | `height_ratio` | 0.05 | a prism whose top lies closer to the plane of its base than this fraction of its longest base edge is reported as a sliver |
| build even if invalid | `keep_failed` | off | build the layer even if columns or prisms are invalid |

Diagnostics beside the case (in the temp folder for an unsaved case): `shell_layer_margins.vtp` (every wall node with the margin of its column and the marks for splitting), `shell_layer_tops.vtp` (the column tops), and `shell_layer_failed.vtp` (the nodes whose columns or prisms are out of bounds, with the cause; written only when there are any).
