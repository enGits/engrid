# Batch mode

The batch mode runs the meshing chain without the GUI: import, surface mesh, boundary layer, volume fill,
optional dualisation and export. It reads the same case file the GUI writes, so a case set up interactively
runs unchanged on a cluster.

```
engrid --batch GEOMETRY SETTINGS [options]
engrid --batch --from-case CASE.egc [options]
```

| Argument | Meaning |
|---|---|
| `GEOMETRY` | surface geometry to import: `.begc` (Blender export), `.obj` (Wavefront; every object becomes a patch) or `.stl` |
| `SETTINGS` | enGrid case XML (`.egc` or `.xml`) holding the surface and boundary layer settings |
| `CASE.egc` | a case saved from the GUI (or an intermediate case of a batch run): its surface mesh is used as is, import and surface meshing are skipped, the chain starts with the boundary layer |

Exit codes: 0 success, 1 usage error, 2 a stage failed.

!!! warning "To be written"
    The options below follow the usage text of `engrid --batch --help` as of November 2026, grouped and shortened;
    the program's own text is the authority. Each option needs a sentence on when to use it and a link to the
    dialog setting it overrides.

## Output and intermediate files

```
--out DIR                 output directory (default: .); the mesh goes to DIR/constant/polyMesh
--name NAME               base name of the intermediate .egc files (default: geometry base name)
--no-save                 do not write the intermediate .egc cases
--save-iterations         write a case after every surface mesher iteration (diagnosis)
--dnm FILE                write DrNUM's native mesh file (.dnm, HDF5) beside the polyMesh (not with --dual polymesh,
                          unless --dual-in-place is given too); its cells are renumbered for the solver,
                          /mesh/cells/mesh_cell holds their numbers in the polyMesh beside it
```

## Import and repair

```
--fill-holes [N]          close every rim of open edges with at most N edges (default 100) right after the import
--thin-factor F           edge length of an OBJ object named *_thin = F x the smallest extent of its bounding box (default 1.0)
--repair [H]              unite touching and overlapping closed shells into one watertight shell (level-set voxel H)
--farfield-box SPEC       add a far-field box around the imported body: SPEC = F (half-size F x the largest extent) or
                          xmin,xmax,ymin,ymax,zmin,zmax
```

## Surface mesher

```
--surface-iterations N    at most N surface mesher iterations (default 30); the stop criterion ends the mesher earlier
--fluctuation-limit PCT   limit of the fluctuation ratio max(inserted, deleted)/nodes, percent (default 2)
--change-limit PCT        limit of |change ratio| |inserted - deleted|/nodes, percent (default 0.5; 0 = stop only when nothing changes)
--smooth-steps N          smoothing steps per iteration (default 2)
--delaunay-sweeps N       Delaunay sweeps (default 1)
--surface                 --from-case only: run the surface mesher on the loaded mesh before the layer
```

## Boundary layer

```
--no-layer                skip the prismatic boundary layer
--layer shell|classical   the prism layer: on a level-set shell (default if the case has no setting) or the classical marching layer
--march auto|A|B          side of the wall faces the classical layer grows into (auto = into the enclosed volume)
--node-types              stop after the layer's node classification (diagnosis)
```

## Volume fill

```
--no-tets                 skip the TetGen volume fill
--tet-passes N            TetGen passes (default 2: the second pass refines against the first as background mesh)
--tet-refine-quality Q    radius-edge bound of the passes after the first (default 1.6; 0 = none)
--tet-mode refine|background  passes after the first: refine in place (default) or remesh against the previous mesh
```

## Dual mesh

```
--dual none|polymesh|full dualise the volume mesh before the export: polymesh = tets dualised, prisms kept; full = the one-go Dualiser
--dual-feature-angle DEG  feature angle of the dualiser (default 30)
--dual-no-split           --dual full without the prism column split
--dual-split-concave      --dual full: split concave dual polygons into convex pieces (experimental)
--dual-no-validate        --dual full without the validation pass
--dual-merge-thin F       merge thin layer cells with the cells above (default 0 = off)
--dual-merge-measure thickness|volume  what --dual-merge-thin compares (default thickness)
--dual-keep-open-sectors  keep open sector cells at split nodes instead of the unsplit fallback
--dual-merge-top R        merge a column's last layer cell with a much larger tet neighbour above (default 0 = off)
--dual-top-split auto|faces|tets  how the prism column split ends at the layer top (default auto)
--dual-in-place           replace the volume grid by its one-go dual before the export; the dual is saved as NAME_dual.egc
--export-only             --from-case with a saved NAME_volume.egc: run the export stage alone; with a saved
                          NAME_dual.egc and no --dual the dual is written as it is
```

## Flow conditions

```
--flow TEXT               flow conditions: lines "key = value" separated by ';', or @FILE
```

See [flow conditions](flow-conditions.md) for the keys, the formulas and their limits.
