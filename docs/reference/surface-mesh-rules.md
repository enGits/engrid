# Surface mesh rules

The edge length of the surface mesh is set by rules, typed into the field *rules for mesh resolution* of the tab
*surface mesh* (menu *Mesh → Edit mesh parameters*) and stored in the case file in `engrid/surface/rules`, one rule
per line, each ended by a semicolon:

```
[<FEATURE>] NAME [<AND> NAME ...] [<NOT> NAME ...] [<OR> ...] = LENGTH;
```

- A node matches a rule when it touches every patch named in one of the rule's `<OR>` parts and none of the
  patches the part forbids after `<NOT>`; a node on the line where `cube` and `pipe` meet touches both. Any patch
  a part does not mention does not matter. One patch name follows each `<NOT>`; a part may consist of forbidden
  patches alone.
- `<FEATURE>` in front of a rule restricts all its parts to the nodes on a feature edge or a feature corner of the
  geometry: a line or a vertex of the feature tree, which is built with the case's feature angle. `<FEATURE>`
  alone, without a name, is every feature edge of every patch. The feature nodes of one patch together with every
  node of another take two rules; a `<FEATURE>` after an `<OR>` is an error.
- Of all matching rules the smallest length wins. A node matching no rule gets the maximal edge length of the
  surface settings. The growth factor spreads a small length into its surroundings.
- The same rules, as point sources, size the tetrahedral fill and the lines of the feature tree. An unknown
  name, a rule without `=`, a length which is not a positive number, a patch both required and forbidden in one
  part are errors.

```
wings = 0.1;                                every node of wings
wings <AND> fuselage = 0.02;                the junction line of the two patches
<FEATURE> wings = 0.03;                     the creases and rims of the wing, its junctions included
<FEATURE> wings <NOT> fuselage = 0.03;      the same without the junction with the fuselage: the knife edge
<FEATURE> wings <NOT> fuselage <OR> fins <NOT> fuselage = 0.03;   the knife edges of wings and fins
<FEATURE> = 0.05;                           every feature edge and corner of the geometry
```

A node at the end of a knife edge, where it meets the junction line, touches the fuselage and is left to the
coarser rule; the growth factor pulls it down to the neighbouring knife nodes.

The mesher reads the rules themselves. The table `engrid/surface/table`, which the dialog derives from them, is
read only by a case without a rules text, so a rule in a settings file which has never been through the dialog
sizes the surface in batch as well.
