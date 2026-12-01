#!/bin/bash
# Regression for the headless enGrid chain (engrid --batch), verified with OpenFOAM checkMesh invariants.
#
#   tests/run_batch_regression.sh [CASE ...] [-- engrid --batch options]
#
# Gating are the checks which make a mesh a mesh: topology, closed boundary, positive cell volumes and face areas,
# face pyramids, orientation. Quality findings a finite-volume solver survives are TRACKED, not gating: negative face
# tets and concave cells only break tet-based algorithms (Lagrangian tracking, findCell; a node-centred dual is
# non-convex by construction), skewness and non-orthogonality are accuracy, small determinants are warnings -- they
# are printed per case next to the stored reference (tests/regression_tracked.txt) together with the layer's own
# out-of-bounds count; UPDATE_TRACKED=1 rewrites a case's reference lines from the run (decided with Oliver 2026-10-25).
#
# The tracked numbers gate on DRIFT, not on their value (2026-11-16): a run is deterministic, so a number which leaves
# its tolerance around the reference means the chain has changed -- wanted or not, somebody has to look and either fix
# it or re-baseline with the reason in the commit (the per-shell orientation of 74021728 moved the concave case by 553
# cells and nobody saw it for six days: every invariant held). Tolerances, wide enough for another compiler or library
# version, far narrower than a real change:
#   cells                                    within 0.5 % of the reference, either way
#   the six counts (face_tets ... layer_out_of_bounds)   not above the reference by more than max(2, 5 %)
#   max_skewness                             not above 1.05 x the reference
#   nonortho_max                             not above the reference + 1 degree
# A count or a maximum BELOW its reference never fails (it is printed as "better"; re-baseline when it is meant).
# A metric without a reference is printed "(no ref)" and does not gate. TRACKED_GATE=0 switches the drift gate off.
#
# The one-go dual (2026-11-16): every case which ends in a volume mesh also dualises it (--from-case NAME_volume.egc
# --export-only --dual full, seconds per case) and gates on the dualiser's own validation (exit code 5: open cells,
# non-positive volumes, a planar patch whose caps do not tile it). The dual is the mesh DrNUM gets, and it had no
# regression: the repair case failed this validation from 2026-11-12 until the dualiser handled the bent rim. Tracked with the other
# numbers: dual_cells (as cells), dual_folded_faces and dual_subtet_faces (as the counts). A case in DUAL_KNOWN_FAIL is reported and does not
# gate. DUAL=0 skips the stage.
#
# Cases (default: all):
#   sphere         closed body (full sphere in a box, tests/sphere): surface -> 8 prism layers -> TetGen -> polyMesh; gate
#   sphere-case    the GUI workflow on the same body: --from-case on the surface case saved by the sphere run
#                  (layer -> TetGen -> polyMesh, must reproduce the sphere mesh bit for bit); gate
#   gui-case       a case saved from the GUI in Feb 2026 (tests/gui_case: test_shape_01 surface mesh with its .geo.vtu
#                  projection surface, old-format surface settings) with v2 layer settings, --from-case --no-tets; gate
#   pipe           closed pipe with a constriction (tests/pipe/pipe_closed: body of revolution with wall end discs, one
#                  wall patch; opposing layers meet at the throat and in the 90-degree corners at the ends):
#                  surface -> 10 prism layers -> TetGen -> polyMesh; gate
#   pipe-open      the same pipe with inlet and outlet discs: surface -> prism layer -> polyMesh (--no-tets); gate.
#                  With the tet fill it segfaults in TetGen: the wall rim moves with the layer and folds the disc
#                  triangles next to it -- the adjacent-patch termination (parked).
#   cube           cube in a spherical far field (tests/cube_sphere: six cube patches, twelve sharp edges, eight corners,
#                  the dualiser's test case): surface -> 8 prism layers -> TetGen -> polyMesh; gate
#   test_shape_01  body on two symmetry planes: surface -> prism layer -> polyMesh (--no-tets); gate
#   concave        ConcaveConvex (tests/concave_convex: cube with a lid and a pipe in a box; an acute concave wedge of about
#                  11 degrees between the lid's underside and the cube top, sharp convex and concave edges): surface -> prism
#                  layer on the level-set shell with the cap in gaps (0.5) divided into layers -> TetGen -> polyMesh; gate.
#                  Without the cap the layer top folds in the wedge and TetGen stops on the self-intersection; the sheared
#                  prisms the cap keeps valid in the wedge carry a few negative face tets (tracked, 2026-10-25: 6 faces).
#   knife          ConcaveConvexKnife (tests/concave_convex_knife: ConcaveConvex plus two knife-edged delta fins and a box
#                  under the cube): the same chain; gate. The two box-cube saddle nodes (four normals 90 degrees apart, no
#                  single column clears them) leave 3 degenerate prisms --
#                  visible in the tracked numbers (layer_out_of_bounds, face_tets), not in the invariants.
#   repair         two stages touching cap on cap, the second rotated by half a segment, and a fin buried in the first
#                  (tests/repair/touching.obj from make_touching.py, three closed shells sharing no node): the repair stage
#                  (--repair: union of the overlap, buried caps removed, rims stitched, patches split at the feature edges)
#                  on a far-field box -> surface -> prism layer -> TetGen -> polyMesh; gate
#
# Environment: ENGRID (default ~/local/bin/engrid.bash), OPENFOAM_BASHRC (default /opt/openfoam11/etc/bashrc, else ~/local/openfoam11-2204/opt/openfoam11/etc/bashrc),
#              OUT_ROOT (default tests/out),
#              UPDATE_TRACKED=1 (rewrite the reference lines of the cases run).
#              TRACKED_GATE=0 (print the tracked numbers without gating on their drift).
#              DUAL=0 (skip the one-go dual of the volume meshes), DUAL_KNOWN_FAIL="case ..." (default below).
# Exit 0 = every gating case ran, holds all invariants and its tracked numbers are within tolerance of the reference;
# 1 = engrid failed; 2 = checkMesh missing/failed; 3 = a gating invariant is violated; 4 = a tracked number drifted;
# 5 = the one-go dual of a volume mesh fails the dualiser's validation.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ENGRID="${ENGRID:-$HOME/local/bin/engrid.bash}"
# OpenFOAM 11: the distribution's /opt/openfoam11 where it exists, else the 22.04 host save extracted under ~/local
# (26.04 ships no OpenFOAM package)
if [ -z "${OPENFOAM_BASHRC:-}" ]; then
  if [ -f /opt/openfoam11/etc/bashrc ]; then
    OPENFOAM_BASHRC=/opt/openfoam11/etc/bashrc
  else
    OPENFOAM_BASHRC="$HOME/local/openfoam11-2204/opt/openfoam11/etc/bashrc"
  fi
fi
OUT_ROOT="${OUT_ROOT:-$HERE/out}"

cases=()
# every case names its layer method: the classical marching layer for the cases whose files carry no shell settings
# (the default of the volume mesher is the level-set shell layer since 2026-10-02, which needs OpenVDB), the shell
# layer where the settings file holds the section engrid/shelllayer/settings; options after -- go to every case
extra=()
while [ $# -gt 0 ]; do
  case "$1" in
    --) shift; extra=("$@"); break ;;
    *)  cases+=("$1"); shift ;;
  esac
done
[ ${#cases[@]} -eq 0 ] && cases=(sphere sphere-case gui-case pipe pipe-open cube test_shape_01 concave knife repair)

TRACKED="$HERE/regression_tracked.txt"
# cases whose one-go dual fails the dualiser's validation with the committed code (reported, not gating): none.
# (repair was one from 2026-11-16 until the bent rim was handled: 4 planar patches whose caps did not tile them.)
DUAL_KNOWN_FAIL="${DUAL_KNOWN_FAIL-}"
TRACK_DRIFT=0
track() {   # name metric value [metric value ...] -- print next to the reference; sets TRACK_DRIFT to the number out of tolerance
  local name="$1"; shift
  local line="  tracked:" new="" worse=0 better=0 metric value ref delta state
  TRACK_DRIFT=0
  while [ $# -ge 2 ]; do
    metric="$1"; value="$2"; shift 2
    ref=$(awk -v c="$name" -v m="$metric" '$1 == c && $2 == m { print $3 }' "$TRACKED" 2>/dev/null)
    if [ -z "$ref" ]; then
      line="$line $metric $value (no ref);"
    else
      delta=$(awk -v v="$value" -v r="$ref" 'BEGIN { d = v - r; if (d > 0) printf "+%g", d; else if (d < 0) printf "%g", d; else printf "=" }')
      line="$line $metric $value (ref $ref, $delta);"
      # ok / better / drift by the tolerances of the header
      state=$(awk -v m="$metric" -v v="$value" -v r="$ref" 'BEGIN {
        if (m == "cells" || m == "dual_cells") { t = 0.005*r; s = (v > r + t || v < r - t) ? "drift" : "ok" }
        else if (m == "max_skewness") { s = (v > 1.05*r) ? "drift" : (v < r ? "better" : "ok") }
        else if (m == "nonortho_max") { s = (v > r + 1.0) ? "drift" : (v < r ? "better" : "ok") }
        else                          { t = 0.05*r; if (t < 2) t = 2; s = (v > r + t) ? "drift" : (v < r ? "better" : "ok") }
        print s }')
      case "$state" in
        drift)  worse=$((worse + 1)); line="$line <-- DRIFT" ;;
        better) better=$((better + 1)) ;;
      esac
    fi
    new="$new$name $metric $value"$'\n'
  done
  echo "$line"
  [ $better -gt 0 ] && echo "  tracked: $better number(s) better than the reference (re-baseline with UPDATE_TRACKED=1 when the change is meant)"
  [ $worse -gt 0 ] && echo "  tracked: $worse number(s) out of tolerance (see the header; UPDATE_TRACKED=1 re-baselines, the reason goes into the commit)"
  TRACK_DRIFT=$worse
  if [ "${UPDATE_TRACKED:-0}" = 1 ]; then
    { echo "# tracked numbers of tests/run_batch_regression.sh: case metric value (UPDATE_TRACKED=1 rewrites a case's lines)"
      [ -f "$TRACKED" ] && grep -v '^#' "$TRACKED" | awk -v c="$name" '$1 != c'
      printf '%s' "$new"; } > "$TRACKED.tmp" && mv "$TRACKED.tmp" "$TRACKED"
  fi
}

run_case() {   # name geometry settings known_fail options...   (geometry = "--from-case" -> settings is the case file)
  local name="$1" geometry="$2" settings="$3" known_fail="$4"; shift 4
  local out="$OUT_ROOT/$name"
  rm -rf "$out"; mkdir -p "$out"
  # the references were made with exactly five surface mesher iterations: the count is pinned and the stop criterion's
  # limits are 0 (it then ends a run only when nothing is inserted or deleted) -- an option after -- comes later on the
  # command line and overrides these
  local pin=(--surface-iterations 5 --fluctuation-limit 0 --change-limit 0)
  echo "=== case $name: engrid --batch $geometry $settings --out $out ${pin[*]} $* ${extra[*]:-}"
  "$ENGRID" --batch "$geometry" "$settings" --out "$out" "${pin[@]}" "$@" "${extra[@]}" > "$out/engrid.log" 2>&1
  local rc=$?
  grep -E '^\[batch\] (surface mesh|boundary layer|tetrahedral fill|prisms \+ tets|finished|ERROR)' "$out/engrid.log"
  if [ $rc -ne 0 ]; then
    echo "engrid exit code $rc (see $out/engrid.log)"; tail -5 "$out/engrid.log"
    verdict "$name" "$known_fail" 1; return
  fi
  if [ ! -f "$OPENFOAM_BASHRC" ]; then
    echo "OpenFOAM not found ($OPENFOAM_BASHRC) -- cannot run checkMesh"; verdict "$name" "$known_fail" 2; return
  fi
  mkdir -p "$out/system"; cp "$HERE/checkmesh-system/"* "$out/system/"
  ( cd "$out" && set +u && source "$OPENFOAM_BASHRC" > /dev/null 2>&1; checkMesh -allGeometry -allTopology > checkMesh.log 2>&1 )
  local log="$out/checkMesh.log"
  if ! grep -q '^Mesh stats' "$log"; then echo "checkMesh did not run (see $log)"; verdict "$name" "$known_fail" 2; return; fi
  # Invariants (amended 2026-10-25): topology, closed boundary, positive volumes
  # and face areas, face pyramids, orientation. Face tets and concave cells are tracked below, not gating.
  local fail=0
  while IFS= read -r line; do
    if ! grep -q -- "$line" "$log"; then echo "  invariant violated: expected '$line'"; fail=1; fi
  done <<'INVARIANTS'
Boundary definition OK
Cell to face addressing OK
Point usage OK
Upper triangular ordering OK
Face vertices OK
Face-face connectivity OK
Number of regions: 1 (OK)
Boundary openness
Cell volumes OK
Face area magnitudes OK
Face pyramids OK
INVARIANTS
  if grep -q 'possible hole in boundary description\|Open cells found\|Zero or negative cell volume\|Error in face pyramids\|incorrectly oriented' "$log"; then
    grep 'possible hole\|Open cells\|negative cell volume\|face pyramids\|incorrectly oriented' "$log" | sed 's/^/  /'; fail=1
  fi
  sed -n '/^Mesh stats/,/^Checking topology/p' "$log" | grep -E 'points|cells:|prisms|pyramids|tetrahedra|polyhedra' | tr -s ' ' | paste -sd' '
  grep -E '^ \*\*\*|^   \*|Failed|Mesh OK' "$log" | sed 's/^/  /'
  # the tracked numbers: checkMesh's quality findings and the layer's own out-of-bounds count
  local cells face_tets concave_cells skew_faces max_skew nonortho_max nonortho_faces small_det layer_oob
  cells=$(grep -m1 '^ *cells:' "$log" | awk '{print $2}')
  face_tets=$(grep -m1 'Error in face tets' "$log" | sed 's/.*face tets: \([0-9]*\) faces.*/\1/'); face_tets=${face_tets:-0}
  concave_cells=$(grep -m1 'Concave cells (using face planes) found' "$log" | sed 's/.*number of cells: \([0-9]*\).*/\1/'); concave_cells=${concave_cells:-0}
  skew_faces=$(grep -m1 'highly skew faces' "$log" | sed 's/.*, \([0-9]*\) highly skew.*/\1/'); skew_faces=${skew_faces:-0}
  max_skew=$(grep -m1 'Max skewness' "$log" | sed 's/.*Max skewness = \([0-9.e+-]*\).*/\1/'); max_skew=${max_skew:-0}
  nonortho_max=$(grep -m1 'Mesh non-orthogonality Max' "$log" | sed 's/.*Max: \([0-9.e+-]*\).*/\1/'); nonortho_max=${nonortho_max:-0}
  nonortho_faces=$(grep -m1 'severely non-orthogonal' "$log" | sed 's/.*faces: \([0-9]*\).*/\1/'); nonortho_faces=${nonortho_faces:-0}
  small_det=$(grep -m1 'small determinant' "$log" | sed 's/.*number of cells: \([0-9]*\).*/\1/'); small_det=${small_det:-0}
  layer_oob=$(grep -m1 'nodes of columns and prisms out of bounds' "$out/engrid.log" | sed 's/^\([0-9]*\) nodes.*/\1/'); layer_oob=${layer_oob:-0}
  # the one-go dual of the volume mesh: the dualiser's validation gates, three of its numbers are tracked
  local dual_fail=0 dual_metrics=() vol
  vol=$(ls "$out"/*_volume.egc 2>/dev/null | head -1)
  if [ "${DUAL:-1}" != 0 ] && [ -n "$vol" ]; then
    "$ENGRID" --batch --from-case "$vol" --export-only --no-save --name dual --out "$out/dual" --dual full > "$out/dual.log" 2>&1
    local dual_rc=$? dual_cells dual_folded dual_subtet
    dual_cells=$(grep -m1 -o 'one-go dual written: [0-9]* cells' "$out/dual.log" | awk '{print $4}'); dual_cells=${dual_cells:-0}
    dual_folded=$(grep -m1 -o 'half the triangle areas) [0-9]*' "$out/dual.log" | awk '{print $NF}'); dual_folded=${dual_folded:-0}
    dual_subtet=$(grep -m1 -o 'with a non-positive sub-tet [0-9]*' "$out/dual.log" | awk '{print $NF}'); dual_subtet=${dual_subtet:-0}
    dual_metrics=(dual_cells "$dual_cells" dual_folded_faces "$dual_folded" dual_subtet_faces "$dual_subtet")
    if [ $dual_rc -eq 0 ]; then
      echo "  dual: $dual_cells cells, validation passed"
      case " $DUAL_KNOWN_FAIL " in *" $name "*) echo "  note: the dual of this case was marked known-failing -- update DUAL_KNOWN_FAIL" ;; esac
    else
      echo "  dual: engrid exit code $dual_rc (see $out/dual.log)"
      grep -E '^\[dual\]   (cells: empty|planar patches with a volume mismatch)|^\[batch\] one-go dual written' "$out/dual.log" | sed 's/^/    /' | cut -c1-260
      case " $DUAL_KNOWN_FAIL " in
        *" $name "*) echo "  dual: FAIL (known, not gating)" ;;
        *)           dual_fail=1 ;;
      esac
    fi
  fi
  track "$name" cells "$cells" face_tets "$face_tets" concave_cells "$concave_cells" skew_faces "$skew_faces" max_skewness "$max_skew" \
        nonortho_max "$nonortho_max" nonortho_faces "$nonortho_faces" small_det_cells "$small_det" layer_out_of_bounds "$layer_oob" "${dual_metrics[@]}"
  if [ $fail -ne 0 ]; then verdict "$name" "$known_fail" 3
  elif [ $dual_fail -ne 0 ]; then verdict "$name" "$known_fail" 5
  elif [ $TRACK_DRIFT -gt 0 ] && [ "${TRACKED_GATE:-1}" != 0 ] && [ "${UPDATE_TRACKED:-0}" != 1 ]; then verdict "$name" "$known_fail" 4
  else verdict "$name" "$known_fail" 0; fi
}

overall=0
verdict() {   # name known_fail code
  local name="$1" known="$2" code="$3"
  if [ "$code" -eq 0 ]; then
    echo "RESULT $name: PASS (every invariant holds; the tracked numbers are within tolerance of the reference or the drift gate is off)"
    [ "$known" = "yes" ] && echo "  note: this case was marked known-failing -- update the script"
  elif [ "$known" = "yes" ]; then
    echo "RESULT $name: FAIL (known, not gating; code $code)"
  elif [ "$code" -eq 4 ]; then
    echo "RESULT $name: FAIL (code 4: every invariant holds, but a tracked number drifted from the reference)"; [ $overall -eq 0 ] && overall=$code
  elif [ "$code" -eq 5 ]; then
    echo "RESULT $name: FAIL (code 5: the primal mesh holds every invariant, but its one-go dual fails the dualiser's validation)"; [ $overall -eq 0 ] && overall=$code
  else
    echo "RESULT $name: FAIL (code $code)"; [ $overall -eq 0 ] && overall=$code
  fi
}

for c in "${cases[@]}"; do
  case "$c" in
    sphere)        run_case sphere "$HERE/sphere/sphere_box.begc" "$HERE/sphere/sphere_box_batch.xml" no --layer classical ;;
    sphere-case)   if [ ! -f "$OUT_ROOT/sphere/sphere_box_surface.egc" ]; then echo "=== case sphere-case needs the sphere run first"; overall=1
                   else run_case sphere-case --from-case "$OUT_ROOT/sphere/sphere_box_surface.egc" no --layer classical
                        if cmp -s "$OUT_ROOT/sphere/constant/polyMesh/points" "$OUT_ROOT/sphere-case/constant/polyMesh/points"; then echo "  points identical to the sphere run"
                        else echo "  points DIFFER from the sphere run"; overall=3; fi
                   fi ;;
    gui-case)      run_case gui-case --from-case "$HERE/gui_case/shape_S1.egc" no --layer classical --no-tets ;;
    pipe)          run_case pipe "$HERE/pipe/pipe_closed.begc" "$HERE/pipe/pipe_closed_batch.xml" no --layer classical ;;
    pipe-open)     run_case pipe-open "$HERE/pipe/pipe_constriction.begc" "$HERE/pipe/pipe_constriction_batch.xml" no --layer classical --no-tets ;;
    cube)          run_case cube "$HERE/cube_sphere/cube_sphere.begc" "$HERE/cube_sphere/cube_sphere_batch.xml" no --layer classical ;;
    test_shape_01) run_case test_shape_01 "$HERE/test_shape_01.begc" "$HERE/test_shape_01_batch.xml" no --layer classical --no-tets ;;
    concave)       run_case concave "$HERE/concave_convex/concave_convex.begc" "$HERE/concave_convex/concave_convex_batch.xml" no --layer shell ;;
    knife)         run_case knife "$HERE/concave_convex_knife/concave_convex_knife.begc" "$HERE/concave_convex_knife/concave_convex_knife_batch.xml" no --layer shell ;;
    repair)        run_case repair "$HERE/repair/touching.obj" "$HERE/repair/touching_batch.xml" no --repair 0.005 --farfield-box 1.5 --layer classical ;;
    *) echo "unknown case $c"; overall=1 ;;
  esac
done
echo "=== overall: $([ $overall -eq 0 ] && echo PASS || echo FAIL) (exit $overall)"
exit $overall
