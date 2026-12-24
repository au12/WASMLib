# Changelog

## 0.2.0 — 2026-12-24

SMLib's booleans gave the wrong solid with `SM_SUCCESS` about once in thirty on random parts of boxes, cylinders, cones, spheres and tori. On the 6,800 random booleans of the last check none was wrong. Each change to SMLib is marked `WASMLib:` in its source and listed with what went wrong and what was measured in [`smlib/README.md`](smlib/README.md).

### Fixed in SMLib
- **Booleans:** which side of a crossing is kept, which regions are solid, crossings that stopped half way, lines against round faces (worked out instead of searched for), rays that hit an edge.
- **Fillets and chamfers:** corners beside smooth edges, at poles and on turned rims, bevels round circles as true cones, and rounds past rounds.
- **Nearest points and crossings** at the very end of an edge were passed over.
- **Volumes, areas and centroids** are summed to about eight figures, and faster.
- **Reads and writes of freed or missing memory**, some thirty of them, found by playing recorded calls back under AddressSanitizer (`tools/native/player.cpp`).
- **Results no longer hang on addresses:** the same calls give the same part, whatever ran before.

### Added
- `brepFaults`, `booleanWitness`, `witnessWrong`, `hairApart`, `settleRegions`: is a result right?
- `brepFromMesh`, `flatMesh`: a closed triangle mesh as a solid of its flat areas, and back.
- `seamsAway`, `withoutSlivers`, `withAnalytics`: tidying.
- Faces whose triangles fold are meshed again; the ones that can't be are named in `wrong`.

### Faster
- Booleans on parts with many faces, sewing and gluing thousands of faces, meshing narrow faces of big surfaces.
