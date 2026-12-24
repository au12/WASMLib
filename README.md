# WASMLib

**NVIDIA's SMLib B-rep solid-modelling kernel, compiled to WebAssembly from source.**

[SMLib](https://github.com/NVIDIA-Omniverse/usd-brep) is the NURBS / analytic boundary-representation kernel NVIDIA
open-sourced (Apache-2.0) in usd-brep: booleans, fillets and chamfers, shelling and offsets, sweeps, skins,
intersections, healing, tessellation. WASMLib carries its `SMLib` and `SM_API` source (from usd-brep 1.0.1, in
[`smlib/`](smlib/README.md)), builds it for the browser, workers and Node, and adds what a JavaScript caller needs:

- **A faster SMLib.** WASMLib's changes to SMLib are commits in this repo, each listed with its measurement in
  [`smlib/README.md`](smlib/README.md): surface derivatives summed the textbook way (and, for degrees 1–3, in code
  written for the degree), booleans that skip face pairs, coplanar edges, edges and vertices that can't meet, deleting
  faces and closing regions without walking the whole shell each time, loop lists gathered in one pass, volumes,
  areas and centroids summed by Gauss's rule from corner to corner instead of stepped along (exact to about eight figures
  however loosely they're asked for, and quicker), point tests on flat faces that skip loops the point is
  nowhere near, and trim curves on cylinders, cones and balls worked out in closed form rather than traced. In DadCAD a knurled knob builds 3.9× faster
  than on the unchanged SMLib, engraved text 2.2–2.4×, a plate of 48 holes 1.7×, a filleted box 1.4×, a shell 1.3×.
- **A sounder SMLib.** Its booleans returned the wrong solid with `SM_SUCCESS` about once in thirty on random parts made of
  boxes, cylinders, cones, balls and rings; held to plain geometry, none of 5 844 is wrong now and 6 are refused. Fillets
  that failed one way round and not the other, triangles inside out, solid and empty space swapped, and the memory faults
  behind crashes that couldn't be told from anything: each with what went wrong and what was measured in
  [`smlib/README.md`](smlib/README.md#bugs-fixed), found by making the failing call again natively
  (`tools/native/`), every call of an app's test suite under AddressSanitizer among them.
- **All of SM_API, one to one** — 176 functions, generated from upstream's headers (`tools/gen_smapi.py`), with
  TypeScript declarations carrying upstream's parameter notes.
- **An object layer** for what SM_API leaves to C++ callers, batched so JavaScript asks once per question: walking a
  Brep's topology; the analytic surface or curve under a face or edge (B-splines that are really lines or circular
  arcs say so); outward normals; meshes as typed arrays grouped by face; edge polylines; mirror and general affine
  transforms; SMLib's own `.smb` files.
- **A mesh for drawing** (`displayMesh`) — as `mesh`, but big B-spline faces that are all of a rectangle of their
  parameters (a thread's flank, a twisted extrusion's side, a loft) are sampled on a grid, with normals from the surface
  and the grid as fine as their curvature needs, and only the other faces are tessellated. SMLib's tessellator works in
  the parameter plane, and on a thread, whose two parameter directions both run round the axis 2° apart, it folds a
  third of the triangles (dark stripes along the thread): an M8 × 30 thread drew in 700 ms with folds, 31 ms without.
  Not watertight where the grid meets its neighbours, so it's for the view — unless `grid.sealed` is set: then each
  grid's rim is stitched to the points its neighbours were tessellated at (seams taken from the grid itself, corners
  shared exactly), so the mesh is watertight and fit to export. Only the faces beside a grid are tessellated for it, not
  the whole Brep: an M8 × 30 bolt exports in 0.44 s instead of 2.2 s, with under 2% of its thread's triangles folded
  (6–32% from the mesher). A grid that can't be sealed falls back to the whole Brep tessellated. Flat faces with
  straight sides aren't tessellated at all in a body of hundreds of them: they take no more than their corners
  (10,800 of them drew in 2.3 s, now 0.1). A thread's flank with something cut through it is meshed straight
  from its outline, which no grid follows (SMLib folded its triangles and they were made again anyway): a knob with a
  tapped M3 set-screw hole drew in 4.3 s, now 0.5.
- **Solids SMLib has no call for** (`bind/build.cpp`): a **screw sweep** — a closed profile moved along an axis while
  it turns about it (threads, helical gears, twisted vases) — as one B-spline face per profile curve, fitted to the
  true screw surface within a tolerance you give, its faces glued along the edges known to meet (SMLib's general stitch
  searches every pair: most of the time on a long thread), its solid closed off without SMLib's search for the outside
  (which side is out is known from the way it moves: an M8 bolt's thread 350 → 15 ms natively) and its volume returned
  exactly; **`mergeDisjoint`**, Breps
  copied side by side into one with no intersecting (SM_API's list union drops pieces of disjoint ones); and
  **`brepBox`**, a bounding box as quick as SMLib's own but tight on turned round faces, whose control nets bulge up
  to two fifths of a radius outside them (SMLib's tight box is ~800× slower on a plate with 48 holes). **`dropCaches`**
  lets go of what SMLib keeps worked out about a Brep's surfaces and curves where it's big: a long thread's flank keeps
  136 MB beside the 1 MB that says what it is. **`cornerBox`** is the box round a Brep's corners alone, at once,
  to tell whether a boolean's result reaches further than it can. **`mitredFillets`** says how two fillets end that meet
  beside an unrounded edge of the other kind (a pocket's rim, at its corners): on until they meet, as other CAD programs do
  (how it starts), or with SMLib's own rounded patch between them.
- **Sweeps along a path of several curves** (`sweepPath`) — SMLib's curve sweep takes one curve, and moves the
  profile's first point (or its middle) onto it; its planar-path sweep re-places the profile by its own rule.
  `sweepPath` keeps the profile where it was drawn: along a line it's pushed (a prism), round an arc turned about the
  arc's axis (planes, cylinders and tori), along anything else carried by SMLib's own sweep surface without being moved
  first. Smooth joins carry on; corners are mitred, as OpenCascade's "right corner" pipe — each pipe run on to the
  plane halfway between the two directions. Volumes and positions match OpenCascade's on straight, bent, cornered,
  closed and free-form paths, with the profile on the path or off it.
- **Shapes from elsewhere** (`brepFromFaces`) — faces given as NURBS surfaces with loops of NURBS curves, made one
  by one and stitched into a solid: how DadCAD brings STEP files (read in TypeScript), OpenCascade's old BRep files and
  solids rebuilt from meshes into SMLib. A face whose curves stray off its surface (a fitted patch held to fitted
  edges) is made from trim curves worked out on the surface instead; the areas of the faces you name come back,
  measured once everything is sewn (measuring one first gives it trim curves, and the sewing then goes another way). Knots must be clamped; a solid with hollows is built whole and the hollows taken away. Give
  each curve the name of the edge it is (`ids`) and edges of one name are joined to each other, up to 0.05 mm apart,
  before SMLib's stitch looks for what lies close: a file whose edges stray, or are shorter than its corners are off,
  goes together as it says it should.
- **A mesh as a solid, and back** (`brepFromMesh`, `flatMesh`, `flatTurns`; `bind/flat.h`) — a closed triangle mesh
  made into a Brep with its flat areas one face each, holes and all, corners and edges shared from the start and nothing
  sewn: 25,000 triangles in 0.4 s and 4 kB a face (sewn, 12 s and 17 kB, and one real mesh in five didn't close). And a
  body of flat faces with straight sides given back as the closed mesh it is, with the turn at each of its edges.
- **A STEP (AP214) writer** — SMLib has none. Planes, cylinders, cones, spheres, tori, lines, circles and ellipses
  are written as such however SMLib holds them (a revolve's side is a surface of revolution to it), everything else as
  (rational) B-splines from SMLib's own control nets, with names and colours; a solid with hollows as one solid with
  voids, solids that touch along an edge each on its own. Checked by reading the files back into OpenCascade (volumes
  agree, shapes valid).
- **Is it right?** (`bind/check.h`, `objects.cpp`) `brepFaults` finds what keeps a Brep from being a clean solid: open and
  loose edges, outlines that don't come round, a wall left between two bodies joined. `booleanWitness` takes points on
  the bodies before a boolean and says what must become of each; `witnessWrong` holds the result to them. `hairApart`
  finds two bodies with something a few thousandths of a millimetre out of line, where a boolean can go wrong without a
  word, and the move that lines them up; `withoutSlivers` takes out the faces next to nothing wide that leaves behind.
  `settleRegions` works out afresh which side of each skin is solid: a profile with a hole in it, turned all the way round,
  comes from SMLib as two solids.
- **Tidying** (`objects.cpp`) `seamsAway` takes out the line where the side of a cylinder, cone, ball or ring is cut in two only
  because its surface starts there: the surface is turned until it starts where the side isn't, and the pieces are one again.
  `startLine` says so of an edge between two pieces of a spline surface, which can't be turned. `netPoints`
  says how many control points a Brep carries, `withAnalytics` puts the plain surface back where a spline is one.
- **Faces meshed afresh** (`bind/mesh.h`, `bind/facemesh.h`): SMLib's tessellator now and then folds a face's triangles,
  or cuts across it, where an outline just touches itself or runs into a cone's tip. Each face's triangles are looked at,
  and one that's wrong is triangulated again from its outline (constrained Delaunay in the parameter plane, on the
  neighbours' own edge points, so the whole stays watertight). A face whose edges lie a little off it, as those of a part
  read from a mesh or another program's file do, is held to no more than they allow. One it can't get right either is named in
  the result's `wrong`.

| | |
|---|---|
| WebAssembly | 7.4 MB (2.5 MB gzip, 1.8 MB brotli) |
| Start-up | ~40 ms to instantiate in Node 22 |
| Upstream's SM_API test suite | **127 / 127 pass** with WASMLib's changes, as without — in WebAssembly (57 s; 78 s without them) and natively (53 s, g++ -O2; 73 s without) |
| Build | Emscripten 7.0: `-O3 -flto -msimd128 -fwasm-exceptions`, 16 MB stack, growable heap to 4 GB |
| Licence | Apache-2.0 (WASMLib and SMLib alike) |

## Use

```js
import createWASMLib from "wasmlib";

const W = await createWASMLib();
W.init();                                               // the kernel's context, and its error messages caught

const plate = W.SmApiCreateBox([0, 0, 0], 60, 40, 6);
const hole = W.SmApiCreateCylinder([30, 20, -1], 4, 8);
const part = W.SmApiBooleanDifference(plate, hole);     // SM_API's contract: the result is `plate`, `hole` is gone

const { brep, map } = W.copyMapped(part, W.brepEdges(part).slice(0, 4));
W.SmApiFilletEdges(brep, map, 2, 1, 1, 1);              // fillets work in place: on a copy here

console.log(W.SmApiBrepComputeVolume(brep, 1e-6));
const m = W.mesh(brep, { chordHeightTol: 0.01, surfaceAngleTolDeg: 10 });   // Float32Array / Uint32Array, by face
const step = W.stepWrite([{ brep, name: "plate", color: [0.9, 0.5, 0.1] }], "plate");

W.destroy(part); W.destroy(brep);
```

- **Handles** are numbers (the object's address). Who owns what follows SM_API exactly — each function's notes in
  `js/smapi.gen.d.ts` say what it consumes, changes or hands over. Faces, edges and vertices belong to their Brep.
  Free what you own with `destroy`.
- **Errors** throw a JavaScript `Error` naming the call, the status and the kernel's own messages:
  `SmApiCreateBox failed: SM_ERR_INVALID_INPUT`.
- Points and vectors are `[x, y, z]`; the object layer's functions are listed in `js/wasmlib.d.ts`.

## Build

```bash
git clone https://github.com/au12/WASMLib && cd WASMLib
source /path/to/emsdk/emsdk_env.sh       # Emscripten 7.0
tools/build.sh                           # → dist/wasmlib.mjs, dist/wasmlib.wasm
tools/build.sh test                      # also upstream's SM_API test suite, run in Node
tools/build.sh native                    # the same suite built natively (the reference)
tools/native/build.sh                    # native replays of real calls, to profile (build-native/replay shell|holes|bolt…)
tools/native/build.sh player -fsanitize=address   # an app's recorded calls made again under a memory checker (build-asan/player)
npm test                                 # WASMLib's own checks of its JavaScript API
```

`dist/` is committed, so `npm install github:au12/WASMLib` works without a toolchain.

## How it compares

WASMLib was built to compare SMLib with OpenCascade inside [DadCAD](https://github.com/au12/DadCAD), whose modelling
engine runs on a kernel interface with interchangeable backends. The full head-to-head — the same parts built by the
same engine on OpenCascade 7 (opencascade.js), OpenCascade 8 (occt-wasm), WASMLib and smlibwasm — is in DadCAD's
[`docs/kernel.md`](https://github.com/au12/DadCAD/blob/main/docs/kernel.md), with what the screw sweep and the
changes to SMLib made. In short (November 2026, Node 22, median of 3):

| | OpenCascade 7 (opencascade.js) | WASMLib | smlibwasm |
|---|---:|---:|---:|
| DadCAD's engine tests (220) | 220 | 220 | 220 |
| WebAssembly, brotli | 5.7 MB | **2.0 MB** | 2.6 MB |
| Load | 360 ms | **123 ms** | 216 ms |
| Fillet a box's 12 edges, then its volume | 38 ms | **33 ms** | 111 ms |
| “DadCAD 2026” engraved into a plate | 699 ms | **622 ms** | 2 039 ms |
| 48 holes cut one at a time | 991 ms | **383 ms** | 726 ms |
| M8 bolt, real thread: build + STL mesh | 7.8 s | **1.0 s** | 6.5 s |
| M8 nut, tapped hole: build | 2.0 s | **0.17 s** | 9.8 s |
| Helical gear | 0.94 s | **0.73 s** | 2.8 s |
| Knurled knob | 2.0 s | **1.2 s** | 8.1 s |
| Shell a filleted box | **53 ms** | 183 ms | 576 ms |
| 48 holes, one boolean | **86 ms** | 149 ms | 616 ms |
| STEP export of a filleted box | 97 ms | **61 ms** | 141 ms |

Every part builds valid with the same volume on each, and WASMLib beats smlibwasm on all 12. Against OpenCascade it
is now ahead on knurls, text, gears, threads (a bolt's 3× quicker since the screw sweep's own region fix), the tapped
nut, booleans one at a time and meshing, and level on fillets; still slower on shells (3.5×) and one boolean with many
tools (1.7×). The WASMLib column is from DadCAD v0.17.0's run (the bolt, shells and holes; the rest from the
four-way run).

## What SMLib doesn't do

No STEP or IGES import (DadCAD reads STEP itself and builds the faces with `brepFromFaces`), no conversion of a mesh
into a Brep (`brepFromMesh` is that), no draft of existing faces, no two-distance chamfer, no imprinting of curves onto a
face (only projecting through a whole body), no twisted extrusion (WASMLib's screw sweep is that), no sweep along several
curves (`sweepPath` is that). DadCAD's backend builds the draft, the chamfer and the imprint from what SMLib does have; see
its `src/kernel/geom/wasmlib`.

## Licence

WASMLib is Apache-2.0 (`LICENSE`). SMLib and SM_API (`smlib/`) are © NVIDIA Corporation & Affiliates, Apache-2.0
(`LICENSE.usd-brep`, also `smlib/LICENSE`), with WASMLib's changes marked in each file it changed; see `NOTICE`. None
of usd-brep's third-party components (OpenUSD, oneTBB, …) are compiled in.
