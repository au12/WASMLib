#include <unordered_set>
#include <map>
// WASMLib's hand-written object layer: what SM_API leaves to the caller's C++ — walking a Brep's topology, reading a
// face's or an edge's geometry, meshes as typed arrays, lifetimes, files — batched so that JavaScript asks once per
// question rather than once per number.
#include "wl.h"
#include "geom.h"
#include "mesh.h"
#include "check.h"

#include <SmBSplineCurve.h>
#include <SmBSplineSurface.h>
#include <SmCircle.h>
#include <SmCone.h>
#include <SmContext.h>
#include <SmCopyBrepMap.h>
#include <SmCurve.h>
#include <SmCylinder.h>
#include <SmEdge.h>
#include <SmEllipse.h>
#include <SmExtent2d.h>
#include <SmFace.h>
#include <SmFaceuse.h>
#include <SmLine.h>
#include <SmLoop.h>
#include <SmMessages.h>
#include <SmPlane.h>
#include <SmPoly.h>
#include <SmRegion.h>
#include <SmShell.h>
#include <SmSphere.h>
#include <SmSurfOfExtrusion.h>
#include <SmSurface.h>
#include <SmTorus.h>
#include <SmVertex.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <unordered_map>
#include <vector>

// ---------------------------------------------------------------- errors
namespace {
std::string g_trail;

void on_kernel_error(SmStatus s, const TCHAR* const file, ULONG line, const TCHAR* const msg) {
    if (s == SM_ERR_WARNING || s == SM_ERR_MESSAGE) return;
    if (g_trail.size() > 2000) return;
    if (!g_trail.empty()) g_trail += "; ";
    g_trail += wl::status_name(s);
    if (file && *file) {
        std::string f = smos_FromTChar(file);
        const auto p = f.find_last_of("/\\");
        g_trail += " at " + (p == std::string::npos ? f : f.substr(p + 1)) + ":" + std::to_string(line);
    }
    if (msg && *msg) g_trail += " (" + smos_FromTChar(msg) + ")";
}
}  // namespace

/** which side of each skin is solid and which is empty, worked out afresh (WASMLib's own, in SM_API's SmApiBrep.cpp) */
void wl_SettleRegions(SmBrep* pBrep, bool bLook);
void wl_SettleRegions(SmBrep* pBrep);

std::string wl::take_trail() {
    std::string t;
    t.swap(g_trail);
    return t;
}

void wl::raise(const char* name, const std::string& why) {
    const std::string n(name);
    val::global("Error").new_(why.compare(0, n.size(), n) == 0 ? why : n + ": " + why).throw_();
    __builtin_unreachable();
}



namespace {
using namespace wlg;

// ---------------------------------------------------------------- small helpers
template <class T> val typed(const std::vector<T>& v) {
    // a copy owned by JavaScript (a view would go stale when the heap grows)
    return val(typed_memory_view(v.size(), v.data())).call<val>("slice");
}
inline val v3(const SmVector3d& p) { return wl::js(p); }

const char* curve_kind(const SmCurve* c) {
    if (!c) return "none";
    switch (c->GetType()) {
        case SmLine_TYPE: return "line";
        case SmCircle_TYPE: return "circle";
        case SmEllipse_TYPE: return "ellipse";
        case SmParabola_TYPE: return "parabola";
        case SmHyperbola_TYPE: return "hyperbola";
        case SmBSplineCurve_TYPE: return "bspline";
        case SmOffsetCurve_TYPE: return "offset";
        default: return "other";
    }
}
const char* surface_kind(const SmSurface* s) {
    if (!s) return "none";
    switch (s->GetType()) {
        case SmPlane_TYPE: return "plane";
        case SmCylinder_TYPE: return "cylinder";
        case SmCone_TYPE: return "cone";
        case SmSphere_TYPE: return "sphere";
        case SmTorus_TYPE: return "torus";
        case SmBSplineSurface_TYPE: return "bspline";
        case SmSurfOfRevolution_TYPE: return "revolution";
        case SmSurfOfExtrusion_TYPE: return "extrusion";
        case SmOffsetSurface_TYPE: return "offset";
        case SmBlendSurface_TYPE: return "blend";
        default: return "other";
    }
}

/** parameters at fractions of the length (a table of 96 chords, inverted linearly — exact for lines) */
std::vector<double> params_by_length(const EdgeRun& r, const std::vector<double>& fr) {
    const int N = r.c->GetType() == SmLine_TYPE ? 1 : 96;
    std::vector<double> ts(N + 1), cum(N + 1, 0.0);
    SmVector3d prev;
    for (int i = 0; i <= N; ++i) {
        ts[i] = r.t0 + (r.t1 - r.t0) * i / N;
        const SmVector3d p = at(r.c, ts[i]);
        if (i) cum[i] = cum[i - 1] + len(SmVector3d(p.x - prev.x, p.y - prev.y, p.z - prev.z));
        prev = p;
    }
    std::vector<double> out;
    out.reserve(fr.size());
    const double L = cum[N];
    for (double f : fr) {
        if (!(L > 0)) { out.push_back(r.t0 + (r.t1 - r.t0) * f); continue; }
        const double s = std::min(1.0, std::max(0.0, f)) * L;
        int i = int(std::lower_bound(cum.begin(), cum.end(), s) - cum.begin());
        if (i <= 0) { out.push_back(ts[0]); continue; }
        if (i > N) i = N;
        const double seg = cum[i] - cum[i - 1];
        const double k = seg > 0 ? (s - cum[i - 1]) / seg : 0;
        out.push_back(ts[i - 1] + (ts[i] - ts[i - 1]) * k);
    }
    return out;
}

// ---------------------------------------------------------------- the functions
val init() {
    WL_BEGIN
    SmApiGetOrCreateContext();
    smos_SetErrorCallback(on_kernel_error);
    return val::undefined();
    WL_END("init")
}

void destroy(const val& h) {
    if (SmObject* o = wl::ptr<SmObject>(h)) delete o;
}

val typeOf(const val& h) {
    WL_BEGIN
    const SmObject* o = wl::ptr<SmObject>(h);
    if (!o) return val::null();
    val r = val::object();
    r.set("id", static_cast<double>(o->GetType()));
    r.set("cls", smos_FromTChar(o->GetClassString()));
    return r;
    WL_END("typeOf")
}

// ---- topology (borrowed pointers into the Brep that owns them)
val brepTopology(const val& h) {
    WL_BEGIN
    const SmBrep* b = wl::ptr<SmBrep>(h);
    SmTArray<SmFace*> f;
    SmTArray<SmEdge*> e;
    SmTArray<SmVertex*> v;
    SmTArray<SmShell*> s;
    SmTArray<SmRegion*> rg;
    b->GetFaces(f);
    b->GetEdges(e);
    b->GetVertices(v);
    b->GetShells(s);
    b->GetRegions(rg);
    val r = val::object();
    r.set("faces", wl::js(f));
    r.set("edges", wl::js(e));
    r.set("vertices", wl::js(v));
    r.set("shells", static_cast<double>(s.GetSize()));
    r.set("regions", static_cast<double>(rg.GetSize()));
    return r;
    WL_END("brepTopology")
}
val brepFaces(const val& h) { WL_BEGIN SmTArray<SmFace*> f; wl::ptr<SmBrep>(h)->GetFaces(f); return wl::js(f); WL_END("brepFaces") }
val brepEdges(const val& h) { WL_BEGIN SmTArray<SmEdge*> e; wl::ptr<SmBrep>(h)->GetEdges(e); return wl::js(e); WL_END("brepEdges") }
val brepVertices(const val& h) { WL_BEGIN SmTArray<SmVertex*> v; wl::ptr<SmBrep>(h)->GetVertices(v); return wl::js(v); WL_END("brepVertices") }
/** faces grouped by solid: each one's outer skin and the skins of the voids inside it */
val brepSolidFaces(const val& h) {
    WL_BEGIN
    const SmBrep* b = wl::ptr<SmBrep>(h);
    SmTArray<SmRegion*> rs;
    b->GetRegions(rs);
    val out = val::array();
    for (ULONG i = 0; i < rs.GetSize(); ++i) {
        if (rs[i] == b->GetInfiniteRegion() || rs[i]->IsVoid()) continue;
        SmTArray<SmShell*> ss;
        rs[i]->GetShells(ss);
        val list = val::array();
        std::unordered_set<const SmFace*> seen;
        for (ULONG j = 0; j < ss.GetSize(); ++j) {
            if (!ss[j]->IsFaceuseShell()) continue;
            SmTArray<SmFaceuse*> fus;
            ss[j]->GetFaceuses(fus);
            for (ULONG k = 0; k < fus.GetSize(); ++k) if (seen.insert(fus[k]->GetFace()).second) list.call<void>("push", wl::handle(fus[k]->GetFace()));
        }
        if (!seen.empty()) out.call<void>("push", list);
    }
    return out;
    WL_END("brepSolidFaces")
}
/** SMLib's own deep check of a Brep (its AssertValid, every level, down through its faces, edges and surfaces): is it sound? */
bool soundBrep(const val& h) {
    WL_BEGIN
    return wl::ptr<SmBrep>(h)->AssertValid(nullptr, SM_LEVEL_2, SM_WALK) == TRUE;
    WL_END("soundBrep")
}
/** points on the bodies of a boolean (two lists: the `b`s are cut from, joined to or met with the `a`s: "cut", "join" or
 *  "meet") and what must become of each: x, y, z and 0 (on the skin), 1 (in the material) or -1 (outside), one after another.
 *  See check.h */
val booleanWitness(const val& a, const val& b, const std::string& op, int per) {
    WL_BEGIN
    const auto list = [](const val& x) {
        std::vector<const SmBrep*> l;
        for (unsigned i = 0, n = x["length"].as<unsigned>(); i < n; ++i) l.push_back(wl::ptr<SmBrep>(x[i]));
        return l;
    };
    const std::vector<wlc::Witness> w = wlc::witnesses(list(a), list(b), op == "cut" ? wlc::CUT : op == "join" ? wlc::JOIN : wlc::MEET, per);
    val o = val::array();
    for (const wlc::Witness& x : w) { o.call<void>("push", x.p.x, x.p.y, x.p.z, x.want); }
    return o;
    WL_END("booleanWitness")
}
/** how many of those points aren't where they must be in the body a boolean gave (null: nothing left) */
int witnessWrong(const val& h, const val& points) {
    WL_BEGIN
    const SmBrep* p = h.isNull() || h.isUndefined() ? nullptr : wl::ptr<SmBrep>(h);
    const std::vector<double> v = emscripten::convertJSArrayToNumberVector<double>(points);
    std::vector<wlc::Witness> w;
    for (size_t i = 0; i + 3 < v.size(); i += 4) w.push_back({SmPoint3d(v[i], v[i + 1], v[i + 2]), int(v[i + 3])});
    return wlc::wrong(p, w);
    WL_END("witnessWrong")
}
/** how far apart two bodies' sides, axes or corners are that all but line up (a hair: more than rounding, under a fiftieth
 *  of a millimetre), or 0: where a boolean's result is worth looking at. And how far to move `b` for them to line up there
 *  (nothing: moving won't do it). [d, x, y, z]. See check.h */
val hairApart(const val& a, const val& b) {
    WL_BEGIN
    const wlc::Hair h = wlc::hair_apart(wl::ptr<SmBrep>(a), wl::ptr<SmBrep>(b));
    val o = val::array();
    o.call<void>("push", h.d, h.by.x, h.by.y, h.by.z);
    return o;
    WL_END("hairApart")
}
/** work out afresh which side of each skin is solid and which is empty (as every boolean does: see SmApiBrep.cpp). `look`:
 *  don't take it that a part with one skin has the outside on its outside (a boolean's always has, a revolve's hasn't) */
void settleRegions(const val& h, bool look) {
    WL_BEGIN
    wl_SettleRegions(wl::ptr<SmBrep>(h), look);
    return;
    WL_END("settleRegions")
}
/** faces grouped by shell (a solid's outer skin and each void's skin are shells) */
val brepShellFaces(const val& h) {
    WL_BEGIN
    SmTArray<SmFace*> all;
    wl::ptr<SmBrep>(h)->GetFaces(all);
    std::unordered_map<const SmShell*, unsigned> at;
    val out = val::array();
    unsigned n = 0;
    for (ULONG i = 0; i < all.GetSize(); ++i) {
        SmTArray<SmFaceuse*> fus;
        all[i]->GetUpwardFaceuses(fus);
        const SmFaceuse* fu = all[i]->GetUpwardFaceuse();
        const SmShell* s = fu ? fu->GetShell() : nullptr;
        auto it = at.find(s);
        if (it == at.end()) { it = at.emplace(s, n++).first; out.set(it->second, val::array()); }
        val list = out[it->second];
        list.call<void>("push", wl::handle(all[i]));
    }
    return out;
    WL_END("brepShellFaces")
}
val faceEdges(const val& h, bool outerOnly) {
    WL_BEGIN
    const SmFace* f = wl::ptr<SmFace>(h);
    SmTArray<SmEdge*> e;
    if (outerOnly) f->GetOuterLoopEdges(e); else f->GetEdges(e);
    return wl::js(e);
    WL_END("faceEdges")
}
val edgeFaces(const val& h) { WL_BEGIN SmTArray<SmFace*> f; wl::ptr<SmEdge>(h)->GetFaces(f); return wl::js(f); WL_END("edgeFaces") }
val edgeVertices(const val& h) {
    WL_BEGIN
    SmVertex *s = nullptr, *t = nullptr;
    wl::ptr<SmEdge>(h)->GetVertices(s, t);
    val r = val::array();
    r.set(0, wl::handle(s));
    r.set(1, wl::handle(t));
    return r;
    WL_END("edgeVertices")
}
val vertexPoint(const val& h) { WL_BEGIN return v3(wl::ptr<SmVertex>(h)->GetPoint()); WL_END("vertexPoint") }

// ---- geometry
/** a free curve as a run: its whole natural interval */
EdgeRun curve_run(const SmCurve* c) {
    EdgeRun r;
    r.c = c;
    const SmExtent1d iv = c->GetNaturalInterval();
    r.t0 = iv.GetMin();
    r.t1 = iv.GetMax();
    r.a = at(c, r.t0);
    r.b = at(c, r.t1);
    return r;
}
double run_length(const EdgeRun& r) {
    const int N = r.c->GetType() == SmLine_TYPE ? 1 : 256;
    double L = 0;
    SmVector3d prev = at(r.c, r.t0);
    for (int i = 1; i <= N; ++i) {
        const SmVector3d p = at(r.c, r.t0 + (r.t1 - r.t0) * i / N);
        L += len(SmVector3d(p.x - prev.x, p.y - prev.y, p.z - prev.z));
        prev = p;
    }
    return L;
}
/** a curve that is (within a hair of) a circular arc */
bool circular(const SmCurve* c, SmAxis2Placement& pl, double& rad, double& a0, double& a1) {
    const SmExtent1d iv = c->GetNaturalInterval();
    const SmVector3d p = at(c, iv.GetMin()), q = at(c, 0.5 * (iv.GetMin() + iv.GetMax()));
    const double size = std::max(1.0, len(SmVector3d(p.x - q.x, p.y - q.y, p.z - q.z)));
    return c->IsArc(24, 1e-9 * size, pl, rad, a0, a1) && rad > 0 && std::isfinite(rad);
}
void canonical(const SmCurve* c, val& o) {
    if (c && c->GetType() == SmCircle_TYPE) {
        SmAxis2Placement pl;
        double rad = 0;
        if (((const SmCircle*)c)->GetCanonical(pl, rad) == SM_SUCCESS) {
            o.set("center", v3(pl.GetOrigin()));
            o.set("axis", v3(unit(pl.GetZAxis())));
            o.set("xAxis", v3(unit(pl.GetXAxis())));
            o.set("radius", rad);
        }
    } else if (c && c->GetType() == SmEllipse_TYPE) {
        SmAxis2Placement pl;
        double r1 = 0, r2 = 0;
        if (((const SmEllipse*)c)->GetCanonical(pl, r1, r2) == SM_SUCCESS) {
            o.set("center", v3(pl.GetOrigin()));
            o.set("axis", v3(unit(pl.GetZAxis())));
            o.set("xAxis", v3(unit(pl.GetXAxis())));
            o.set("radius", r1);
            o.set("radius2", r2);
        }
    } else if (c && c->GetType() != SmLine_TYPE) {
        // a B-spline that is exactly a circular arc (sweeps, offsets and booleans make these): say so
        SmAxis2Placement pl;
        double rad = 0, a0 = 0, a1 = 0;
        SmPoint3d lp;
        SmVector3d lv;
        const SmExtent1d iv = c->GetNaturalInterval();
        const SmVector3d e0 = at(c, iv.GetMin()), e1 = at(c, iv.GetMax());
        const double size = std::max(1.0, len(SmVector3d(e1.x - e0.x, e1.y - e0.y, e1.z - e0.z)));
        if (c->IsLine(12, 1e-9 * size, lp, lv)) {
            o.set("kind", std::string("line"));
        } else if (circular(c, pl, rad, a0, a1)) {
            o.set("kind", std::string("circle"));
            o.set("center", v3(pl.GetOrigin()));
            o.set("axis", v3(unit(pl.GetZAxis())));
            o.set("xAxis", v3(unit(pl.GetXAxis())));
            o.set("radius", rad);
        }
    }
}
val sample_run(const EdgeRun& r, const val& fractions, bool tangents) {
    std::vector<double> fr = vecFromJSArray<double>(fractions);
    const std::vector<double> ts = params_by_length(r, fr);
    const double dir = r.t1 >= r.t0 ? 1.0 : -1.0;
    std::vector<double> out;
    out.reserve(ts.size() * (tangents ? 6 : 3));
    for (double t : ts) {
        SmVector3d d;
        const SmVector3d p = at(r.c, t, tangents ? &d : nullptr);
        out.insert(out.end(), {p.x, p.y, p.z});
        if (tangents) { d = unit(SmVector3d(d.x * dir, d.y * dir, d.z * dir)); out.insert(out.end(), {d.x, d.y, d.z}); }
    }
    return typed(out);
}
/** a free curve: kind, ends, length, and its circle when it is one */
val curveInfo(const val& h) {
    WL_BEGIN
    const SmCurve* c = wl::ptr<SmCurve>(h);
    const EdgeRun r = curve_run(c);
    val o = val::object();
    o.set("kind", std::string(curve_kind(c)));
    o.set("start", v3(r.a));
    o.set("end", v3(r.b));
    o.set("t0", r.t0);
    o.set("t1", r.t1);
    o.set("closed", len(SmVector3d(r.a.x - r.b.x, r.a.y - r.b.y, r.a.z - r.b.z)) < 1e-9);
    o.set("length", run_length(r));
    canonical(c, o);
    return o;
    WL_END("curveInfo")
}
val curveSample(const val& h, const val& fractions, bool tangents) {
    WL_BEGIN
    return sample_run(curve_run(wl::ptr<SmCurve>(h)), fractions, tangents);
    WL_END("curveSample")
}
/** a copy of a Brep, and where the given faces / edges / vertices of the original went in it */
val copyMapped(const val& h, const val& topos) {
    WL_BEGIN
    const SmBrep* b = wl::ptr<SmBrep>(h);
    SmCopyBrepMap rev;
    SmBrep* c = new (*SmApiGetOrCreateContext()) SmBrep(*b, nullptr, &rev, TRUE, FALSE);
    val o = val::object();
    o.set("brep", wl::handle(c));
    val m = val::array();
    const unsigned n = wl::present(topos) ? topos["length"].as<unsigned>() : 0;
    for (unsigned i = 0; i < n; ++i) {
        SmTopology* t = wl::ptr<SmTopology>(topos[i]);
        // (one of another Brep isn't in the map, and SMLib reads through the nothing it finds)
        const SmBrep* of = !t ? nullptr : t->IsKindOf(SmEdge_TYPE) ? static_cast<SmEdge*>(t)->GetBrep() : t->IsKindOf(SmFace_TYPE) ? static_cast<SmFace*>(t)->GetBrep() : b;
        if (t && of != b) { delete c; throw std::runtime_error("copyMapped: an edge or face of another shape"); }
        m.set(i, wl::handle(rev.GetAt(t)));
    }
    o.set("map", m);
    return o;
    WL_END("copyMapped")
}
/** a copy of a free curve (the caller's to delete) */
val curveCopy(const val& h) {
    WL_BEGIN
    const SmCurve* c = wl::ptr<SmCurve>(h);
    SmCurve* copy = nullptr;
    wl::check(c->Copy(*SmApiGetOrCreateContext(), copy), "SmCurve::Copy");
    return wl::handle(copy);
    WL_END("curveCopy")
}
/** a free curve's mirror image in the plane through `origin` square to `normal`: a new (B-spline) curve, the caller's */
val curveMirror(const val& h, const val& normal, const val& origin) {
    WL_BEGIN
    const SmBSplineCurve* c = dynamic_cast<const SmBSplineCurve*>(wl::ptr<SmCurve>(h));
    if (!c) throw std::runtime_error("curveMirror: the curve has no B-spline form");
    const SmVector3d n = unit(wl::v3(normal)), o = wl::v3(origin);
    const ULONG count = c->GetNumberControlPoints();
    std::vector<double> cp(4 * count);
    wl::check(c->GetControlPointsExpert(SM_CP_EUCLIDIAN_RATIONAL, 0, count - 1, 4, cp.data()), "SmBSplineCurve::GetControlPointsExpert");
    SmTArray<SmPoint3d> pts;
    SmTArray<double> ws, knots;
    SmTArray<ULONG> mults;
    for (ULONG i = 0; i < count; ++i) {
        const SmVector3d p(cp[4 * i], cp[4 * i + 1], cp[4 * i + 2]);
        const double k = 2 * dot(SmVector3d(p.x - o.x, p.y - o.y, p.z - o.z), n);
        pts.Add(SmVector3d(p.x - n.x * k, p.y - n.y * k, p.z - n.z * k));
        ws.Add(cp[4 * i + 3]);
    }
    wl::check(c->GetKnots(knots, &mults), "SmBSplineCurve::GetKnots");
    SmBSplineCurve* out = nullptr;
    wl::check(SmApiCreateCanonicalCurve(pts, knots, mults, c->IsRational() ? &ws : nullptr, c->GetDegree(), SM_CF_UNSPECIFIED, out), "SmApiCreateCanonicalCurve");
    return wl::handle(out);
    WL_END("curveMirror")
}
/** a copy of a free B-spline curve with its ends moved, by a hair, onto the points given (its first and last control points) */
val curveWithEnds(const val& h, const val& start, const val& end) {
    WL_BEGIN
    const SmBSplineCurve* c = dynamic_cast<const SmBSplineCurve*>(wl::ptr<SmCurve>(h));
    if (!c) throw std::runtime_error("curveWithEnds: the curve has no B-spline form");
    const ULONG count = c->GetNumberControlPoints();
    std::vector<double> cp(4 * count);
    wl::check(c->GetControlPointsExpert(SM_CP_EUCLIDIAN_RATIONAL, 0, count - 1, 4, cp.data()), "SmBSplineCurve::GetControlPointsExpert");
    SmTArray<SmPoint3d> pts;
    SmTArray<double> ws, knots;
    SmTArray<ULONG> mults;
    for (ULONG i = 0; i < count; ++i) { pts.Add(SmVector3d(cp[4 * i], cp[4 * i + 1], cp[4 * i + 2])); ws.Add(cp[4 * i + 3]); }
    wl::check(c->GetKnots(knots, &mults), "SmBSplineCurve::GetKnots");
    const EdgeRun r = curve_run(c);
    if (len(SmVector3d(pts[0] - r.a)) > 1e-7 || len(SmVector3d(pts[count - 1] - r.b)) > 1e-7) throw std::runtime_error("curveWithEnds: the curve doesn't end on its last control points");
    pts[0] = wl::v3(start); pts[count - 1] = wl::v3(end);
    SmBSplineCurve* out = nullptr;
    wl::check(SmApiCreateCanonicalCurve(pts, knots, mults, c->IsRational() ? &ws : nullptr, c->GetDegree(), SM_CF_UNSPECIFIED, out), "SmApiCreateCanonicalCurve");
    return wl::handle(out);
    WL_END("curveWithEnds")
}
/** trim a free curve, in place, to [t0, t1] of its parameter */
val curveTrim(const val& h, double t0, double t1) {
    WL_BEGIN
    SmCurve* c = wl::ptr<SmCurve>(h);
    SmExtent1d iv(std::min(t0, t1), std::max(t0, t1));
    wl::check(c->Trim(iv), "SmCurve::Trim");
    return val::undefined();
    WL_END("curveTrim")
}
/** one Brep holding copies of every face of these Breps, side by side (no intersecting, no stitching: sew it after) */
val combineSheets(const val& breps) {
    WL_BEGIN
    SmBrep* dest = new (*SmApiGetOrCreateContext()) SmBrep();
    const unsigned n = breps["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        SmBrep* b = wl::ptr<SmBrep>(breps[i]);
        SmTArray<SmFace*> fs;
        b->GetFaces(fs);
        const SmStatus s = b->CopyFaces(fs, dest, nullptr, FALSE);
        if (s != SM_SUCCESS) { delete dest; wl::check(s, "SmBrep::CopyFaces"); }
    }
    return wl::handle(dest);
    WL_END("combineSheets")
}
/** a new Brep holding copies of just these faces of a Brep, connected where they share edges (merge: TRUE) or each
 *  on its own (FALSE) */
val keepFaces(const val& h, const val& faces, bool merge) {
    WL_BEGIN
    SmBrep* b = wl::ptr<SmBrep>(h);
    SmTArray<SmFace*> fs;
    wl::fill(faces, fs);
    SmBrep* dest = new (*SmApiGetOrCreateContext()) SmBrep();
    SmStatus s = b->CopyFaces(fs, dest, nullptr, merge ? TRUE : FALSE);
    if (s != SM_SUCCESS && !merge) {
        // (made anew from its curves alone, a face is refused when one of them ends further from its neighbour than a point's
        // own tolerance, as an imported part's can: copied with its corners instead)
        delete dest;
        dest = new (*SmApiGetOrCreateContext()) SmBrep();
        s = b->CopyFaces(fs, dest, nullptr, TRUE);
    }
    if (s != SM_SUCCESS) { delete dest; wl::check(s, "SmBrep::CopyFaces"); }
    return wl::handle(dest);
    WL_END("keepFaces")
}

/**
 * A body without the faces that are next to nothing: a sliver a few millionths of a millimetre wide, left where a side of one
 * body lies a hair off the other's (a cone's rim 0.000001 mm out past a box's side). SMLib makes such faces, exactly right,
 * and then loses its way on them in the next boolean. The faces on either side are sewn together over the gap, `tol` at the
 * most. A new Brep, or null: there are none, or the rest doesn't close without them.
 */
val withoutSlivers(const val& h, double tol) {
    WL_BEGIN
    const SmBrep* b = wl::ptr<SmBrep>(h);
    SmTArray<SmFace*> all, keep;
    b->GetFaces(all);
    for (ULONG i = 0; i < all.GetSize(); ++i) {
        SmTArray<SmEdge*> es;
        all[i]->GetEdges(es);
        bool thin = false;
        if (es.GetSize() > 1 && es.GetSize() <= 8) {
            // (its longest edge's middle lies on another of its edges)
            const SmEdge* longest = nullptr; double L = 0, P = 0;
            bool bare = false;
            for (ULONG k = 0; k < es.GetSize(); ++k) bare = bare || !es[k]->GetCurve();
            if (bare) continue;
            for (ULONG k = 0; k < es.GetSize(); ++k) { const double l = es[k]->GetCurve()->ApproximateLength(es[k]->GetInterval(), 8); P += l; if (l > L) { L = l; longest = es[k]; } }
            SmPoint3d m;
            // (edges of no length at all, every one of them: there's nothing of it, if its area says so too)
            if (longest) longest->GetCurve()->EvaluatePoint(longest->GetInterval().Evaluate(0.5), m); else thin = true;
            for (ULONG k = 0; k < es.GetSize() && !thin; ++k) {
                if (es[k] == longest) continue;
                SmPoint3d q; double t = 0, d = 1e300;
                if (SmApiEdgeClosestPoint(es[k], m, q, t, d) == SM_SUCCESS && d < tol) thin = true;
            }
            double A = 0;
            if (thin && (SmApiFaceComputeArea(all[i], 1e-3, A) != SM_SUCCESS || std::fabs(A) > 0.5 * tol * P)) thin = false;
        }
        if (!thin) keep.Add(all[i]);
    }
    if (keep.GetSize() == all.GetSize() || !keep.GetSize()) return val::null();
    SmBrep* dest = new (*SmApiGetOrCreateContext()) SmBrep();
    SmBoolean solid = FALSE;
    if (const_cast<SmBrep*>(b)->CopyFaces(keep, dest, nullptr, TRUE) != SM_SUCCESS || dest->StitchAndOrient(tol) != SM_SUCCESS ||
        SmApiBrepIsManifoldSolid(dest, solid) != SM_SUCCESS || !solid) { delete dest; return val::null(); }
    wl_SettleRegions(dest);
    return wl::handle(dest);
    WL_END("withoutSlivers")
}

/** Does each of a face's loops come round: every edge starting where the one before it ends? */
static bool outline_closes(const SmFace* f) {
    SmTArray<SmLoop*> loops;
    f->GetLoops(loops);
    for (ULONG i = 0; i < loops.GetSize(); ++i) {
        SmTArray<SmEdgeuse*> eus;
        loops[i]->GetEdgeuses(eus);
        const ULONG n = eus.GetSize();
        // an edgeuse's ends as they lie on the edge's curve, in the loop's direction
        auto end = [](const SmEdgeuse* eu, bool last) {
            const SmExtent1d iv = eu->GetEdge()->GetInterval();
            const bool with = eu->GetOrientation() == SM_OT_SAME;
            return at(eu->GetEdge()->GetCurve(), with == last ? iv.GetMax() : iv.GetMin());
        };
        for (ULONG j = 0; j < n; ++j) {
            const SmVector3d a = end(eus[j], true), b = end(eus[(j + 1) % n], false);
            // (a crossing that turns a sharp corner, close to where a flat side just touches a ring, comes out a few
            // thousandths of a millimetre short of it: that's no lost edge)
            const double tol = 5e-3 + 10 * std::max(eus[j]->GetEdge()->GetTolerance(), eus[(j + 1) % n]->GetEdge()->GetTolerance());
            if (len(SmVector3d(a.x - b.x, a.y - b.y, a.z - b.z)) > tol) return false;
        }
    }
    return true;
}
/** which of a turned surface's two parameters goes round its axis: 0 U, 1 V, -1 neither */
static int round_way(const SmSurface* s, const Plain& k) {
    const SmExtent2d d = s->GetNaturalUVDomain();
    const SmPoint2d m(d.GetMin().x + 0.4321 * (d.GetMax().x - d.GetMin().x), d.GetMin().y + 0.5678 * (d.GetMax().y - d.GetMin().y));
    SmPoint3d p;
    SmVector3d du, dv;
    if (s->Evaluate1stDerivatives(m, TRUE, TRUE, p, du, dv) != SM_SUCCESS) return -1;
    const SmVector3d t = cross(k.z, p - k.o);
    const double l = len(t), a = std::fabs(dot(du, t)), b = std::fabs(dot(dv, t));
    if (!(l > 0) || !(len(du) > 0) || !(len(dv) > 0)) return -1;
    return a > 0.999 * l * len(du) && b < 1e-3 * l * len(dv) ? 0 : b > 0.999 * l * len(dv) && a < 1e-3 * l * len(du) ? 1 : -1;
}
/** where a face lies round its own axis: the way its surface starts there, which way it goes and how far (`closed`: all the way), and the part of
 *  a turn the face takes up, from that start */
struct Sweep { bool ok = false, closed = true; double start = 0, way = 1, from = 0, to = 0; };
static Sweep sweep_of(const SmFace* f, const Plain& k, const SmVector3d& x, const SmVector3d& y) {
    Sweep r;
    const SmSurface* s = f->GetSurface();
    const SmExtent2d d = s->GetNaturalUVDomain();
    const int round = round_way(s, k);
    const bool inU = round == 0;
    if (round < 0) return r;
    r.closed = s->IsClosed(d, inU ? SM_SP_U : SM_SP_V);
    const double lo = inU ? d.GetMin().x : d.GetMin().y, hi = inU ? d.GetMax().x : d.GetMax().y, mid = inU ? 0.5 * (d.GetMin().y + d.GetMax().y) : 0.5 * (d.GetMin().x + d.GetMax().x);
    const auto angle = [&](double w) { SmPoint3d p; wl::check(s->EvaluatePoint(inU ? SmPoint2d(w, mid) : SmPoint2d(mid, w), p), "SmSurface::EvaluatePoint"); const SmVector3d e = p - k.o; return std::atan2(dot(e, y), dot(e, x)); };
    const auto turn = [](double a) { a = std::fmod(a, 2 * SM_PI); return a < 0 ? a + 2 * SM_PI : a; };
    r.start = angle(lo);
    double span = 2 * SM_PI;
    if (r.closed) r.way = turn(angle(lo + 0.25 * (hi - lo)) - r.start) < SM_PI ? 1 : -1;
    else {
        double a = r.start, sum = 0;
        for (int i = 1; i <= 16; ++i) { const double b = angle(lo + (hi - lo) * i / 16.0); sum += std::remainder(b - a, 2 * SM_PI); a = b; }
        r.way = sum < 0 ? -1 : 1;
        span = std::fabs(sum);
    }
    double w0 = hi, w1 = lo;
    SmTArray<SmEdge*> es;
    f->GetEdges(es);
    for (ULONG i = 0; i < es.GetSize(); ++i) {
        SmTArray<SmEdgeuse*> eus;
        es[i]->GetEdgeuses(eus);
        for (ULONG j = 0; j < eus.GetSize(); ++j) {
            if (eus[j]->GetFace() != f || eus[j]->GetOrientation() != SM_OT_SAME) continue;
            SmBSplineCurve* c = nullptr;
            if (eus[j]->GetOrCreateUVTrimCurve(c) != SM_SUCCESS || !c) return r;
            const SmExtent1d iv = es[i]->GetInterval();
            for (int n = 0; n <= 16; ++n) { SmPoint3d q; if (c->EvaluatePoint(iv.Evaluate(n / 16.0), q) != SM_SUCCESS) return r; const double w = inU ? q.x : q.y; w0 = std::min(w0, w); w1 = std::max(w1, w); }
        }
    }
    if (!(w1 > w0)) return r;
    const double eps = 1e-9 * (hi - lo);
    r.from = w0 <= lo + eps ? 0 : turn(r.way * (angle(w0) - r.start));
    r.to = w1 >= hi - eps ? span : turn(r.way * (angle(w1) - r.start));
    r.ok = r.to > r.from;
    return r;
}
/**
 * The whole of the round surface some faces are pieces of: all the way round its axis from the way `x`, and along it (or round its tube)
 * as far as any of theirs goes. The caller's to delete; null when it can't be told.
 */
static SmSurface* whole_round(const Plain& k, const SmVector3d& x, const std::vector<SmFace*>& fs, const std::vector<int>& mine) {
    const SmContext& ctx = *SmApiGetOrCreateContext();
    const SmPoint3d o(k.o.x, k.o.y, k.o.z);
    const SmAxis2Placement frame(o, x, k.z);  // (in the plane through the axis: x out, y up it)
    SmBSplineCurve* c = nullptr;
    if (k.kind == Plain::BALL) {
        if (SmBSplineCurve::CreateCircleSegment(ctx, 3, frame, k.R, -90, 90, SM_CO_QUADRATIC, c) != SM_SUCCESS) return nullptr;
    } else {
        // from where to where, by the ends of each one's own surface: heights, or angles round the tube
        double lo = 1e300, hi = -1e300, ref = 0;
        bool first = true, all = false;
        for (int i : mine) {
            const SmSurface* s = fs[i]->GetSurface();
            const SmExtent2d d = s->GetNaturalUVDomain();
            const int w = round_way(s, k);
            if (w < 0) return nullptr;
            const auto along = [&](double t, double& out) {
                SmPoint3d p;
                const double m = 0.4321, u = d.GetMin().x + (w == 0 ? m : t) * (d.GetMax().x - d.GetMin().x), v = d.GetMin().y + (w == 0 ? t : m) * (d.GetMax().y - d.GetMin().y);
                if (s->EvaluatePoint(SmPoint2d(u, v), p) != SM_SUCCESS) return false;
                const SmVector3d e = p - k.o;
                const double h = dot(e, k.z);
                out = k.kind == Plain::RING ? std::atan2(h, len(e - k.z * h) - k.R) : h;
                return std::isfinite(out);
            };
            double a = 0, b = 0;
            if (!along(0, a)) return nullptr;
            if (k.kind == Plain::RING) {
                if (s->IsClosed(d, w == 0 ? SM_SP_V : SM_SP_U)) { all = true; lo = a; break; }
                if (first) ref = a;
                double from = ref + std::remainder(a - ref, 2 * SM_PI), was = a, sum = 0;
                for (int n = 1; n <= 16; ++n) { if (!along(n / 16.0, b)) return nullptr; sum += std::remainder(b - was, 2 * SM_PI); was = b; }
                lo = std::min(lo, std::min(from, from + sum)); hi = std::max(hi, std::max(from, from + sum));
            } else {
                if (!along(1, b) || std::fabs(a) > 1e4 || std::fabs(b) > 1e4) return nullptr;  // (one without an end)
                lo = std::min(lo, std::min(a, b)); hi = std::max(hi, std::max(a, b));
            }
            first = false;
        }
        if (k.kind == Plain::RING) {
            if (all || hi - lo > 2 * SM_PI - 1e-6) hi = lo + 2 * SM_PI;
            // (its start angle has to lie within a turn either way)
            const double back = std::floor(lo / (2 * SM_PI) + 0.5) * 2 * SM_PI, a = SM_RAD2DEG(lo - back), b = SM_RAD2DEG(hi - back);
            const SmAxis2Placement turned(o + SmVector3d(x.x * k.R, x.y * k.R, x.z * k.R), x * std::cos(SM_DEG2RAD(a)) + k.z * std::sin(SM_DEG2RAD(a)), k.z * std::cos(SM_DEG2RAD(a)) - x * std::sin(SM_DEG2RAD(a)));
            if (SmBSplineCurve::CreateCircleSegment(ctx, 3, turned, k.r, 0, std::min(360.0, b - a), SM_CO_QUADRATIC, c) != SM_SUCCESS) return nullptr;
        } else {
            if (!(hi - lo > 1e-9)) return nullptr;
            const auto at = [&](double h) { const double q = k.kind == Plain::CONE ? std::max(0.0, k.R + h * std::tan(k.half)) : k.R; return SmPoint3d(o.x + k.z.x * h + x.x * q, o.y + k.z.y * h + x.y * q, o.z + k.z.z * h + x.z * q); };
            if (SmBSplineCurve::CreateLineSegment(ctx, 3, at(lo), at(hi), c) != SM_SUCCESS) return nullptr;
        }
    }
    // (the curve is the surface's from here on)
    SmSurfOfRevolution* s = nullptr;
    if (SmSurfOfRevolution::CreateCanonical(ctx, c, o, k.z, s) != SM_SUCCESS) return nullptr;
    return s;
}
/**
 * Some faces' surfaces made the whole of the round one they're all pieces of, starting at `start` and each facing the way it did.
 * How many were (0: it can't be told what it is); -1: it went wrong half-way, and `b` is of no use.
 */
static int made_round(SmBrep* b, const Plain& k, const SmVector3d& start, const std::vector<SmFace*>& fs, const std::vector<int>& mine) {
    SmSurface* s = whole_round(k, start, fs, mine);
    if (!s) return 0;
    struct Free { SmSurface* s; ~Free() { delete s; } } free_it{s};
    for (int i : mine) {
        SmFace* f = fs[i];
        const SmExtent2d d = f->GetSurface()->GetNaturalUVDomain();
        SmPoint3d p, q;
        SmVector3d n0, n1;
        const SmPoint2d m(d.GetMin().x + 0.4321 * (d.GetMax().x - d.GetMin().x), d.GetMin().y + 0.5678 * (d.GetMax().y - d.GetMin().y));
        SmTArray<SmPoint2d> uv;
        double off = 0;
        if (f->GetSurface()->EvaluatePoint(m, p) != SM_SUCCESS || f->GetSurface()->EvaluateNormal(m, TRUE, TRUE, n0) != SM_SUCCESS || SmApiSurfaceClosestPoint(s, p, q, uv, off) != SM_SUCCESS || !uv.GetSize() || off > 1e-5 ||
            s->EvaluateNormal(uv[0], TRUE, TRUE, n1) != SM_SUCCESS) return -1;
        SmSurface* c = nullptr;
        wl::check(s->Copy(*SmApiGetOrCreateContext(), c), "SmSurface::Copy");
        if (dot(n0, n1) < 0) { SmBSplineSurface* t = dynamic_cast<SmBSplineSurface*>(c); if (!t || t->SwapUV() != SM_SUCCESS) { delete c; return -1; } }
        wl::check(b->ReplaceSurface(f, c, FALSE, nullptr, TRUE), "SmBrep::ReplaceSurface");
    }
    return int(mine.size());
}
/** a copy of a Brep with its surfaces recognized as planes, cylinders, cones, spheres and tori where they are such
 *  (sweeps and lofts build B-spline or extrusion surfaces even for round arcs) */
val withAnalytics(const val& h) {
    WL_BEGIN
    const SmBrep* a = wl::ptr<SmBrep>(h);
    // SMLib knows a flat spline surface only where its lines run evenly, and a round one only where it's a rod: not the sides of a loft
    // from a small rectangle to a bigger one, nor from circle to circle. (Where one of those can't be made it's left as it is)
    for (int go = 0; go < 3; ++go) {
        SmBrep* b = new (*SmApiGetOrCreateContext()) SmBrep(*a, nullptr, nullptr, TRUE, TRUE);
        SmTArray<SmFace*> all;
        b->GetFaces(all);
        bool good = true;
        for (ULONG i = 0; i < all.GetSize() && good && go < 2; ++i) {
            const SmSurface* s = all[i]->GetSurface();
            const long t = s->GetType();
            if (t != SmBSplineSurface_TYPE && t != SmSurfOfExtrusion_TYPE && t != SmSurfOfRevolution_TYPE) continue;
            const Plain k = plain_of(s);
            if (k.kind == Plain::FLAT) {
                // facing the way it did
                const SmExtent2d d = s->GetNaturalUVDomain();
                SmVector3d n;
                if (s->EvaluateNormal(SmPoint2d(d.GetMin().x + 0.4321 * (d.GetMax().x - d.GetMin().x), d.GetMin().y + 0.5678 * (d.GetMax().y - d.GetMin().y)), TRUE, TRUE, n) != SM_SUCCESS) continue;
                const SmVector3d z = dot(n, k.z) < 0 ? k.z * -1.0 : k.z, x = perp(z);
                SmPlane* p = nullptr;
                if (SmPlane::CreateCanonical(*SmApiGetOrCreateContext(), SmAxis2Placement(SmPoint3d(k.o.x, k.o.y, k.o.z), x, cross(z, x)), p) != SM_SUCCESS || !p) continue;
                good = b->ReplaceSurface(all[i], p, FALSE, nullptr, TRUE) == SM_SUCCESS;
            } else if (go == 0 && k.kind == Plain::CONE && t == SmBSplineSurface_TYPE) {
                // (starting where it does; one that goes only part of the way round, across from it)
                const SmVector3d x = perp(k.z), y = cross(k.z, x);
                const Sweep w = sweep_of(all[i], k, x, y);
                if (!w.ok) continue;
                const double at = w.start + (w.closed ? 0 : w.way * (0.5 * (w.from + w.to) + SM_PI));
                good = made_round(b, k, x * std::cos(at) + y * std::sin(at), {all[i]}, {0}) >= 0;
            }
        }
        if (good) return wl::handle(b);
        delete b;
    }
    throw std::runtime_error("withAnalytics: it can't be copied");
    WL_END("withAnalytics")
}
/** does an edge run along the line where a face's closed surface starts (and ends)? `way`: only going round that way (0 U, 1 V) */
static bool starts_at(const SmEdge* e, const SmFace* f, int way = -1) {
    const SmSurface* s = f->GetSurface();
    const SmExtent2d d = s->GetNaturalUVDomain();
    if (s->GetType() == SmPlane_TYPE) return false;
    const bool closed[2] = {way != 1 && s->IsClosed(d, SM_SP_U), way != 0 && s->IsClosed(d, SM_SP_V)};
    if (!closed[0] && !closed[1]) return false;
    SmTArray<SmEdgeuse*> eus;
    e->GetEdgeuses(eus);
    for (ULONG j = 0; j < eus.GetSize(); ++j) {
        if (eus[j]->GetFace() != f || eus[j]->GetOrientation() != SM_OT_SAME) continue;
        SmBSplineCurve* c = nullptr;
        if (eus[j]->GetOrCreateUVTrimCurve(c) != SM_SUCCESS || !c) return false;
        for (int k = 0; k < 2; ++k) {
            if (!closed[k]) continue;
            const double lo = k ? d.GetMin().y : d.GetMin().x, hi = k ? d.GetMax().y : d.GetMax().x, eps = 1e-6 * (hi - lo);
            bool on = true;
            for (double t : {0.2, 0.5, 0.8}) { SmPoint3d q; if (c->EvaluatePoint(e->GetInterval().Evaluate(t), q) != SM_SUCCESS) return false; const double w = k ? q.y : q.x; if (std::min(std::fabs(w - lo), std::fabs(w - hi)) > eps) { on = false; break; } }
            if (on) return true;
        }
    }
    return false;
}
/**
 * Is there nothing to see at an edge: a line across one smooth surface, there only because the surface starts at it? Two faces of
 * a loft or a sweep that's closed all round, cut so that neither goes round any more, meet along one.
 */
bool startLine(const val& h) {
    WL_BEGIN
    const SmEdge* e = wl::ptr<SmEdge>(h);
    SmTArray<SmFace*> fs;
    e->GetFaces(fs);
    if (fs.GetSize() != 2 || fs[0] == fs[1] || !e->GetCurve() || !starts_at(e, fs[0]) || !starts_at(e, fs[1])) return false;
    // (the way out is the same on both sides, all along)
    for (double t : {0.1, 0.35, 0.6, 0.9}) {
        SmVector3d n[2];
        for (int k = 0; k < 2; ++k) {
            SmTArray<SmEdgeuse*> eus;
            e->GetEdgeuses(eus);
            SmBSplineCurve* c = nullptr;
            for (ULONG j = 0; j < eus.GetSize() && !c; ++j) if (eus[j]->GetFace() == fs[k]) if (eus[j]->GetOrCreateUVTrimCurve(c) != SM_SUCCESS) return false;
            SmPoint3d q;
            if (!c || c->EvaluatePoint(e->GetInterval().Evaluate(t), q) != SM_SUCCESS || fs[k]->GetSurface()->EvaluateNormal(SmPoint2d(q.x, q.y), TRUE, TRUE, n[k]) != SM_SUCCESS || !(len(n[k]) > 0)) return false;
        }
        if (std::fabs(dot(unit(n[0]), unit(n[1]))) < 1 - 1e-7) return false;
    }
    return true;
    WL_END("startLine")
}
/**
 * A body without the lines where a round side is cut in two only because its surface happens to start there: the side of a
 * cylinder that stands half out of a plate, say, with its own start on the half that shows; or the round along a rim with a notch in it.
 * Nothing is there to see, but a round put on beside it stops at that line. The surface is turned about its axis until it starts where
 * neither piece is, and the two are made one, as they are wherever two pieces of one surface meet. A side that goes all the way round has
 * to start somewhere, and is left alone. A new Brep, or null: there's nothing to do.
 */
val seamsAway(const val& h) {
    WL_BEGIN
    const SmBrep* a = wl::ptr<SmBrep>(h);
    // two different faces that are pieces of one round surface, with a line between them
    struct Pair { int f, g; };
    const auto pairs = [](const SmBrep* b, std::vector<SmFace*>& fs, std::vector<Plain>& kinds) {
        std::vector<Pair> out;
        std::unordered_map<const SmFace*, int> at;
        std::unordered_map<const SmFace*, Plain> known;
        const auto kind_of = [&](const SmFace* f) -> const Plain& { auto it = known.find(f); if (it == known.end()) it = known.emplace(f, plain_of(f->GetSurface())).first; return it->second; };
        SmTArray<SmEdge*> es;
        b->GetEdges(es);
        for (ULONG i = 0; i < es.GetSize(); ++i) {
            SmTArray<SmEdgeuse*> eus;
            es[i]->GetEdgeuses(eus);
            if (eus.GetSize() != 4 || !eus[0]->IsLoopEdgeuse()) continue;
            SmFace* p[2] = {eus[0]->GetFace(), nullptr};
            for (ULONG j = 1; j < 4; ++j) if (eus[j]->GetFace() != p[0]) p[1] = eus[j]->GetFace();
            if (!p[0] || !p[1] || !es[i]->GetCurve() || p[0]->GetSurface()->GetType() == SmPlane_TYPE || p[1]->GetSurface()->GetType() == SmPlane_TYPE) continue;
            // (they run on into one another there)
            SmVector3d n0(0, 0, 0), n1(0, 0, 0);
            for (int k = 0; k < 2; ++k) {
                SmBSplineCurve* c = nullptr;
                for (ULONG j = 0; j < 4 && !c; ++j) if (eus[j]->GetFace() == p[k] && eus[j]->GetOrCreateUVTrimCurve(c) != SM_SUCCESS) break;
                SmPoint3d q;
                if (c && c->EvaluatePoint(es[i]->GetInterval().Evaluate(0.4), q) == SM_SUCCESS) (void)p[k]->GetSurface()->EvaluateNormal(SmPoint2d(q.x, q.y), TRUE, TRUE, k ? n1 : n0);
            }
            if (!(std::fabs(dot(n0, n1)) > (1 - 1e-9) * len(n0) * len(n1)) || !(len(n0) > 0) || !(len(n1) > 0)) continue;
            const Plain &A = kind_of(p[0]), &B = kind_of(p[1]);
            if (A.kind != B.kind || (A.kind != Plain::CYLINDER && A.kind != Plain::CONE && A.kind != Plain::RING && A.kind != Plain::BALL)) continue;
            const double size = 1 + A.R + B.R, eps = 1e-6 * size;
            if (len(cross(A.z, B.z)) * size > eps || len(cross(B.o - A.o, A.z)) > eps) continue;
            if (A.kind == Plain::CONE ? std::fabs(std::fabs(A.half) - std::fabs(B.half)) * size > eps : std::fabs(A.R - B.R) > eps) continue;
            if ((A.kind == Plain::RING || A.kind == Plain::BALL) && (std::fabs(A.r - B.r) > eps || len(B.o - A.o) > eps)) continue;
            // (a line along it, not one round it: that goes by itself where the two are one surface)
            const int w0 = round_way(p[0]->GetSurface(), A), w1 = round_way(p[1]->GetSurface(), B);
            if (w0 < 0 || w1 < 0) continue;
            const bool whole = p[0]->GetSurface()->IsClosed(p[0]->GetSurface()->GetNaturalUVDomain(), w0 ? SM_SP_V : SM_SP_U) && p[1]->GetSurface()->IsClosed(p[1]->GetSurface()->GetNaturalUVDomain(), w1 ? SM_SP_V : SM_SP_U);
            if (whole && (!starts_at(es[i], p[0], w0) || !starts_at(es[i], p[1], w1))) continue;
            int n[2];
            for (int k = 0; k < 2; ++k) { auto it = at.find(p[k]); if (it == at.end()) { it = at.emplace(p[k], int(fs.size())).first; fs.push_back(p[k]); kinds.push_back(k ? B : A); } n[k] = it->second; }
            out.push_back({n[0], n[1]});
        }
        return out;
    };
    std::vector<SmFace*> fs; std::vector<Plain> kinds;
    if (pairs(a, fs, kinds).empty()) return val::null();

    SmBrep* b = new (*SmApiGetOrCreateContext()) SmBrep(*a);
    struct Free { SmBrep* b; ~Free() { delete b; } } fr{b};
    fs.clear(); kinds.clear();
    const std::vector<Pair> ps = pairs(b, fs, kinds);
    std::vector<int> up(fs.size());
    for (size_t i = 0; i < up.size(); ++i) up[i] = int(i);
    const auto top = [&](int i) { while (up[i] != i) i = up[i] = up[up[i]]; return i; };
    for (const Pair& p : ps) up[top(p.f)] = top(p.g);
    int done = 0;
    for (size_t g = 0; g < fs.size(); ++g) {
        if (top(int(g)) != int(g)) continue;
        std::vector<int> mine;
        for (size_t i = 0; i < fs.size(); ++i) if (top(int(i)) == int(g)) mine.push_back(int(i));
        if (mine.size() < 2) continue;
        const Plain& k = kinds[mine[0]];
        const SmVector3d x = perp(k.z), y = cross(k.z, x);
        // what of a turn they take up between them
        std::vector<Sweep> sw; std::vector<std::pair<double, double>> parts;
        bool ok = true;
        for (int i : mine) {
            const Sweep s = sweep_of(fs[i], k, x, y);
            if (!s.ok) { ok = false; break; }
            sw.push_back(s);
            double from = std::fmod(s.way > 0 ? s.start + s.from : s.start - s.to, 2 * SM_PI);
            if (from < 0) from += 2 * SM_PI;
            parts.push_back({from, from + (s.to - s.from)});
        }
        if (!ok) continue;
        std::sort(parts.begin(), parts.end());
        double far = parts[0].second, gap = 0, middle = 0;
        for (const auto& p : parts) { if (p.first - far > gap) { gap = p.first - far; middle = 0.5 * (p.first + far); } far = std::max(far, p.second); }
        if (parts[0].first + 2 * SM_PI - far > gap) { gap = parts[0].first + 2 * SM_PI - far; middle = far + 0.5 * gap; }
        bool whole = true;
        for (const Sweep& s : sw) whole = whole && s.closed;
        if (gap < 0.02) {
            // (all the way round: it has to start somewhere, and one of the lines it has will do that none of the pieces lies across)
            bool found = false;
            for (const auto& p : parts) {
                bool clear = true;
                for (const auto& q : parts) { double t = std::fmod(p.first - q.first, 2 * SM_PI); if (t < 0) t += 2 * SM_PI; clear = clear && (t < 1e-6 || t > 2 * SM_PI - 1e-6 || t > q.second - q.first - 1e-6); }
                if (clear) { found = true; middle = p.first; break; }
            }
            if (!found || whole) continue;
        }
        if (!whole) {
            const int r = made_round(b, k, x * std::cos(middle) + y * std::sin(middle), fs, mine);
            if (r < 0) return val::null();
            done += r;
            continue;
        }
        for (size_t n = 0; n < mine.size(); ++n) {
            SmFace* f = fs[mine[n]];
            const double t = middle - sw[n].start;
            const SmPoint3d o(k.o.x, k.o.y, k.o.z);
            const SmVector3d tx = x * std::cos(t) + y * std::sin(t), ty = y * std::cos(t) - x * std::sin(t);
            SmSurface* s = nullptr;
            wl::check(f->GetSurface()->Copy(*SmApiGetOrCreateContext(), s), "SmSurface::Copy");
            const SmAxis2Placement turn(o, x, y, o, tx, ty);
            wl::check(s->Transform(turn, nullptr), "SmSurface::Transform");
            wl::check(b->ReplaceSurface(f, s, FALSE, nullptr, TRUE), "SmBrep::ReplaceSurface");
        }
        done += int(mine.size());
    }
    if (!done) return val::null();
    SmTArray<SmFace*> was, now;
    b->GetFaces(was);
    const ULONG had = was.GetSize();
    // (where those lines end)
    std::vector<SmPoint3d> ends;
    {
        std::unordered_set<const SmFace*> turned(fs.begin(), fs.end());
        SmTArray<SmEdge*> es;
        b->GetEdges(es);
        for (ULONG i = 0; i < es.GetSize(); ++i) {
            SmTArray<SmFace*> two;
            es[i]->GetFaces(two);
            if (two.GetSize() != 2 || !turned.count(two[0]) || !turned.count(two[1])) continue;
            SmVertex *v0 = nullptr, *v1 = nullptr;
            es[i]->GetVertices(v0, v1);
            if (v0) ends.push_back(v0->GetPoint());
            if (v1) ends.push_back(v1->GetPoint());
        }
    }
    if (b->RemoveTopologicalEdgesAndVertices(nullptr, nullptr) != SM_SUCCESS) return val::null();
    b->GetFaces(now);
    if (now.GetSize() >= had) return val::null();
    // an edge the line ran into was cut in two there as well: the two run on into one another, and are one edge again
    {
        SmTemporaryChangeValue<SmBoolean> editing(b->m_bEditingEnabled, TRUE);
        for (const SmPoint3d& p : ends) {
            SmTArray<SmVertex*> vs;
            b->GetVertices(vs);
            for (ULONG i = 0; i < vs.GetSize(); ++i) {
                if (len(vs[i]->GetPoint() - p) > 1e-7) continue;
                SmTArray<SmEdge*> two;
                vs[i]->GetEdges(two);
                SmTArray<SmFace*> f0, f1;
                if (two.GetSize() != 2 || two[0] == two[1] || !two[0]->IsManifold() || !two[1]->IsManifold()) break;
                two[0]->GetFaces(f0); two[1]->GetFaces(f1);
                if (f0.GetSize() != 2 || f1.GetSize() != 2 || !((f0[0] == f1[0] && f0[1] == f1[1]) || (f0[0] == f1[1] && f0[1] == f1[0]))) break;
                SmVector3d t[2];
                bool ok = true;
                for (int k = 0; k < 2; ++k) { const bool first = two[k]->GetStartVertex() == vs[i]; ok = ok && two[k]->GetEndTangent(first ? TRUE : FALSE, t[k]) == SM_SUCCESS && len(t[k]) > 0; if (ok) t[k] = unit(t[k]) * (first ? 1 : -1); }
                if (ok && dot(t[0], t[1]) < -1 + 1e-6) b->DeleteTopologicalVertex(vs[i]);
                break;
            }
        }
    }
    // as big as it was, all of it, and every outline still closes
    SmBoolean s0 = FALSE, s1 = FALSE;
    SmApiBrepIsManifoldSolid(a, s0);
    SmApiBrepIsManifoldSolid(b, s1);
    if (s0 && !s1) return val::null();
    double A0 = 0, A1 = 0;
    for (ULONG i = 0; i < now.GetSize(); ++i) if (!outline_closes(now[i])) return val::null();
    if (SmApiBrepComputeArea(const_cast<SmBrep*>(a), 1e-5, A0) != SM_SUCCESS || SmApiBrepComputeArea(b, 1e-5, A1) != SM_SUCCESS || std::fabs(A1 - A0) > 1e-5 * std::fabs(A0) + 1e-6) return val::null();
    fr.b = nullptr;
    return wl::handle(b);
    WL_END("seamsAway")
}

/**
 * What keeps a Brep from being a clean solid, by its edges: { open: edges with a face on one side only (a gap in the
 * surface), wire: edges with no face, touching: edges more than two faces meet on (closed, but only joined along a
 * line there: a round hole just touching the outside of a wall), broken: faces whose outline doesn't join up (an edge
 * lost: a fillet can hand back a "manifold solid" with a face's third side missing) }.
 */
val brepFaults(const val& h) {
    WL_BEGIN
    SmTArray<SmEdge*> es;
    wl::ptr<SmBrep>(h)->GetEdges(es);
    val open = val::array(), wire = val::array(), touching = val::array();
    for (ULONG i = 0; i < es.GetSize(); ++i) {
        if (es[i]->IsManifold()) continue;
        (es[i]->IsWire() ? wire : es[i]->IsLamina() ? open : touching).call<void>("push", wl::handle(es[i]));
    }
    val broken = val::array();
    SmTArray<SmFace*> fs;
    wl::ptr<SmBrep>(h)->GetFaces(fs);
    for (ULONG i = 0; i < fs.GetSize(); ++i) if (!outline_closes(fs[i])) broken.call<void>("push", wl::handle(fs[i]));
    // (a wall inside: material on both sides of a face, where two bodies joined side to side kept what's between them; or, in
    // a body that's solid elsewhere, on neither, half of it taken for empty)
    const SmRegion* inf = wl::ptr<SmBrep>(h)->GetInfiniteRegion();
    const auto solid = [&](const SmFaceuse* u) { const SmRegion* g = u && u->GetShell() ? u->GetShell()->GetRegion() : nullptr; return g && g != inf && g->IsVoid() != TRUE; };
    val inside = val::array();
    std::vector<char> sides(fs.GetSize(), 1);
    bool any = false;
    for (ULONG i = 0; i < fs.GetSize(); ++i) { const SmFaceuse* u = fs[i]->GetUpwardFaceuse(); if (u) sides[i] = char(solid(u)) + char(solid(u->GetMate())); any |= u && sides[i] > 0; }
    for (ULONG i = 0; i < fs.GetSize(); ++i) if (sides[i] == 2 || (any && sides[i] == 0)) inside.call<void>("push", wl::handle(fs[i]));
    val r = val::object();
    r.set("inside", inside);
    r.set("open", open);
    r.set("wire", wire);
    r.set("touching", touching);
    r.set("broken", broken);
    return r;
    WL_END("brepFaults")
}
/** everything about an edge's curve the modeller asks: kind, ends, and the circle / line it lies on */
val edgeInfo(const val& h) {
    WL_BEGIN
    const SmEdge* e = wl::ptr<SmEdge>(h);
    const EdgeRun r = edge_run(e);
    SmVertex *vs = nullptr, *ve = nullptr;
    e->GetVertices(vs, ve);
    val o = val::object();
    o.set("kind", std::string(curve_kind(r.c)));
    o.set("start", v3(r.a));
    o.set("end", v3(r.b));
    o.set("t0", r.t0);
    o.set("t1", r.t1);
    o.set("closed", vs == ve);
    canonical(r.c, o);
    return o;
    WL_END("edgeInfo")
}
/** points (and unit tangents, if asked) at fractions of an edge's length: one Float64Array, xyz (+ txyz) each */
val edgeSample(const val& h, const val& fractions, bool tangents) {
    WL_BEGIN
    return sample_run(edge_run(wl::ptr<SmEdge>(h)), fractions, tangents);
    WL_END("edgeSample")
}
/** the angle through the material between an edge's two faces, in radians, at fractions of the way along it: a box's edge
 *  π/2, an inside corner 3π/2, faces that run on smoothly π, a seam π; empty for an edge without two sides */
val edgeAngles(const val& h, const val& fractions) {
    WL_BEGIN
    const SmEdge* e = wl::ptr<SmEdge>(h);
    val out = val::array();
    SmTArray<SmEdgeuse*> eus;
    e->GetEdgeuses(eus);
    // the two sides seen from outside the material: each face's edgeuse on the faceuse whose region holds none
    std::vector<const SmEdgeuse*> sides;
    for (ULONG i = 0; i < eus.GetSize(); ++i) {
        const SmFace* f = eus[i]->GetFace();
        const SmFaceuse* u = f ? eus[i]->GetFaceuse() : nullptr;
        if (!u) continue;
        const bool up = u == f->GetUpwardFaceuse();
        if (up == (face_sense(f) > 0)) sides.push_back(eus[i]);
    }
    if (sides.size() != 2) return out;
    const EdgeRun r = edge_run(e);
    const unsigned n = fractions["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const double t = r.t0 + fractions[i].as<double>() * (r.t1 - r.t0);
        SmPoint3d p;
        SmVector3d b1, b2, n1, n2;
        if (sides[0]->EvaluateBinormal(t, FALSE, p, b1, nullptr, &n1) != SM_SUCCESS || sides[1]->EvaluateBinormal(t, FALSE, p, b2, nullptr, &n2) != SM_SUCCESS) return val::array();
        const double c = std::max(-1.0, std::min(1.0, dot(unit(b1), unit(b2)))), a = std::acos(c);
        // the second face goes down from the first one's outside: an outside edge, less than half a turn of material
        out.set(i, dot(n1, b2) + dot(n2, b1) <= 0 ? a : 2 * M_PI - a);
    }
    return out;
    WL_END("edgeAngles")
}
/** a free curve (a copy, the caller's to delete) along an edge, start to end */
val edgeCurve(const val& h) {
    WL_BEGIN
    const SmEdge* e = wl::ptr<SmEdge>(h);
    const SmCurve* c = e->GetCurve();
    SmCurve* copy = nullptr;
    wl::check(c->Copy(*c->GetContext(), copy), "SmCurve::Copy");
    SmExtent1d iv = e->GetInterval();
    const SmExtent1d nat = copy->GetNaturalInterval();
    if (iv.GetMin() > nat.GetMin() + 1e-12 || iv.GetMax() < nat.GetMax() - 1e-12) {
        if (copy->Trim(iv) != SM_SUCCESS) { delete copy; throw std::runtime_error("edgeCurve: trimming the curve failed"); }
    }
    const EdgeRun r = edge_run(e);
    if (r.t1 < r.t0) {
        // run it start to end, as the edge does
        SmExtent1d now;
        if (copy->ReverseParameterization(copy->GetNaturalInterval(), now) != SM_SUCCESS) {
            delete copy;
            throw std::runtime_error("edgeCurve: reversing the curve failed");
        }
    }
    return wl::handle(copy);
    WL_END("edgeCurve")
}
/** the analytic surface under a face, its parameter box, and whether its normal points out of the material */
val faceInfo(const val& h) {
    WL_BEGIN
    const SmFace* f = wl::ptr<SmFace>(h);
    const SmSurface* s = f->GetSurface();
    val o = val::object();
    o.set("kind", std::string(surface_kind(s)));
    o.set("sense", face_sense(f));
    const SmExtent2d uv = f->GetUVDomain();
    val box = val::array();
    box.set(0, uv.GetMin().x); box.set(1, uv.GetMax().x); box.set(2, uv.GetMin().y); box.set(3, uv.GetMax().y);
    o.set("uv", box);
    SmAxis2Placement pl;
    double a = 0, b = 0;
    auto frame = [&](const SmAxis2Placement& p) {
        o.set("origin", v3(p.GetOrigin()));
        o.set("axis", v3(unit(p.GetZAxis())));
        o.set("xAxis", v3(unit(p.GetXAxis())));
    };
    switch (s->GetType()) {
        case SmPlane_TYPE:
            if (((const SmPlane*)s)->GetCanonical(pl) == SM_SUCCESS) frame(pl);
            break;
        case SmCylinder_TYPE:
            if (((const SmCylinder*)s)->GetCanonical(pl, a) == SM_SUCCESS) { frame(pl); o.set("radius", a); }
            break;
        case SmCone_TYPE:
            if (((const SmCone*)s)->GetCanonical(pl, a, b) == SM_SUCCESS) { frame(pl); o.set("radius", a); o.set("semiAngleDeg", b); }
            break;
        case SmSphere_TYPE:
            if (((const SmSphere*)s)->GetCanonical(pl, a) == SM_SUCCESS) { frame(pl); o.set("radius", a); }
            break;
        case SmTorus_TYPE:
            if (((const SmTorus*)s)->GetCanonical(pl, a, b) == SM_SUCCESS) { frame(pl); o.set("radius", a); o.set("minorRadius", b); }
            break;
        case SmSurfOfRevolution_TYPE: {
            // a revolve's side is a surface of revolution to SMLib, whatever was turned: a cylinder, cone, ball or ring says so
            const Plain p = plain_of(s);
            const char* k = p.kind == Plain::CYLINDER ? "cylinder" : p.kind == Plain::CONE ? "cone" : p.kind == Plain::BALL ? "sphere" : p.kind == Plain::RING ? "torus" : nullptr;
            if (!k) break;
            o.set("kind", std::string(k));
            o.set("origin", v3(p.o)); o.set("axis", v3(p.z)); o.set("xAxis", v3(p.x)); o.set("radius", p.R);
            if (p.kind == Plain::CONE) o.set("semiAngleDeg", p.half * 180 / M_PI);
            if (p.kind == Plain::RING) o.set("minorRadius", p.r);
            break;
        }
        case SmSurfOfExtrusion_TYPE: {
            // an extruded circular arc is a cylinder: find the arc among the face's edges, square to the extrusion
            const SmVector3d v = unit(((const SmSurfOfExtrusion*)s)->GetExtrusionVector());
            SmTArray<SmEdge*> es;
            f->GetEdges(es);
            for (ULONG i = 0; i < es.GetSize(); ++i) {
                double r = 0, a0 = 0, a1 = 0;
                SmAxis2Placement ap;
                if (!es[i]->GetCurve() || !circular(es[i]->GetCurve(), ap, r, a0, a1)) continue;
                const SmVector3d z = unit(ap.GetZAxis());
                if (std::fabs(std::fabs(dot(z, v)) - 1) > 1e-9) continue;
                // check: a point inside the face lies at that radius from the axis
                SmVector3d q;
                if (SmApiFaceInternalPoint(f, q) != SM_SUCCESS) break;
                const SmVector3d o0 = ap.GetOrigin(), d(q.x - o0.x, q.y - o0.y, q.z - o0.z);
                const double k = dot(d, v);
                if (std::fabs(len(SmVector3d(d.x - v.x * k, d.y - v.y * k, d.z - v.z * k)) - r) > 1e-7 * std::max(1.0, r)) break;
                o.set("kind", std::string("cylinder"));
                o.set("origin", v3(o0));
                o.set("axis", v3(v));
                o.set("xAxis", v3(unit(ap.GetXAxis())));
                o.set("radius", r);
                break;
            }
            break;
        }
        default: break;
    }
    return o;
    WL_END("faceInfo")
}
/** the outward normal at the face point nearest `p` (or at a point inside the face); { normal, point } */
val faceNormal(const val& h, const val& p) {
    WL_BEGIN
    const SmFace* f = wl::ptr<SmFace>(h);
    SmVector3d q;
    if (wl::present(p)) q = wl::v3(p);
    else q = face_point(f);
    SmVector3d where;
    const SmVector3d n = face_normal_near(f, q, &where);
    val o = val::object();
    o.set("normal", v3(n));
    o.set("point", v3(where));
    return o;
    WL_END("faceNormal")
}
/** a point on the face's surface at (u, v) as fractions of the face's parameter box */
val facePoint(const val& h, double u, double v) {
    WL_BEGIN
    const SmFace* f = wl::ptr<SmFace>(h);
    const SmExtent2d uv = f->GetUVDomain();
    const SmPoint2d q(uv.GetMin().x + (uv.GetMax().x - uv.GetMin().x) * u, uv.GetMin().y + (uv.GetMax().y - uv.GetMin().y) * v);
    SmVector3d p;
    wl::check(SmApiEvaluateSurfacePoint(f->GetSurface(), q, p), "SmApiEvaluateSurfacePoint");
    return v3(p);
    WL_END("facePoint")
}

// ---- meshes
val mesh_js(MeshOut& o, const SmTArray<SmTessellationFailure>& fails, bool manifold) {
    val r = val::object();
    r.set("vertices", typed(o.V));
    r.set("normals", typed(o.N));
    r.set("triangles", typed(o.T));
    r.set("groups", typed(o.G));
    r.set("wrong", typed(o.wrong));
    r.set("failures", wl::js(fails));
    r.set("outputManifold", manifold);
    return r;
}
/**
 * Triangles for a whole Brep, grouped by face in the Brep's face order: { vertices, normals (Float32Array xyz),
 * triangles (Uint32Array), groups (Uint32Array: start, count per face, in triangle-index units), wrong (Uint32Array: faces
 * whose triangles fold or cut across and couldn't be made afresh), failures }. Each
 * face has its own vertices (normals differ across an edge); normals point out of the material. Faces the tessellator
 * folded, or gave nothing for, are made afresh (append_remeshed).
 */
val mesh(const val& h, const val& params) {
    WL_BEGIN
    SmBrep* b = wl::ptr<SmBrep>(h);
    SmTessellationParams p;
    if (wl::present(params)) wl::from(params, p);
    SmPolyBrep* pb = nullptr;
    SmTArray<SmTessellationFailure> fails;
    SmTessellationReport rep;
    wl::check(SmApiTessellate(b, pb, p, TRUE, &fails, &rep), "SmApiTessellate");
    struct Own { SmPolyBrep* p; ~Own() { delete p; } } own{pb};

    SmTArray<SmFace*> faces;
    b->GetFaces(faces);
    const auto by = polyfaces_by_face(pb, faces);
    Repairs fix;
    { std::vector<const SmFace*> fs; for (unsigned i = 0; i < faces.GetSize(); ++i) fs.push_back(faces[i]); fix.look(by, fs, p); }
    MeshOut o;
    o.V.reserve(by.size() * 64);
    for (unsigned fi = 0; fi < faces.GetSize(); ++fi) {
        const uint32_t start = o.T.size();
        append_face(o, by[fi], faces[fi], fi, fix);
        o.G.push_back(start);
        o.G.push_back(o.T.size() - start);
    }
    return mesh_js(o, fails, rep.outputManifold);
    WL_END("mesh")
}
// ---- drawing: faces sampled on a grid
/**
 * A face whose one loop runs along the sides of its parameter box to within `tol` (in space), though its trims
 * aren't exactly lines of constant u or v — a thread cut to a nut's height, whose trims came from intersecting the
 * flank with the nut's top and bottom (the planes the thread's ends lie in). Each edge is sampled, each sample's
 * place on the surface found, moved onto the nearest side of the box, and must stay within `tol`; `box` is set to
 * the face's parameter box.
 */
bool sides_of_box(const SmFace* f, SmExtent2d& box, double tol) {
    SmTArray<SmLoop*> loops;
    f->GetLoops(loops);
    if (loops.GetSize() != 1) return false;
    SmTArray<SmEdge*> es;
    loops[0]->GetEdges(es);
    if (es.GetSize() < 2 || es.GetSize() > 4) return false;
    box = f->GetUVDomain();
    const SmSurface* s = f->GetSurface();
    const SmPoint2d lo = box.GetMin(), hi = box.GetMax();
    for (ULONG i = 0; i < es.GetSize(); ++i) {
        const EdgeRun r = edge_run(es[i]);
        int side = -1;  // 0: u at either end (a seam may come back as either), 1: v low, 2: v high
        for (int k = 1; k < 8; ++k) {  // (its ends sit on corners, on two sides at once)
            const SmVector3d p = at(r.c, r.t0 + (r.t1 - r.t0) * k / 8);
            SmPoint3d q;
            SmTArray<SmPoint2d> uvs;
            double d = 0;
            if (SmApiSurfaceClosestPoint(s, p, q, uvs, d) != SM_SUCCESS || !uvs.GetSize() || d > tol) return false;
            const SmPoint2d uv = uvs[0];
            // the nearest side of the box, and the point moved onto it
            const double du = std::min(std::fabs(uv.x - lo.x), std::fabs(uv.x - hi.x)) / (hi.x - lo.x);
            const double dl = std::fabs(uv.y - lo.y) / (hi.y - lo.y), dh = std::fabs(uv.y - hi.y) / (hi.y - lo.y);
            const int near = du <= std::min(dl, dh) ? 0 : dl <= dh ? 1 : 2;
            if (side < 0) side = near;
            else if (near != side) return false;
            const SmPoint2d m = near == 0 ? SmPoint2d(std::fabs(uv.x - lo.x) < std::fabs(uv.x - hi.x) ? lo.x : hi.x, uv.y)
                                          : SmPoint2d(uv.x, near == 1 ? lo.y : hi.y);
            SmVector3d on;
            if (SmApiEvaluateSurfacePoint(s, m, on) != SM_SUCCESS || len(on - p) > tol) return false;
        }
    }
    return true;
}
/**
 * The face as a grid of samples, appended to `o` — if it's worth it: a B-spline face that is all of a rectangle of
 * its surface's parameters (one loop of four trims along constant u or v: a thread's flank, a twisted extrusion's
 * side, a loft) and either big (as many control points as a thread's flank) or with parameter lines meeting at
 * under 15° somewhere (a twist: SMLib's tessellator, which triangulates in the parameter plane, folds a third of a
 * thread's triangles, as both directions run round the axis 2° apart). Points and normals (outward, from the
 * surface's derivatives) at the grid's corners; each cell split along its shorter diagonal. False: not gridded.
 */
/** a face sampled on a grid: how many cells each way, and which way round its normal runs */
struct GridInfo { ULONG nu = 0, nv = 0; double sense = 1, tol = 0; };
bool append_grid(MeshOut& o, const SmFace* f, double tol, double ang, double maxPoints, GridInfo* info = nullptr) {
    const SmBSplineSurface* bs = dynamic_cast<const SmBSplineSurface*>(f->GetSurface());
    if (!bs) return false;
    // worth it? (cheap tests first: most B-spline faces — a fillet, a gear's tooth — mesh fine)
    {
        const SmExtent2d d = f->GetUVDomain();
        const SmPoint2d a = d.GetMin(), z = d.GetMax();
        if (!(z.x > a.x) || !(z.y > a.y)) return false;
        const ULONG poles = (knot_spans(bs, SM_SP_U, a.x, z.x) + bs->GetDegree(SM_SP_U)) * (knot_spans(bs, SM_SP_V, a.y, z.y) + bs->GetDegree(SM_SP_V));
        bool sheared = false;
        for (int i = 0; i < 5 && !sheared && poles < 3000; ++i)
            for (int j = 0; j < 5 && !sheared; ++j) {
                SmPoint3d p;
                SmVector3d du, dv;
                if (bs->Evaluate1stDerivatives(SmPoint2d(a.x + (z.x - a.x) * (i + 0.5) / 5, a.y + (z.y - a.y) * (j + 0.5) / 5), TRUE, TRUE, p, du, dv) != SM_SUCCESS) continue;
                const double lu = len(du), lv = len(dv);
                sheared = lu > 0 && lv > 0 && len(cross(du, dv)) < 0.25 * lu * lv;
            }
        if (poles < 3000 && !sheared) return false;
    }
    SmExtent2d box;
    SmBoolean rect = FALSE, natural = FALSE;
    if (f->FindIfRectangularTrim(box, rect, natural) != SM_SUCCESS) return false;
    if (rect != TRUE && !sides_of_box(f, box, tol)) return false;
    const SmPoint2d lo = box.GetMin(), hi = box.GetMax();
    if (!(hi.x > lo.x) || !(hi.y > lo.y)) return false;
    const ULONG su = knot_spans(bs, SM_SP_U, lo.x, hi.x), sv = knot_spans(bs, SM_SP_V, lo.y, hi.y);
    GridPlan g = plan_grid(bs, box, su, sv, tol, ang);
    // too many points: fewer each way, in proportion
    const double want = (g.nu + 1) * (g.nv + 1);
    if (want > maxPoints) { const double k = std::sqrt(maxPoints / want); g.nu *= k; g.nv *= k; }
    const ULONG nu = std::max<ULONG>(2, ULONG(std::ceil(g.nu))), nv = std::max<ULONG>(2, ULONG(std::ceil(g.nv)));
    const double sense = face_sense(f);
    if (info) { info->nu = nu; info->nv = nv; info->sense = sense; info->tol = tol; }
    const uint32_t base = o.V.size() / 3;
    o.V.reserve(o.V.size() + (nu + 1) * (nv + 1) * 3);
    o.N.reserve(o.N.size() + (nu + 1) * (nv + 1) * 3);
    std::vector<uint8_t> flat;  // samples where the derivatives give no normal (a pole): from the neighbours after
    for (ULONG i = 0; i <= nu; ++i) {
        const double u = i == nu ? hi.x : lo.x + (hi.x - lo.x) * i / nu;
        for (ULONG j = 0; j <= nv; ++j) {
            const double v = j == nv ? hi.y : lo.y + (hi.y - lo.y) * j / nv;
            SmPoint3d p;
            SmVector3d du, dv;
            SmVector3d n(0, 0, 0);
            if (bs->Evaluate1stDerivatives(SmPoint2d(u, v), i < nu, j < nv, p, du, dv) != SM_SUCCESS) return false;
            const SmVector3d c = cross(du, dv);
            const double cl = len(c);
            if (cl > 1e-12 * std::max(1.0, len(du) * len(dv))) n = SmVector3d(c.x * sense / cl, c.y * sense / cl, c.z * sense / cl);
            else { if (flat.empty()) flat.assign((nu + 1) * (nv + 1), 0); flat[i * (nv + 1) + j] = 1; }
            o.V.insert(o.V.end(), {float(p.x), float(p.y), float(p.z)});
            o.N.insert(o.N.end(), {float(n.x), float(n.y), float(n.z)});
        }
    }
    const auto at = [&](ULONG i, ULONG j) { return base + uint32_t(i * (nv + 1) + j); };
    const auto P = [&](uint32_t k) { return SmVector3d(o.V[k * 3], o.V[k * 3 + 1], o.V[k * 3 + 2]); };
    if (!flat.empty()) {
        // a pole: the normal of the cells round it, from their corners
        for (ULONG i = 0; i <= nu; ++i)
            for (ULONG j = 0; j <= nv; ++j) {
                if (!flat[i * (nv + 1) + j]) continue;
                const ULONG i0 = i ? i - 1 : 0, i1 = i < nu ? i + 1 : nu, j0 = j ? j - 1 : 0, j1 = j < nv ? j + 1 : nv;
                const SmVector3d a = P(at(i1, j)) - P(at(i0, j)), b = P(at(i, j1)) - P(at(i, j0));
                SmVector3d n = unit(cross(a, b), SmVector3d(0, 0, 0));
                if (len(n) == 0) {
                    // both ways collapse (the pole itself): the cells beside it
                    const SmVector3d c1 = P(at(i1, j1)) - P(at(i0, j0)), c2 = P(at(i0, j1)) - P(at(i1, j0));
                    n = unit(cross(c1, c2), SmVector3d(0, 0, 0));
                }
                const uint32_t k = at(i, j);
                o.N[k * 3] = float(n.x * sense); o.N[k * 3 + 1] = float(n.y * sense); o.N[k * 3 + 2] = float(n.z * sense);
            }
    }
    // cells wound round the outward normal: (u, v) → (u + 1, v) → (u, v + 1) is anticlockwise about du × dv
    for (ULONG i = 0; i < nu; ++i)
        for (ULONG j = 0; j < nv; ++j) {
            const uint32_t a = at(i, j), b = at(i + 1, j), c = at(i + 1, j + 1), d = at(i, j + 1);
            // WASMLib: of the two ways to split the cell, the one whose triangles both face the way the surface does
            // there (on a thread's sheared cells the shorter diagonal can fold one back); the shorter when both do
            const auto Nv = [&](uint32_t k) { return SmVector3d(o.N[k * 3], o.N[k * 3 + 1], o.N[k * 3 + 2]); };
            const auto agree = [&](uint32_t x, uint32_t y, uint32_t z) {
                const SmVector3d n = cross(P(y) - P(x), P(z) - P(x)) * sense, m = Nv(x) + Nv(y) + Nv(z);
                const double l = len(n) * len(m);
                return l > 0 ? dot(n, m) / l : 1.0;
            };
            const double qac = std::min(agree(a, b, c), agree(a, c, d)), qbd = std::min(agree(a, b, d), agree(b, c, d));
            const bool shortAC = len(P(c) - P(a)) <= len(P(d) - P(b));
            const bool ac = (qac > 0) == (qbd > 0) ? (std::min(qac, qbd) > 0.5 ? shortAC : qac >= qbd) : qac > 0;
            if (sense > 0) {
                if (ac) o.T.insert(o.T.end(), {a, b, c, a, c, d});
                else o.T.insert(o.T.end(), {a, b, d, b, c, d});
            } else {
                if (ac) o.T.insert(o.T.end(), {a, c, b, a, d, c});
                else o.T.insert(o.T.end(), {a, d, b, b, d, c});
            }
        }
    return true;
}
/**
 * WASMLib: a gridded face made to meet its neighbours exactly, for export. `g` holds the face's grid (from append_grid,
 * (nu+1)×(nv+1) points, i along u); `pfs` its triangles from tessellating the whole Brep, whose outline is the run of
 * points the faces beside it share. The grid's inside points are kept (its cells, unfolded), and the band between the
 * grid's outermost inside ring and the face's own outline is filled by walking both round the face in step — each
 * outline point placed by where it lands on the grid's edge — so every outline point is a corner of the result and the
 * file stays watertight. False (the caller keeps SMLib's triangles) when the face has no single outline or a grid too
 * coarse to have an inside.
 */
bool append_grid_sealed(MeshOut& o, const MeshOut& g, const GridInfo& gi, const std::vector<SmPoint3d>& cands) {
    const ULONG nu = gi.nu, nv = gi.nv;
    if (nu < 3 || nv < 3) return false;
    // the grid's edge as a closed run of points, (0,0) → (nu,0) → (nu,nv) → (0,nv), and how far round each is
    const auto G = [&](ULONG i, ULONG j) { const size_t k = (i * (nv + 1) + j) * 3; return SmVector3d(g.V[k], g.V[k + 1], g.V[k + 2]); };
    std::vector<std::pair<ULONG, ULONG>> rim;
    for (ULONG i = 0; i < nu; ++i) rim.push_back({i, 0});
    for (ULONG j = 0; j < nv; ++j) rim.push_back({nu, j});
    for (ULONG i = nu; i > 0; --i) rim.push_back({i, nv});
    for (ULONG j = nv; j > 0; --j) rim.push_back({0, j});
    const size_t R = rim.size();
    std::vector<SmVector3d> rp(R);
    for (size_t k = 0; k < R; ++k) rp[k] = G(rim[k].first, rim[k].second);
    // the four sides as runs of rim segments
    const size_t side[5] = {0, nu, nu + nv, 2 * nu + nv, R};
    // a closed face's seam: two sides on top of each other (a thread's flank, its profile closed)
    const double eps = std::max(2 * gi.tol, 1e-6);
    const bool vSeam = len(G(nu / 2, 0) - G(nu / 2, nv)) < eps && len(G(0, 0) - G(0, nv)) < eps;
    const bool uSeam = len(G(0, nv / 2) - G(nu, nv / 2)) < eps && len(G(0, 0) - G(nu, 0)) < eps;
    // where a point lands on one side: (distance, place round the rim)
    const auto onSide = [&](const SmVector3d& q, int sd) {
        double best = 1e300, at = side[sd];
        bool bestClamped = true;
        for (size_t k = side[sd]; k < side[sd + 1]; ++k) {
            const SmVector3d a = rp[k], b = rp[(k + 1) % R], ab = b - a;
            const double l2 = dot(ab, ab);
            double t0 = l2 > 0 ? dot(q - a, ab) / l2 : 0, t = std::max(0.0, std::min(1.0, t0));
            const SmVector3d d = q - (a + ab * t);
            const double dd = dot(d, d);
            // (a closed side — the end of a thread, round to where it began — meets itself at the corner: a point by
            // the corner goes on the segment it's partway along, not the one whose end merely touches it)
            const bool clamped = t0 <= 0 || t0 >= 1;
            if (dd < best * (1 - 1e-9) - 1e-24 || (dd <= best * (1 + 1e-9) + 1e-24 && bestClamped && !clamped)) { best = dd; at = k + t; bestClamped = clamped; }
        }
        return std::make_pair(std::sqrt(best), at);
    };
    // the outline: the points this face shares with the faces beside it (a point on an edge belongs to both faces), and
    // the points down its seam — each placed on every side it lies on (a seam point on both of its sides, a corner of
    // the face on the two sides it ends) and put in order round the rim. (The tessellation's own triangles can meet
    // T-wise inside a face, so its edges don't say what's outline.)
    struct OP { int c; double s; };  // c: the candidate (−1: a grid point down a seam)
    std::vector<OP> ops;
    {
        // (only points near the face's box are looked at)
        SmVector3d lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
        for (const auto& q : rp) { lo.x = std::min(lo.x, q.x); lo.y = std::min(lo.y, q.y); lo.z = std::min(lo.z, q.z); hi.x = std::max(hi.x, q.x); hi.y = std::max(hi.y, q.y); hi.z = std::max(hi.z, q.z); }
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            const SmVector3d q(cands[ci].x, cands[ci].y, cands[ci].z);
            if (q.x < lo.x - eps || q.y < lo.y - eps || q.z < lo.z - eps || q.x > hi.x + eps || q.y > hi.y + eps || q.z > hi.z + eps) continue;
            // (a point of a face beside it lies on its edge: on more than one side only where sides truly meet, at a
            // corner — a thread's seam starts almost along its end, a hair apart)
            std::vector<double> at;
            double nearest = 1e300, nearAt = 0;
            for (int sd = 0; sd < 4; ++sd) {
                // (a seam's own points come from the grid; a point of a face beside it lands on a seam only at a corner)
                const bool seamSide = (vSeam && (sd == 0 || sd == 2)) || (uSeam && (sd == 1 || sd == 3));
                const auto [d, sAt] = onSide(q, sd);
                if (!seamSide && d < nearest) { nearest = d; nearAt = sAt; }
                if (d < 1e-5 * (1 + len(q))) {
                    double sm = std::fmod(sAt, double(R));
                    bool dup = false;
                    for (double x : at) { double dd = std::abs(x - sm); if (std::min(dd, R - dd) < 1e-7) dup = true; }
                    if (!dup) at.push_back(sm);
                }
            }
            if (nearest > eps) continue;  // not on this face's edge
            if (at.empty()) at.push_back(std::fmod(nearAt, double(R)));
            for (double sm : at) ops.push_back({int(ci), sm});
        }
    }
    // down a seam the outline is the grid's own row (the same points on both of its sides, so they meet exactly, and a
    // band of whole cells along it): a seam meets no other face, only itself
    std::vector<std::pair<double, SmVector3d>> seamPts;
    if (vSeam) for (ULONG i = 1; i < nu; ++i) { const SmVector3d q = G(i, 0); seamPts.push_back({double(i), q}); seamPts.push_back({double(nu + nv + (nu - i)), q}); }
    if (uSeam) for (ULONG j = 1; j < nv; ++j) { const SmVector3d q = G(0, j); seamPts.push_back({double(nu + j), q}); seamPts.push_back({double(2 * nu + nv + (nv - j)), q}); }
    for (const auto& sp : seamPts) ops.push_back({-1, sp.first});
    if (ops.size() < 4) return false;
    std::stable_sort(ops.begin(), ops.end(), [](const OP& x, const OP& y) { return x.s < y.s; });
    // the inside ring, (1,1) → (nu-1,1) → (nu-1,nv-1) → (1,nv-1), each placed at the rim point it faces
    std::vector<std::pair<ULONG, ULONG>> ring;
    for (ULONG i = 1; i < nu - 1; ++i) ring.push_back({i, 1});
    for (ULONG j = 1; j < nv - 1; ++j) ring.push_back({nu - 1, j});
    for (ULONG i = nu - 1; i > 1; --i) ring.push_back({i, nv - 1});
    for (ULONG j = nv - 1; j > 1; --j) ring.push_back({1, j});
    const auto rimIndex = [&](ULONG i, ULONG j) {
        const ULONG ri = i == 1 ? 0 : i == nu - 1 ? nu : i, rj = j == 1 ? 0 : j == nv - 1 ? nv : j;
        for (size_t k = 0; k < R; ++k) if (rim[k].first == ri && rim[k].second == rj) return double(k);
        return 0.0;
    };
    // vertices: the grid's inside points, then the outline's (a seam point once for each side it's on)
    const uint32_t base = o.V.size() / 3;
    const auto gi_ = [&](ULONG i, ULONG j) { return base + uint32_t((i - 1) * (nv - 1) + (j - 1)); };
    for (ULONG i = 1; i < nu; ++i) for (ULONG j = 1; j < nv; ++j) {
        const size_t k = (i * (nv + 1) + j) * 3;
        o.V.insert(o.V.end(), {g.V[k], g.V[k + 1], g.V[k + 2]});
        o.N.insert(o.N.end(), {g.N[k], g.N[k + 1], g.N[k + 2]});
    }
    const uint32_t ob = o.V.size() / 3;
    std::vector<double> os(ops.size());
    for (size_t k = 0; k < ops.size(); ++k) {
        SmPoint3d q;
        if (ops[k].c >= 0) q = cands[ops[k].c];
        else { const double sk = ops[k].s; for (const auto& sp : seamPts) if (sp.first == sk) { q = SmPoint3d(sp.second.x, sp.second.y, sp.second.z); break; } }
        os[k] = ops[k].s;
        // (the normal of the nearest rim point: the outline's own may be the neighbour's)
        const auto& rc = rim[size_t(std::floor(ops[k].s + 0.5)) % R];
        const size_t nk = (rc.first * (nv + 1) + rc.second) * 3;
        o.V.insert(o.V.end(), {float(q.x), float(q.y), float(q.z)});
        o.N.insert(o.N.end(), {g.N[nk], g.N[nk + 1], g.N[nk + 2]});
    }
    const size_t outlineN = ops.size();
    // inside cells, wound as append_grid winds them
    const double sense = gi.sense;
    const auto cell = [&](uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
        if (sense > 0) o.T.insert(o.T.end(), {a, b, c, a, c, d}); else o.T.insert(o.T.end(), {a, c, b, a, d, c});
    };
    for (ULONG i = 1; i + 1 < nu; ++i) for (ULONG j = 1; j + 1 < nv; ++j) cell(gi_(i, j), gi_(i + 1, j), gi_(i + 1, j + 1), gi_(i, j + 1));
    const auto tri = [&](uint32_t a, uint32_t b, uint32_t c) { if (sense > 0) o.T.insert(o.T.end(), {a, b, c}); else o.T.insert(o.T.end(), {a, c, b}); };
    // the band: both runs from the outline point placed lowest, round once, in step (rim order is anticlockwise about
    // du × dv, the same way the cells go)
    const size_t no = outlineN, nr = ring.size();
    std::vector<double> rs(nr);
    for (size_t k = 0; k < nr; ++k) rs[k] = rimIndex(ring[k].first, ring[k].second);
    size_t o0 = std::min_element(os.begin(), os.end()) - os.begin();
    size_t r0 = 0; { double best = 1e300; for (size_t k = 0; k < nr; ++k) { double d = rs[k] - os[o0]; if (d < 0) d += R; if (d < best) { best = d; r0 = k; } } }
    const auto unwrap = [&](double s, double from) { while (s < from - 1e-9) s += R; return s; };
    size_t a = 0, b = 0;
    const double s0 = os[o0];
    while (a < no || b < nr) {
        // (the step that closes each run comes back round to where it began: a whole turn on)
        const double sa = a < no ? (a + 1 == no ? s0 + R : unwrap(os[(o0 + a + 1) % no], s0)) : 1e300;
        const double sb = b < nr ? (b + 1 == nr ? unwrap(rs[r0], s0) + R : unwrap(rs[(r0 + b + 1) % nr], s0)) : 1e300;
        const uint32_t A0 = ob + uint32_t((o0 + a) % no), B0 = gi_(ring[(r0 + b) % nr].first, ring[(r0 + b) % nr].second);
        // (in step round the face, and of two ways on the one with the shorter new side: no long fans across the band)
        bool stepA = a < no && (b >= nr || sa <= sb);
        if (a < no && b < nr) {
            const uint32_t A1 = ob + uint32_t((o0 + a + 1) % no), B1 = gi_(ring[(r0 + b + 1) % nr].first, ring[(r0 + b + 1) % nr].second);
            const auto Pv = [&](uint32_t k) { return SmVector3d(o.V[k * 3], o.V[k * 3 + 1], o.V[k * 3 + 2]); };
            const double dA = len(Pv(A1) - Pv(B0)), dB = len(Pv(B1) - Pv(A0));
            // (but never so far out of step that a run gets ahead by more than a grid cell)
            if (std::abs(sa - sb) < 1.0) stepA = dA <= dB;
        }
        if (stepA) {
            // (a corner point placed on both its sides comes twice in a row: nothing between the two)
            const uint32_t A1 = ob + uint32_t((o0 + a + 1) % no);
            if (o.V[A0 * 3] != o.V[A1 * 3] || o.V[A0 * 3 + 1] != o.V[A1 * 3 + 1] || o.V[A0 * 3 + 2] != o.V[A1 * 3 + 2]) tri(A0, A1, B0);
            ++a;
        }
        else { tri(A0, gi_(ring[(r0 + b + 1) % nr].first, ring[(r0 + b + 1) % nr].second), B0); ++b; }
    }
    return true;
}
/**
 * Triangles for drawing a Brep: as `mesh`, except faces worth sampling on a grid (see append_grid) are — the rest are
 * copied out and tessellated without them, so a thread's flank costs no tessellation at all. `grid`: { tol (largest
 * distance off the surface), angleDeg (largest turn between neighbouring facets), maxPoints (per face), sealed }. Not
 * watertight (the grid's edges don't share the neighbours' points): for the view — unless `sealed`, for export: then
 * the whole Brep is tessellated as `mesh` does and each grid stitched to its face's outline (append_grid_sealed). Same
 * arrays as mesh, plus `gridded` (Uint8Array, 1 for a face sampled on a grid). In a body of hundreds of
 * faces that are mostly flat with straight sides, those aren't tessellated either (append_flat).
 */
val displayMesh(const val& h, const val& params, const val& grid) {
    WL_BEGIN
    SmBrep* b = wl::ptr<SmBrep>(h);
    SmTessellationParams p;
    if (wl::present(params)) wl::from(params, p);
    const double tol = grid["tol"].as<double>(), ang = grid["angleDeg"].as<double>() * M_PI / 180;
    const double maxPoints = wl::present(grid["maxPoints"]) ? grid["maxPoints"].as<double>() : 400000;
    // WASMLib: { sealed: true } — for export: the gridded faces meet their neighbours point for point (see
    // append_grid_sealed), the whole Brep tessellated as `mesh` does and the grid stitched to each face's outline
    const bool sealed = wl::present(grid["sealed"]) && grid["sealed"].as<bool>();
    if (!(tol > 0) || !(ang > 0)) throw std::runtime_error("displayMesh: grid tol and angleDeg must be positive");

    SmTArray<SmFace*> faces;
    b->GetFaces(faces);
    const unsigned nf = faces.GetSize();
    std::vector<MeshOut> grids(nf);
    std::vector<uint8_t> gridded(nf, 0);
    SmTArray<SmFace*> rest;
    std::vector<unsigned> restAt;  // rest[k] is faces[restAt[k]]
    std::vector<GridInfo> infos(nf);
    // hundreds of flat faces with straight sides, more than anything else (a mesh kept as a mesh, a honeycomb)
    unsigned flats = 0;
    std::vector<std::vector<const SmVertex*>> loops;
    if (nf > 200 && !sealed) for (unsigned i = 0; i < nf; ++i) flats += wlflat::straight_loops(faces[i], loops);
    const bool flat = 2 * flats > nf;
    std::vector<uint8_t> made(nf, 0);
    // (a thread's flank with a bore through it: no grid follows its outline, and SMLib folds up its triangles, so that they'd
    // be made afresh anyway, after seconds)
    EdgePoints own_;
    own_.tol = p.dChordHeightTol > 0 ? p.dChordHeightTol : 0.01; own_.ang = p.dSurfaceAngleTolDeg > 0 ? p.dSurfaceAngleTolDeg * M_PI / 180 : 0.2;
    for (unsigned i = 0; i < nf; ++i) {
        if (flat && append_flat(grids[i], faces[i])) made[i] = 1;
        else if (append_grid(grids[i], faces[i], tol, ang, maxPoints, &infos[i])) made[i] = gridded[i] = 1;
        else if (!sealed && twisty(faces[i]) && append_remeshed(grids[i] = MeshOut(), faces[i], own_, p.dChordHeightTol > 0 ? p.dChordHeightTol : 0.01, p.dSurfaceAngleTolDeg > 0 ? p.dSurfaceAngleTolDeg * M_PI / 180 : 0.2)) made[i] = 1;
        else { grids[i] = MeshOut(); rest.Add(faces[i]); restAt.push_back(i); }
    }
    SmTArray<SmTessellationFailure> fails;
    SmTessellationReport rep;
    std::vector<std::vector<SmPolyFace*>> by;
    SmPolyBrep* pb = nullptr;
    SmBrep* copy = nullptr;
    SmTArray<SmFace*> copies;
    struct Own { SmPolyBrep*& p; SmBrep*& b; ~Own() { delete p; delete b; } } own{pb, copy};
    if (rest.GetSize() == nf) {
        wl::check(SmApiTessellate(b, pb, p, TRUE, &fails, &rep), "SmApiTessellate");
        by = polyfaces_by_face(pb, faces);
    } else if (rest.GetSize()) {
        copy = new (*SmApiGetOrCreateContext()) SmBrep();
        wl::check(b->CopyFaces(rest, copy, &copies, FALSE), "SmBrep::CopyFaces");
        if (copies.GetSize() != rest.GetSize()) throw std::runtime_error("displayMesh: copying the faces lost some");
        wl::check(SmApiTessellate(copy, pb, p, TRUE, &fails, &rep), "SmApiTessellate");
        const auto byCopy = polyfaces_by_face(pb, copies);
        by.assign(nf + 1, {});
        for (unsigned k = 0; k < restAt.size(); ++k) by[restAt[k]] = byCopy[k];
    }
    Repairs fix;
    {
        std::vector<const SmFace*> fs(nf, nullptr);
        for (unsigned k = 0; k < restAt.size(); ++k) fs[restAt[k]] = copy ? copies[k] : faces[restAt[k]];
        if (pb) fix.look(by, fs, p);
    }
    // sealed: the points of the faces tessellated (the ones beside each gridded face among them), for the grids to meet
    std::vector<SmPoint3d> cands;
    if (sealed && pb) {
        SmTArray<SmPolyFace*> pfs;
        pb->GetPolyFaces(pfs);
        std::unordered_set<SmPolyVertex*> seen;
        SmTArray<SmPolyEdge*> loop;
        for (ULONG i = 0; i < pfs.GetSize(); ++i) {
            SmPolyLoop* pl = pfs[i]->GetOuterPolyLoop(); if (!pl) continue;
            loop.RemoveAll(); pl->GetPolyEdges(loop);
            for (ULONG j = 0; j < loop.GetSize(); ++j) { SmPolyVertex* v = loop[j]->GetStartPolyVertex(); if (seen.insert(v).second) cands.push_back(v->GetPoint()); }
        }
    }
    // (each grid sealed first: if one can't be, the whole Brep is meshed as `mesh` does — a part sealed and a part not
    // wouldn't meet)
    std::vector<MeshOut> sealedOut(sealed ? nf : 0);
    if (sealed) for (unsigned i = 0; i < nf; ++i) if (gridded[i] && !append_grid_sealed(sealedOut[i], grids[i], infos[i], cands)) {
        SmTArray<SmTessellationFailure> f2; SmTessellationReport r2; SmPolyBrep* p2 = nullptr;
        struct Own2 { SmPolyBrep*& p; ~Own2() { delete p; } } own2{p2};
        wl::check(SmApiTessellate(b, p2, p, TRUE, &f2, &r2), "SmApiTessellate");
        const auto all = polyfaces_by_face(p2, faces);
        MeshOut m;
        Repairs again;
        { std::vector<const SmFace*> fs; for (unsigned k = 0; k < nf; ++k) fs.push_back(faces[k]); again.look(all, fs, p); }
        for (unsigned k = 0; k < nf; ++k) { const uint32_t st = m.T.size(); append_face(m, all[k], faces[k], k, again); m.G.push_back(st); m.G.push_back(m.T.size() - st); }
        val r = mesh_js(m, f2, r2.outputManifold);
        r.set("gridded", typed(std::vector<uint8_t>(nf, 0)));
        return r;
    }
    MeshOut o;
    for (unsigned i = 0; i < nf; ++i) {
        const uint32_t start = o.T.size();
        if (gridded[i] && sealed) {
            const uint32_t off = o.V.size() / 3;
            o.V.insert(o.V.end(), sealedOut[i].V.begin(), sealedOut[i].V.end());
            o.N.insert(o.N.end(), sealedOut[i].N.begin(), sealedOut[i].N.end());
            for (uint32_t t : sealedOut[i].T) o.T.push_back(t + off);
            grids[i] = MeshOut(); sealedOut[i] = MeshOut();
        } else if (made[i]) {
            const uint32_t off = o.V.size() / 3;
            o.V.insert(o.V.end(), grids[i].V.begin(), grids[i].V.end());
            o.N.insert(o.N.end(), grids[i].N.begin(), grids[i].N.end());
            for (uint32_t t : grids[i].T) o.T.push_back(t + off);
            grids[i] = MeshOut();
        } else {
            const auto k = std::lower_bound(restAt.begin(), restAt.end(), i) - restAt.begin();
            append_face(o, by[i], copy ? copies[k] : faces[i], i, fix, faces[i]);
        }
        o.G.push_back(start);
        o.G.push_back(o.T.size() - start);
    }
    // (sealed: the faces copied out to be tessellated can put a point a hair off zero where the face beside it has it
    // at zero, −1.8e−15 against 0 — as floats, two points; flushed, one)
    if (sealed) for (float& x : o.V) if (std::abs(x) < 1e-7f) x = 0.0f;
    val r = mesh_js(o, fails, false);
    r.set("gridded", typed(gridded));
    return r;
    WL_END("displayMesh")
}
/**
 * Every edge of a Brep as a polyline, in the Brep's edge order: { lines (Float32Array: segment end pairs, xyz),
 * groups (Uint32Array: start, count per edge, in points) }.
 */
val edgeLines(const val& h, double angleTolDeg) {
    WL_BEGIN
    SmBrep* b = wl::ptr<SmBrep>(h);
    SmTArray<SmPoint3d> pts;
    SmTArray<ULONG> counts;
    SmTArray<SmEdge*> es;
    wl::check(SmApiTessellateBoundaries(b, angleTolDeg, pts, counts, es), "SmApiTessellateBoundaries");
    SmTArray<SmEdge*> order;
    b->GetEdges(order);
    std::unordered_map<const SmEdge*, std::pair<ULONG, ULONG>> runs;  // edge → (first point, count)
    ULONG k = 0;
    for (ULONG i = 0; i < es.GetSize() && i < counts.GetSize(); ++i) { runs[es[i]] = {k, counts[i]}; k += counts[i]; }
    std::vector<float> L;
    std::vector<uint32_t> G;
    L.reserve(pts.GetSize() * 6);
    for (ULONG i = 0; i < order.GetSize(); ++i) {
        const uint32_t start = L.size() / 3;
        auto it = runs.find(order[i]);
        if (it != runs.end()) {
            const ULONG a = it->second.first, n = it->second.second;
            for (ULONG j = 1; j < n; ++j) {
                const SmPoint3d& p = pts[a + j - 1];
                const SmPoint3d& q = pts[a + j];
                L.insert(L.end(), {float(p.x), float(p.y), float(p.z), float(q.x), float(q.y), float(q.z)});
            }
        }
        G.push_back(start);
        G.push_back(L.size() / 3 - start);
    }
    val o = val::object();
    o.set("lines", typed(L));
    o.set("groups", typed(G));
    return o;
    WL_END("edgeLines")
}

/**
 * A body of flat faces with straight sides as a closed mesh: V (Float64Array, x y z of each corner), F (Uint32Array, three
 * corners a triangle, anticlockwise seen from outside the material) and `of` (Uint32Array, the face each triangle is of, in
 * the Brep's face order). null when any face isn't one.
 */
val flatMesh(const val& h) {
    WL_BEGIN
    SmTArray<SmFace*> faces;
    wl::ptr<SmBrep>(h)->GetFaces(faces);
    std::unordered_map<const SmVertex*, uint32_t> index;
    std::vector<double> V;
    std::vector<uint32_t> F, of;
    std::vector<std::vector<const SmVertex*>> loops;
    std::vector<const SmVertex*> tris;
    for (ULONG i = 0; i < faces.GetSize(); ++i) {
        tris.clear();
        if (!wlflat::straight_loops(faces[i], loops) || !wlflat::flat_triangles(faces[i], loops, tris)) return val::null();
        for (const SmVertex* v : tris) {
            const auto it = index.emplace(v, uint32_t(index.size()));
            if (it.second) { const SmPoint3d p = v->GetPoint(); V.insert(V.end(), {p.x, p.y, p.z}); }
            F.push_back(it.first->second);
        }
        of.insert(of.end(), tris.size() / 3, uint32_t(i));
    }
    val o = val::object();
    o.set("V", typed(V));
    o.set("F", typed(F));
    o.set("of", typed(of));
    return o;
    WL_END("flatMesh")
}
/**
 * The turn at each edge between two flat faces, in degrees (0: one carries on from the other), in the Brep's edge order; -1
 * for any other edge. A sliver between two faces that all but carry on from each other counts as facing the way they do: a
 * thinned mesh has some, and which way so thin a thing faces is chance.
 */
val flatTurns(const val& h) {
    WL_BEGIN
    const SmBrep* b = wl::ptr<SmBrep>(h);
    SmTArray<SmEdge*> es;
    b->GetEdges(es);
    struct Face { SmVector3d n = SmVector3d(0, 0, 0); double len[2] = {0, 0}, around = 0; const SmFace* by[2] = {nullptr, nullptr}; };
    std::unordered_map<const SmFace*, Face> faces;
    const auto of = [&](const SmFace* f) -> Face& {
        const auto it = faces.emplace(f, Face());
        if (it.second) {
            SmAxis2Placement pl;
            const SmSurface* s = f->GetSurface();
            if (s && s->IsKindOf(SmPlane_TYPE) && ((const SmPlane*)s)->GetCanonical(pl) == SM_SUCCESS) it.first->second.n = wlflat::mul(unit(pl.GetZAxis()), face_sense(f));
        }
        return it.first->second;
    };
    std::vector<std::pair<const SmFace*, const SmFace*>> beside(es.GetSize(), {nullptr, nullptr});
    SmTArray<SmFace*> fs;
    for (ULONG i = 0; i < es.GetSize(); ++i) {
        fs.RemoveAll();
        es[i]->GetFaces(fs);
        if (fs.GetSize() != 2 || !es[i]->GetCurve()) continue;
        beside[i] = {fs[0], fs[1]};
        SmPoint3d p, q;
        const SmExtent1d iv = es[i]->GetInterval();
        es[i]->GetCurve()->EvaluatePoint(iv.GetMin(), p);
        es[i]->GetCurve()->EvaluatePoint(iv.GetMax(), q);
        const double l = len(q - p);
        for (int k = 0; k < 2; ++k) {
            Face& f = of(fs[k]);
            f.around += l;
            if (l > f.len[0]) { f.len[1] = f.len[0]; f.by[1] = f.by[0]; f.len[0] = l; f.by[0] = fs[1 - k]; } else if (l > f.len[1]) { f.len[1] = l; f.by[1] = fs[1 - k]; }
        }
    }
    // (a sliver: its two longest sides are all but the whole way round it)
    const auto facing = [&](const SmFace* f) {
        const Face& a = of(f);
        if (!a.by[1] || a.by[0] == a.by[1] || a.around > 2.06 * a.len[0]) return a.n;
        const SmVector3d p = of(a.by[0]).n, q = of(a.by[1]).n;
        return dot(p, q) > 0.927 ? unit(SmVector3d(p.x + q.x, p.y + q.y, p.z + q.z), a.n) : a.n;
    };
    std::vector<float> o(es.GetSize(), -1.0f);
    for (ULONG i = 0; i < es.GetSize(); ++i) {
        if (!beside[i].first) continue;
        const SmVector3d a = facing(beside[i].first), c = facing(beside[i].second);
        if (len(a) > 0 && len(c) > 0) o[i] = float(std::atan2(len(cross(a, c)), dot(a, c)) * 180 / M_PI);
    }
    return typed(o);
    WL_END("flatTurns")
}

// ---- transforms (in place)
/** reflect a Brep in the plane through `origin` square to `normal` */
val mirror(const val& h, const val& normal, const val& origin) {
    WL_BEGIN
    SmObject* o = wl::ptr<SmObject>(h);
    if (!o->IsKindOf(SmBrep_TYPE)) throw std::runtime_error("mirror: only a Brep can be mirrored");
    const SmVector3d n = unit(wl::v3(normal)), x = perp(n), y = cross(n, x);
    wl::check(((SmBrep*)o)->Mirror(SmAxis2Placement(wl::v3(origin), x, y)), "SmBrep::Mirror");
    return val::undefined();
    WL_END("mirror")
}
/** a general 4×4 transform (row-major, 12 numbers: three rows of rotation-and-scale then shift) of a Brep */
val transformMatrix(const val& h, const val& m) {
    WL_BEGIN
    SmObject* o = wl::ptr<SmObject>(h);
    if (!o->IsKindOf(SmBrep_TYPE)) throw std::runtime_error("transformMatrix: only a Brep takes a general matrix");
    double M[4][4] = {{0}};
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 4; ++c) M[r][c] = m[r * 4 + c].as<double>();
    M[3][3] = 1;
    wl::check(((SmBrep*)o)->Transform(M), "SmBrep::Transform");
    return val::undefined();
    WL_END("transformMatrix")
}

// ---- files: SMLib's own Brep format through the in-memory file system
val writeBrep(const val& h, bool ascii) {
    WL_BEGIN
    const char* path = "/tmp/wl_out.smb";
    wl::check(SmApiWriteBrepToFile(wl::ptr<SmBrep>(h), path, ascii), "SmApiWriteBrepToFile");
    std::ifstream in(path, std::ios::binary);
    std::vector<uint8_t> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    std::remove(path);
    return typed(bytes);
    WL_END("writeBrep")
}
val readBrep(const val& bytes, bool ascii) {
    WL_BEGIN
    const char* path = "/tmp/wl_in.smb";
    {
        std::vector<uint8_t> v = vecFromJSArray<uint8_t>(bytes);
        std::ofstream out(path, std::ios::binary);
        out.write(reinterpret_cast<const char*>(v.data()), v.size());
    }
    SmBrep* b = nullptr;
    const SmApiStatus s = SmApiReadBrepFromFile(path, ascii, TRUE, b);
    std::remove(path);
    wl::check(s, "SmApiReadBrepFromFile");
    return wl::handle(b);
    WL_END("readBrep")
}

}  // namespace

EMSCRIPTEN_BINDINGS(wasmlib_objects) {
    function("init", &init);
    function("destroy", &destroy);
    function("typeOf", &typeOf);
    function("brepTopology", &brepTopology);
    function("brepFaces", &brepFaces);
    function("brepEdges", &brepEdges);
    function("brepVertices", &brepVertices);
    function("brepShellFaces", &brepShellFaces);
    function("brepSolidFaces", &brepSolidFaces);
    function("booleanWitness", &booleanWitness);
    function("witnessWrong", &witnessWrong);
    function("hairApart", &hairApart);
    function("settleRegions", &settleRegions);
    function("soundBrep", &soundBrep);
    function("faceEdges", &faceEdges);
    function("edgeFaces", &edgeFaces);
    function("edgeVertices", &edgeVertices);
    function("vertexPoint", &vertexPoint);
    function("brepFaults", &brepFaults);
    function("edgeInfo", &edgeInfo);
    function("edgeAngles", &edgeAngles);
    function("edgeSample", &edgeSample);
    function("edgeCurve", &edgeCurve);
    function("curveInfo", &curveInfo);
    function("curveSample", &curveSample);
    function("copyMapped", &copyMapped);
    function("keepFaces", &keepFaces);
    function("withoutSlivers", &withoutSlivers);
    function("seamsAway", &seamsAway);
    function("startLine", &startLine);
    function("curveCopy", &curveCopy);
    function("combineSheets", &combineSheets);
    function("curveTrim", &curveTrim);
    function("curveMirror", &curveMirror);
    function("curveWithEnds", &curveWithEnds);
    function("withAnalytics", &withAnalytics);
    function("faceInfo", &faceInfo);
    function("faceNormal", &faceNormal);
    function("facePoint", &facePoint);
    function("mesh", &mesh);
    function("displayMesh", &displayMesh);
    function("edgeLines", &edgeLines);
    function("flatMesh", &flatMesh);
    function("flatTurns", &flatTurns);
    function("mirror", &mirror);
    function("transformMatrix", &transformMatrix);
    function("writeBrep", &writeBrep);
    function("readBrep", &readBrep);
}
