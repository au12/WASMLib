// Meshes from SMLib's tessellator, and what's put right in them: a face it folded, or gave nothing for, is made afresh from the
// points along its edges (facemesh.h). Nothing here knows of JavaScript, so it builds natively as well (tools/native).
#pragma once
#include "flat.h"

#include <SmApiTessellationParams.h>
#include <SmAxis2Placement.h>
#include <SmBSplineSurface.h>
#include <SmCone.h>
#include <SmCylinder.h>
#include <SmEdgeuse.h>
#include <SmLoop.h>
#include <SmPoly.h>
#include <SmSphere.h>
#include <SmTorus.h>

#include <functional>
#include <map>
#include <unordered_set>

namespace {
using namespace wlg;

/** triangles being gathered for a mesh: vertices and normals (xyz), triangles, and start, count per face */
struct MeshOut {
    std::vector<float> V, N;
    std::vector<uint32_t> T, G;
    std::vector<uint32_t> wrong;  // faces whose triangles are wrong and couldn't be made afresh
};
/**
 * The polyfaces SMLib's tessellator made for each face of `faces` (by[i] for faces[i]; `orig` maps a polyface's face
 * to its place, when the tessellated Brep is a copy of these faces).
 */
std::vector<std::vector<SmPolyFace*>> polyfaces_by_face(SmPolyBrep* pb, const SmTArray<SmFace*>& faces) {
    const unsigned nf = faces.GetSize();
    std::unordered_map<const SmTopology*, unsigned> index;
    index.reserve(nf * 2);
    for (unsigned i = 0; i < nf; ++i) index.emplace(faces[i], i);
    std::vector<std::vector<SmPolyFace*>> by(nf + 1);
    SmTArray<SmPolyFace*> pfs;
    if (pb) pb->GetPolyFaces(pfs);
    for (ULONG i = 0; i < pfs.GetSize(); ++i) {
        auto it = index.find(pfs[i]->GetOriginalFace());
        by[it == index.end() ? nf : it->second].push_back(pfs[i]);
    }
    return by;
}
/** one face's polyfaces as triangles (its own vertices: normals differ across an edge), normals out of the material */
void append_polyfaces(MeshOut& o, const std::vector<SmPolyFace*>& pfs, const SmFace* orig) {
    std::unordered_map<SmPolyVertex*, uint32_t> local;
    SmTArray<SmPolyEdge*> loop;
    for (SmPolyFace* pf : pfs) {
        SmPolyLoop* pl = pf->GetOuterPolyLoop();
        if (!pl) continue;
        loop.RemoveAll();
        pl->GetPolyEdges(loop);
        const ULONG n = loop.GetSize();
        if (n < 3) continue;
        const SmVector3d wind = unit(pf->GetNormal(TRUE, FALSE));
        uint32_t ids[64];
        std::vector<uint32_t> big;
        uint32_t* id = n <= 64 ? ids : (big.resize(n), big.data());
        for (ULONG j = 0; j < n; ++j) {
            SmPolyVertex* pv = loop[j]->GetStartPolyVertex();
            auto it = local.find(pv);
            if (it == local.end()) {
                const SmPoint3d q = pv->GetPoint();
                // the vertex's normal on this face's surface (a vertex on an edge has one per face), turned to
                // agree with the facet's winding, which runs round the outward normal
                const auto& ns = pv->GetNormalsRef();
                const auto& fs = pv->GetFacesRef();
                SmVector3d nv(0, 0, 0);
                bool found = false;
                for (ULONG k = 0; k < fs.GetSize() && k < ns.GetSize(); ++k)
                    if (fs[k] == static_cast<const SmTopology*>(orig)) { nv = ns[k]; found = true; break; }
                if (!found) for (ULONG k = 0; k < ns.GetSize(); ++k) nv += ns[k];
                nv = unit(nv, wind);
                if (dot(nv, wind) < 0) nv = SmVector3d(-nv.x, -nv.y, -nv.z);
                const uint32_t vi = o.V.size() / 3;
                o.V.insert(o.V.end(), {float(q.x), float(q.y), float(q.z)});
                o.N.insert(o.N.end(), {float(nv.x), float(nv.y), float(nv.z)});
                it = local.emplace(pv, vi).first;
            }
            id[j] = it->second;
        }
        for (ULONG j = 1; j + 1 < n; ++j) o.T.insert(o.T.end(), {id[0], id[j], id[j + 1]});
    }
}
/**
 * A flat face with straight sides is its own triangles, or takes no more than its corners to make: nothing to tessellate. (A
 * mesh kept as a mesh is thousands of them: 2.3 s for 10,800, of the 2.6 it took to come in; now 20 ms.)
 */
bool append_flat(MeshOut& o, const SmFace* f) {
    std::vector<std::vector<const SmVertex*>> loops;
    std::vector<const SmVertex*> tris;
    if (!wlflat::straight_loops(f, loops) || !wlflat::flat_triangles(f, loops, tris)) return false;
    SmAxis2Placement pl;
    if (((const SmPlane*)f->GetSurface())->GetCanonical(pl) != SM_SUCCESS) return false;
    const SmVector3d n = wlflat::mul(unit(pl.GetZAxis()), face_sense(f));
    std::unordered_map<const SmVertex*, uint32_t> at;
    for (const SmVertex* v : tris) {
        const auto it = at.emplace(v, uint32_t(o.V.size() / 3));
        if (it.second) { const SmPoint3d p = v->GetPoint(); o.V.insert(o.V.end(), {float(p.x), float(p.y), float(p.z)}); o.N.insert(o.N.end(), {float(n.x), float(n.y), float(n.z)}); }
        o.T.push_back(it.first->second);
    }
    return true;
}
// ---- how finely a surface has to be sampled
/**
 * How finely to sample a face on a grid: steps across its box in u and v that keep the facets within `tol` of the
 * surface and turning by at most `ang` (radians) from one to the next. Measured along five lines each way from the
 * curvature across each line: the steps an adaptive split would take (the need integrated along the line), doubled
 * where the need is uneven but never past what its worst spot needs — a sharp turn inside one span (a thread's
 * crest) is rounded a little rather than sampled finely all round. At least one step per knot span.
 */
struct GridPlan { double nu = 0, nv = 0; };
GridPlan plan_grid(const SmSurface* s, const SmExtent2d& box, ULONG su, ULONG sv, double tol, double ang) {
    GridPlan g;
    const SmPoint2d lo = box.GetMin();
    const double w[2] = {box.GetMax().x - lo.x, box.GetMax().y - lo.y};
    const ULONG spans[2] = {su, sv};
    for (int dir = 0; dir < 2; ++dir) {
        const ULONG m = std::min<ULONG>(4000, std::max<ULONG>(32, spans[dir] * 4));
        double most = 0;
        for (int l = 0; l < 5; ++l) {
            const double across = (l + 0.5) / 5;
            double sum = 0, peak = 0;
            for (ULONG k = 0; k < m; ++k) {
                const double t = (k + 0.5) / m;
                const SmPoint2d uv = dir == 0 ? SmPoint2d(lo.x + w[0] * t, lo.y + w[1] * across) : SmPoint2d(lo.x + w[0] * across, lo.y + w[1] * t);
                SmPoint3d p;
                SmVector3d du, dv, duv, duu, dvv;
                if (s->Evaluate2ndDerivatives(uv, TRUE, TRUE, p, du, dv, duv, duu, dvv) != SM_SUCCESS) continue;
                const double lu = len(du), lv = len(dv);
                // derivatives along the line, per unit of t (the fraction of the box)
                const SmVector3d a = dir == 0 ? du : dv, c = dir == 0 ? duu : dvv;
                const double L = w[dir], sp = (dir == 0 ? lu : lv) * L;
                if (!(sp > 1e-12)) continue;
                const SmVector3d d1(a.x * L, a.y * L, a.z * L), d2(c.x * L * L, c.y * L * L, c.z * L * L);
                const double along = dot(d2, d1) / (sp * sp);
                const double kp = len(SmVector3d(d2.x - d1.x * along, d2.y - d1.y * along, d2.z - d1.z * along));
                // a step h bows kp·h²/8 off the surface and turns by kp·h/sp
                const double need = std::max(std::sqrt(kp / (8 * tol)), kp / sp / ang);
                sum += need / m;
                peak = std::max(peak, need);
            }
            most = std::max(most, std::min(peak, 2 * sum));
        }
        (dir == 0 ? g.nu : g.nv) = std::max({most, double(spans[dir]), 4.0});
    }
    return g;
}
/** distinct knot spans of a B-spline surface across [a, b] of one parameter */
ULONG knot_spans(const SmBSplineSurface* s, SmSurfParamType d, double a, double b) {
    SmTArray<double> k;
    SmTArray<ULONG> m;
    const SmExtent1d iv(a, b);
    if (s->GetKnots(d, k, &m, &iv) != SM_SUCCESS || k.GetSize() < 2) return 1;
    return k.GetSize() - 1;
}
/** a free-form surface that winds on through 32 spans or more under a face: a thread's flank */
bool twisty(const SmFace* f) {
    const SmBSplineSurface* s = f->GetSurface()->GetType() == SmBSplineSurface_TYPE ? static_cast<const SmBSplineSurface*>(f->GetSurface()) : nullptr;
    if (!s) return false;
    const SmExtent2d d = f->GetUVDomain();
    return knot_spans(s, SM_SP_U, d.GetMin().x, d.GetMax().x) >= 32 || knot_spans(s, SM_SP_V, d.GetMin().y, d.GetMax().y) >= 32;
}
// ---- faces SMLib's tessellator got wrong
/** how far a point is from a ball, a cylinder, a cone, a ring or a shape turned about an axis, by its own shape; nothing (0)
 *  for any other surface */
struct RoundShape {
    enum Kind { NONE, BALL, CYLINDER, CONE, RING, TURNED } kind = NONE;
    std::vector<SmPoint2d> line;  // (TURNED: the outline that was turned, how far from the axis and how far along it)
    SmPoint3d o; SmVector3d x, y, z;
    double R = 0, r = 0, slope = 0;
    explicit RoundShape(const SmSurface* s) {
        SmAxis2Placement pl;
        double a = 0, b = 0;
        switch (s->GetType()) {
            case SmSphere_TYPE: if (((const SmSphere*)s)->GetCanonical(pl, a) == SM_SUCCESS) kind = BALL; break;
            case SmCylinder_TYPE: if (((const SmCylinder*)s)->GetCanonical(pl, a) == SM_SUCCESS) kind = CYLINDER; break;
            case SmTorus_TYPE: if (((const SmTorus*)s)->GetCanonical(pl, a, b) == SM_SUCCESS) kind = RING; break;
            case SmCone_TYPE: if (((const SmCone*)s)->GetCanonical(pl, a, b) == SM_SUCCESS) kind = CONE; break;
            case SmSurfOfRevolution_TYPE: turned(s); return;
            default: return;
        }
        if (kind == NONE) return;
        o = pl.GetOrigin(); x = pl.GetXAxis(); y = pl.GetYAxis(); z = pl.GetZAxis(); R = a; r = b;
        if (kind == CONE) {  // its radius at two heights says which way it opens
            const SmExtent2d d = s->GetNaturalUVDomain();
            SmPoint3d p, q;
            if (s->EvaluatePoint(d.GetMin(), p) != SM_SUCCESS || s->EvaluatePoint(d.GetMax(), q) != SM_SUCCESS) { kind = NONE; return; }
            const double hp = dot(p - o, z), hq = dot(q - o, z);
            if (std::fabs(hq - hp) < 1e-9) { kind = NONE; return; }
            slope = (out(q) - out(p)) / (hq - hp); R = out(p) - slope * hp;
        }
    }
    void turned(const SmSurface* s) {
        // the axis from three circles' worth of points, and the outline from one line of the surface along it
        const SmExtent2d d = s->GetNaturalUVDomain();
        const double w = d.GetMax().x - d.GetMin().x, h = d.GetMax().y - d.GetMin().y;
        for (int way = 0; way < 2; ++way) {
            const auto at = [&](double round, double along, SmPoint3d& p) { return s->EvaluatePoint(way ? SmPoint2d(d.GetMin().x + along * w, d.GetMin().y + round * h) : SmPoint2d(d.GetMin().x + round * w, d.GetMin().y + along * h), p) == SM_SUCCESS; };
            SmVector3d n(0, 0, 0); SmPoint3d c; bool ok = true; int had = 0;
            for (double t : {0.13, 0.41, 0.77}) {
                SmPoint3d p[5];
                for (int i = 0; i < 5 && ok; ++i) ok = at(0.02 + 0.24 * i, t, p[i]);
                if (!ok) break;
                const SmVector3d a = p[2] - p[0], b = p[4] - p[0], m = cross(a, b);
                const double mm = dot(m, m);
                if (mm < 1e-24) { ok = false; break; }
                const SmPoint3d q = p[0] + cross(m, a) * (dot(b, b) / (2 * mm)) + cross(b, m) * (dot(a, a) / (2 * mm));
                const SmVector3d u = unit(m);
                const double r = len(p[0] - q), eps = 1e-7 * std::max(1.0, r);
                for (int i = 0; i < 5 && ok; ++i) ok = std::fabs(len(p[i] - q) - r) < eps && std::fabs(dot(p[i] - q, u)) < eps;
                if (had && (std::fabs(std::fabs(dot(u, n)) - 1) > 1e-9 || len(cross(q - c, n)) > 1e-6 * std::max(1.0, r))) ok = false;
                if (!ok) break;
                n = u; c = q; ++had;
            }
            if (!ok || !had) continue;
            o = c; z = n;
            const int N = 256;
            for (int i = 0; i <= N; ++i) {
                SmPoint3d p;
                if (!at(0.02, double(i) / N, p)) { line.clear(); return; }
                const double hh = dot(p - o, z);
                line.push_back(SmPoint2d(len((p - o) - z * hh), hh));
            }
            // (a straight one says it in one step)
            const SmPoint2d A = line.front(), B = line.back(); bool straight = true;
            for (const auto& q : line) straight = straight && std::fabs((B.x - A.x) * (q.y - A.y) - (B.y - A.y) * (q.x - A.x)) < 1e-9 * std::max(1.0, (B.x - A.x) * (B.x - A.x) + (B.y - A.y) * (B.y - A.y));
            if (straight) line = {A, B};
            kind = TURNED;
            return;
        }
    }
    double out(const SmPoint3d& p) const { return std::hypot(dot(p - o, x), dot(p - o, y)); }
    double off(const SmPoint3d& p) const {
        switch (kind) {
            case TURNED: {
                const double h = dot(p - o, z), w = len((p - o) - z * h);
                double best = 1e300;
                for (size_t i = 0; i + 1 < line.size(); ++i) {
                    const double dx = line[i + 1].x - line[i].x, dy = line[i + 1].y - line[i].y, l2 = dx * dx + dy * dy;
                    const double k = l2 > 0 ? std::min(1.0, std::max(0.0, ((w - line[i].x) * dx + (h - line[i].y) * dy) / l2)) : 0;
                    best = std::min(best, std::hypot(w - line[i].x - k * dx, h - line[i].y - k * dy));
                }
                return best;
            }
            case BALL: return std::fabs(len(p - o) - R);
            case CYLINDER: return std::fabs(out(p) - R);
            case CONE: return std::fabs(out(p) - (R + slope * dot(p - o, z))) / std::sqrt(1 + slope * slope);
            case RING: return std::fabs(std::hypot(out(p) - R, dot(p - o, z)) - r);
            default: return 0;
        }
    }
};
/**
 * How much of a face's triangles are wrong (0: none; 1: no triangles for a face that has some size, a hole in them, or a
 * flat face with a corner off its plane): the wrong way round, held against the surface's own normals at their corners (or on a flat face
 * against the face's biggest triangle), or cutting across a round face, their middles well off it.
 */
/** does a triangle on a free-form face cut across it: its middle well off the surface? (Asked only where its corners' normals
 *  differ enough for it to.) */
bool cuts_across(const SmFace* f, const SmTArray<SmPolyEdge*>& loop, double tol) {
    SmVector3d m[3]; SmPoint3d p[3], c(0, 0, 0); SmPoint2d uv(0, 0);
    for (ULONG j = 0; j < 3; ++j) {
        SmPolyVertex* pv = loop[j]->GetStartPolyVertex();
        const SmPolyVertAuxData* x = loop[j]->GetAuxData();
        if (!x) return false;
        p[j] = pv->GetPoint(); m[j] = x->m_vNormal;
        c = SmPoint3d(c.x + p[j].x / 3, c.y + p[j].y / 3, c.z + p[j].z / 3); uv = SmPoint2d(uv.x + x->m_vUV.x / 3, uv.y + x->m_vUV.y / 3);
    }
    double bow = 0;
    for (int j = 0; j < 3; ++j) { const int k = (j + 1) % 3; bow = std::max(bow, len(p[k] - p[j]) * std::acos(std::max(-1.0, std::min(1.0, dot(m[j], m[k])))) / 8); }
    if (bow < 2 * tol) return false;
    // from the middle of its corners' places on the surface to the point nearest its middle
    const SmSurface* s = f->GetSurface();
    const SmExtent2d d = s->GetNaturalUVDomain();
    double off = 1e300;
    for (int k = 0; k < 8; ++k) {
        SmPoint3d q; SmVector3d du, dv;
        if (s->Evaluate1stDerivatives(uv, TRUE, TRUE, q, du, dv) != SM_SUCCESS) return false;
        const SmVector3d r = c - q;
        off = std::min(off, len(r));
        const double uu = dot(du, du), vv = dot(dv, dv), w = dot(du, dv), det = uu * vv - w * w, bu = dot(r, du), bv = dot(r, dv);
        if (off < 3 * tol || !(det > 1e-12 * uu * vv)) break;
        uv = SmPoint2d(std::min(d.GetMax().x, std::max(d.GetMin().x, uv.x + (bu * vv - bv * w) / det)), std::min(d.GetMax().y, std::max(d.GetMin().y, uv.y + (bv * uu - bu * w) / det)));
    }
    if (off <= 3 * tol) return false;
    // (no nearer than its corners are)
    double own = 0;
    for (ULONG j = 0; j < 3; ++j) { SmPoint3d q; const SmPolyVertAuxData* x = loop[j]->GetAuxData(); if (s->EvaluatePoint(SmPoint2d(x->m_vUV.x, x->m_vUV.y), q) == SM_SUCCESS) own = std::max(own, len(q - p[j])); }
    return off > 3 * tol + own;
}
double folded_share(const std::vector<SmPolyFace*>& pfs, const SmFace* f, double tol) {
    double pos = 0, neg = 0, most = 0;
    SmVector3d ref(0, 0, 0);
    SmTArray<SmPolyEdge*> loop;
    const bool flat = f->GetSurface()->IsPlanar();
    const RoundShape round(f->GetSurface());
    SmPoint3d on; SmVector3d du, dv, up(0, 0, 0);
    if (flat && f->GetSurface()->Evaluate1stDerivatives(SmPoint2d(0, 0), TRUE, TRUE, on, du, dv) == SM_SUCCESS) up = unit(cross(du, dv));
    // (how far a flat face's own edges are off it, an import's: worked out once it's asked)
    double strays = -1;
    const auto edges_off = [&] {
        if (strays >= 0) return strays;
        strays = 0;
        SmTArray<SmEdge*> es;
        f->GetEdges(es);
        for (ULONG i = 0; i < es.GetSize(); ++i) { const EdgeRun r = edge_run(es[i]); for (int k = 0; k <= 8; ++k) strays = std::max(strays, std::fabs(dot(at(r.c, r.t0 + (r.t1 - r.t0) * k / 8) - SmVector3d(on.x, on.y, on.z), up))); }
        return strays;
    };
    // (a side with no triangle beyond it is a hole in the face's own mesh, unless the face itself ends in the open there)
    bool closed = true;
    {
        SmTArray<SmEdge*> es;
        f->GetEdges(es);
        for (ULONG i = 0; i < es.GetSize() && closed; ++i) closed = !es[i]->IsLamina();
    }
    for (int pass = 0; pass < 2; ++pass)
        for (SmPolyFace* pf : pfs) {
            SmPolyLoop* pl = pf->GetOuterPolyLoop();
            if (!pl) continue;
            loop.RemoveAll();
            pl->GetPolyEdges(loop);
            const ULONG n = loop.GetSize();
            if (n < 3) continue;
            const SmPoint3d o = loop[0]->GetStartPolyVertex()->GetPoint();
            SmVector3d a(0, 0, 0), m(0, 0, 0);
            for (ULONG j = 1; j + 1 < n; ++j) a += cross(loop[j]->GetStartPolyVertex()->GetPoint() - o, loop[j + 1]->GetStartPolyVertex()->GetPoint() - o);
            const double A = len(a) / 2;
            if (pass == 0) {
                if (A > most) { most = A; ref = a; }
                if (closed) for (ULONG j = 0; j < n; ++j) { const SmPolyEdge* q = loop[j]->GetRadial(); if (!q || q == loop[j]) return 1.0; }
                if (flat) for (ULONG j = 0; j < n; ++j) if (std::fabs(dot(loop[j]->GetStartPolyVertex()->GetPoint() - on, up)) > std::max(tol, 1e-3) + edges_off()) return 1.0;
                continue;
            }
            for (ULONG j = 0; j < n; ++j) {
                SmPolyVertex* pv = loop[j]->GetStartPolyVertex();
                const auto& ns = pv->GetNormalsRef();
                const auto& fs = pv->GetFacesRef();
                for (ULONG k = 0; k < fs.GetSize() && k < ns.GetSize(); ++k) if (fs[k] == static_cast<const SmTopology*>(f)) { m += ns[k]; break; }
            }
            if (flat || len(m) < 1e-9) m = ref;
            bool astray = false;
            if (round.kind != RoundShape::NONE) {
                SmPoint3d c(0, 0, 0);
                for (ULONG j = 0; j < n; ++j) { const SmPoint3d p = loop[j]->GetStartPolyVertex()->GetPoint(); c = SmPoint3d(c.x + p.x / n, c.y + p.y / n, c.z + p.z / n); }
                // (no nearer than its corners are: an imported face's edges can lie well off it)
                const double off = round.off(c);
                if (off > 3 * tol) { double own = 0; for (ULONG j = 0; j < n; ++j) own = std::max(own, round.off(loop[j]->GetStartPolyVertex()->GetPoint())); astray = off > 3 * tol + own; }
            } else if (!flat && n == 3) astray = cuts_across(f, loop, tol);
            (dot(a, m) >= 0 && !astray ? pos : neg) += A;
        }
    if (pos + neg <= 1e-12) {
        SmExtent3d b;
        return f->CalculateBoundingBox(b) == SM_SUCCESS && b.GetSize().Length() > 20 * tol ? 1.0 : 0.0;
    }
    return std::min(pos, neg) / (pos + neg);
}
/**
 * The points along an edge for a face made afresh: those the face beside it has there (its corners that lie on the edge), so
 * that the two still meet point for point. Along a seam, or between two faces both made afresh, points of its own, as close
 * as the curve asks.
 */
struct EdgePoints {
    struct Pt { SmPoint3d p; double t; };
    double tol = 0.01, ang = 0.2;
    void add(const SmFace* f, const std::vector<SmPolyFace*>& pfs) { from[f] = &pfs; }
    /** from the edge's start to its end; empty when they can't be told */
    const std::vector<Pt>& along(const SmEdge* e) {
        auto it = known.find(e);
        if (it == known.end()) it = known.emplace(e, find(e)).first;
        return it->second;
    }

private:
    std::unordered_map<const SmFace*, const std::vector<SmPolyFace*>*> from;  // the faces the tessellator got right
    std::unordered_map<const SmFace*, std::vector<SmPoint3d>> corners;
    std::unordered_map<const SmEdge*, std::vector<Pt>> known;

    const std::vector<SmPoint3d>& corners_of(const SmFace* f) {
        auto it = corners.find(f);
        if (it != corners.end()) return it->second;
        // (round its rim only: a corner inside a face can be nearer an edge than the edge's own tolerance, an import's a quarter of
        // a millimetre)
        std::vector<SmPoint3d> ps;
        std::unordered_set<SmPolyVertex*> seen;
        const std::unordered_set<const SmPolyFace*> own(from[f]->begin(), from[f]->end());
        SmTArray<SmPolyEdge*> loop;
        for (SmPolyFace* pf : *from[f]) {
            SmPolyLoop* pl = pf->GetOuterPolyLoop();
            if (!pl) continue;
            loop.RemoveAll();
            pl->GetPolyEdges(loop);
            for (ULONG j = 0; j < loop.GetSize(); ++j) {
                const SmPolyEdge* q = loop[j]->GetRadial();
                if (q && q != loop[j] && own.count(q->GetPolyFace())) continue;
                for (SmPolyVertex* v : {loop[j]->GetStartPolyVertex(), loop[j]->GetEndPolyVertex()}) if (seen.insert(v).second) ps.push_back(v->GetPoint());
            }
        }
        return corners.emplace(f, std::move(ps)).first->second;
    }
    std::vector<Pt> find(const SmEdge* e) {
        const EdgeRun r = edge_run(e);
        const SmExtent1d iv(std::min(r.t0, r.t1), std::max(r.t0, r.t1));
        // a point along an edge is on its curve; only one at its end can be a tolerance off it
        const double way = r.t1 > r.t0 ? 1 : -1, on = 5e-5, near = std::max(on, 4 * double(e->GetTolerance()));
        SmTArray<SmFace*> fs;
        e->GetFaces(fs);
        const SmFace* beside = nullptr;
        bool seam = true;
        for (ULONG i = 0; i < fs.GetSize(); ++i) { if (fs[i] != fs[0]) seam = false; if (from.count(fs[i])) beside = fs[i]; }
        if (seam) beside = nullptr;
        std::vector<Pt> out;
        if (beside) {
            SmExtent3d box;
            if (r.c->CalculateBoundingBox(iv, &box) != SM_SUCCESS) return {};
            const std::vector<SmPoint3d>& rim = corners_of(beside);
            // where it begins and ends: the corner there (the same one, for an edge that comes back to where it began)
            const SmPoint3d *a = nullptr, *b = nullptr;
            for (const SmPoint3d& p : rim) { if (!a || len(p - r.a) < len(*a - r.a)) a = &p; if (!b || len(p - r.b) < len(*b - r.b)) b = &p; }
            // (as near as the corners themselves are good to: where a round's pieces wander in and out of a wall by a few ten-thousandths there are edges
            // shorter than that. Told there was no point, the whole face kept the triangles that were wrong: a third of a boss's side cut straight through it)
            SmVertex *vs = nullptr, *ve = nullptr;
            e->GetVertices(vs, ve);
            const double loose = std::max({near, 2e-3, 4 * (vs ? double(vs->GetTolerance()) : 0), 4 * (ve ? double(ve->GetTolerance()) : 0)});
            if (a && len(*a - r.a) <= loose && len(*b - r.b) <= loose) {
            for (const SmPoint3d& p : rim) {
                if (&p == a || &p == b || len(p - *a) < 1e-9 || len(p - *b) < 1e-9 || !box.ContainsPoint3d(p, on)) continue;
                SmBoolean yes = FALSE;
                double t = 0, d = 0;
                if (r.c->DropPoint(iv, p, nullptr, on, nullptr, yes, t, d) == SM_SUCCESS && yes && d <= on) out.push_back({p, t});
            }
            std::sort(out.begin(), out.end(), [&](const Pt& x, const Pt& y) { return (x.t - y.t) * way < 0; });
            out.erase(std::unique(out.begin(), out.end(), [](const Pt& x, const Pt& y) { return len(x.p - y.p) < 1e-9; }), out.end());
            out.insert(out.begin(), Pt{*a, r.t0});
            out.push_back({*b, r.t1});
            return out;
            }
        }
        // its own: halved until each piece bends little enough
        out.push_back({SmPoint3d(r.a.x, r.a.y, r.a.z), r.t0});
        std::function<void(double, SmVector3d, double, SmVector3d, int)> split = [&](double a, SmVector3d pa, double b, SmVector3d pb, int depth) {
            const double m = (a + b) / 2;
            const SmVector3d pm = at(r.c, m), chord = pb - pa, q1 = at(r.c, (a + m) / 2), q2 = at(r.c, (m + b) / 2);
            const double L = len(chord);
            const auto off = [&](const SmVector3d& q) { return L > 1e-12 ? len(cross(q - pa, chord)) / L : len(q - pa); };
            const double bow = std::max({off(pm), off(q1), off(q2)}), turn = L > 1e-12 ? 4 * std::atan2(2 * bow, L) : 4;
            if (depth < 12 && (depth < 1 || bow > tol || turn > 1.5 * ang)) { split(a, pa, m, pm, depth + 1); split(m, pm, b, pb, depth + 1); }
            else out.push_back({SmPoint3d(pb.x, pb.y, pb.z), b});
        };
        split(r.t0, r.a, r.t1, r.b, 0);
        return out;
    }
};
/** a face's triangles made afresh from the points along its edges (facemesh.h); false when its outline can't be had whole */
bool append_remeshed(MeshOut& o, const SmFace* f, EdgePoints& ep, double tol, double ang) {
    const SmSurface* s = f->GetSurface();
    const bool level = s->IsPlanar();  // (asked once: on a thread's flank it goes over 20,000 control points)
    std::vector<SmPoint3d> pts;
    std::vector<SmPoint2d> uvs;
    std::map<std::pair<const void*, size_t>, int> ids;  // a corner of the face by its vertex, a point along an edge by its number there
    std::vector<std::vector<wlm::Node>> loops;
    SmTArray<SmLoop*> ls;
    f->GetLoops(ls);
    double turn = 0;  // steps along a pole
    const auto node = [&](const void* whose, size_t k, const SmPoint3d& p, const SmPoint2d& uv) {
        auto it = ids.find({whose, k});
        if (it == ids.end()) { it = ids.emplace(std::make_pair(whose, k), int(pts.size())).first; pts.push_back(p); uvs.push_back(uv); }
        return wlm::Node{uv.x, uv.y, it->second};
    };
    // An edge's curve in the parameter plane says about where a point of the edge is there (which end of a seam, which way
    // round a pole); how far along can be out by half a millimetre on an imported face. From there to the point itself.
    const SmExtent2d all = s->GetNaturalUVDomain();
    const auto settle = [&](const SmPoint2d& from, const SmPoint3d& p) {
        if (level) return from;
        SmPoint2d uv = from;
        for (int k = 0; k < 12; ++k) {
            SmPoint3d q; SmVector3d du, dv;
            if (s->Evaluate1stDerivatives(uv, TRUE, TRUE, q, du, dv) != SM_SUCCESS) return from;
            const SmVector3d d = p - q;
            const double uu = dot(du, du), vv = dot(dv, dv), uvd = dot(du, dv), bu = dot(d, du), bv = dot(d, dv), det = uu * vv - uvd * uvd;
            double x = 0, y = 0;
            if (det > 1e-10 * uu * vv && det > 0) { x = (bu * vv - bv * uvd) / det; y = (bv * uu - bu * uvd) / det; }
            else if (vv > uu && vv > 0) y = bv / vv;
            else if (uu > 0) x = bu / uu;
            const SmPoint2d to(std::min(all.GetMax().x, std::max(all.GetMin().x, uv.x + x)), std::min(all.GetMax().y, std::max(all.GetMin().y, uv.y + y)));
            const double moved = std::fabs(to.x - uv.x) * std::sqrt(uu) + std::fabs(to.y - uv.y) * std::sqrt(vv);
            uv = to;
            if (moved < 1e-7) break;
        }
        // (a start that led elsewhere: a seam's other end, over a pole)
        const double w = all.GetMax().x - all.GetMin().x, h = all.GetMax().y - all.GetMin().y;
        SmPoint3d q0, q1;
        if (s->EvaluatePoint(from, q0) != SM_SUCCESS || s->EvaluatePoint(uv, q1) != SM_SUCCESS || len(q1 - p) > len(q0 - p)) return from;
        return std::fabs(uv.x - from.x) > 0.3 * w || std::fabs(uv.y - from.y) > 0.3 * h ? from : uv;
    };
    // An edge that runs into a pole (a cone's tip, a turned part's end) comes to it at an angle; which angle the pole itself
    // is at says nothing — a hair to one side of it, it can be any. It's the angle the edge has just short of it.
    const auto into_pole = [&](const SmBSplineCurve* c, const SmCurve* e, double t, double next, SmPoint2d& uv) {
        SmPoint3d q; SmVector3d du, dv;
        if (level || s->Evaluate1stDerivatives(uv, TRUE, TRUE, q, du, dv) != SM_SUCCESS) return;
        const bool pu = len(du) * (all.GetMax().x - all.GetMin().x) < 1e-3, pv = len(dv) * (all.GetMax().y - all.GetMin().y) < 1e-3;
        if (pu == pv) return;
        SmPoint3d w, p;
        const double near = t + 0.02 * (next - t);
        if (c->EvaluatePoint(near, w) != SM_SUCCESS || e->EvaluatePoint(near, p) != SM_SUCCESS) return;
        const SmPoint2d by = settle(SmPoint2d(w.x, w.y), p);
        (pu ? uv.x : uv.y) = pu ? by.x : by.y;
    };
    const SmExtent2d box = f->GetUVDomain();
    const auto plan = [&](const SmExtent2d& over) {
        if (level) return GridPlan();
        const SmBSplineSurface* bs = dynamic_cast<const SmBSplineSurface*>(s);
        const ULONG su = bs ? knot_spans(bs, SM_SP_U, over.GetMin().x, over.GetMax().x) : 1, sv = bs ? knot_spans(bs, SM_SP_V, over.GetMin().y, over.GetMax().y) : 1;
        GridPlan g = plan_grid(s, over, su, sv, tol, ang);
        const double want = g.nu * g.nv; if (want > 250000) { const double k = std::sqrt(250000 / want); g.nu *= k; g.nv *= k; }
        return g;
    };
    { const GridPlan g = plan(box); turn = std::max({g.nu, g.nv, 8.0}); }
    for (ULONG li = 0; li < ls.GetSize(); ++li) {
        SmTArray<SmEdgeuse*> es;
        ls[li]->GetEdgeuses(es);
        if (!es.GetSize()) continue;  // (a point the face is touched at: no outline)
        std::vector<wlm::Node> l;
        std::vector<std::pair<SmPoint2d, SmPoint2d>> ends;
        std::vector<size_t> starts;
        for (ULONG k = 0; k < es.GetSize(); ++k) {
            const SmEdge* e = es[k]->GetEdge();
            SmBSplineCurve* c = es[k]->GetUVTrimCurve();
            if (!c && (es[k]->GetOrCreateUVTrimCurve(c) != SM_SUCCESS || !c)) return false;
            const EdgeRun r = edge_run(e);
            if (len(r.a - r.b) < 1e-9 && e->GetCurve()->IsDegenerate()) continue;  // (over a pole: bridged below)
            const std::vector<EdgePoints::Pt>& run = ep.along(e);
            const size_t n = run.size();
            if (n < 2) return false;
            SmVertex *vs = nullptr, *ve = nullptr;
            e->GetVertices(vs, ve);
            const bool back = es[k]->GetOrientation() != SM_OT_SAME;
            const size_t from = l.size();
            SmPoint2d a, z;
            for (size_t i = 0; i < n; ++i) {
                const size_t j = back ? n - 1 - i : i;
                SmPoint3d q;
                if (c->EvaluatePoint(run[j].t, q) != SM_SUCCESS) return false;
                SmPoint2d uv = settle(SmPoint2d(q.x, q.y), run[j].p);
                if (i == 0 || i + 1 == n) into_pole(c, e->GetCurve(), run[j].t, run[i ? (back ? j + 1 : j - 1) : (back ? j - 1 : j + 1)].t, uv);
                if (i == 0) a = uv;
                if (i + 1 == n) { z = uv; break; }  // (the next edge's first)
                l.push_back(j == 0 && vs ? node(vs, 0, run[j].p, uv) : j + 1 == n && ve ? node(ve, 0, run[j].p, uv) : node(e, j, run[j].p, uv));
            }
            starts.push_back(from); ends.push_back({a, z});
        }
        if (l.size() < 2) return false;
        // where one edge ends in the parameter plane isn't where the next begins: over a pole (one point in space, a line there)
        std::vector<wlm::Node> whole;
        for (size_t k = 0; k < starts.size(); ++k) {
            const size_t to = k + 1 < starts.size() ? starts[k + 1] : l.size(), nx = (k + 1) % starts.size();
            whole.insert(whole.end(), l.begin() + starts[k], l.begin() + to);
            const SmPoint2d z = ends[k].second, a = ends[nx].first;
            const double du = std::fabs(z.x - a.x) / std::max(1e-12, box.GetMax().x - box.GetMin().x), dv = std::fabs(z.y - a.y) / std::max(1e-12, box.GetMax().y - box.GetMin().y);
            // (no poles on a flat side; and never more than once across: beside a sliver's width a rounding error is a long way,
            // and one took 2.7 GB of points to cross)
            if (level || std::max(du, dv) < 1e-6) continue;
            const int p = l[starts[nx]].p, n = std::max(1, int(std::ceil(turn * std::min(1.0, std::max(du, dv)))));
            for (int i = 0; i < n; ++i) whole.push_back({z.x + (a.x - z.x) * i / n, z.y + (a.y - z.y) * i / n, p});
        }
        loops.push_back(std::move(whole));
    }
    if (loops.empty()) return false;
    // (as close as the surface asks where the face is: the box a face is kept with can be its whole surface's, and the steps for
    // all of a ball of 460 mm, laid over a strip of it 14 mm long, made 28,000 triangles of 10)
    SmExtent2d on(SmPoint2d(loops[0][0].u, loops[0][0].v));
    for (const auto& l : loops) for (const wlm::Node& q : l) on.AddPoint2d(SmPoint2d(q.u, q.v));
    // (and no closer than half of what its own edges are off it by, as an imported face's can be: points nearer to them than that
    // stand beside the edge like a step, and the triangles between with them)
    double stray = 0;
    if (!level) for (size_t i = 0; i < pts.size(); ++i) { SmPoint3d q; if (s->EvaluatePoint(uvs[i], q) == SM_SUCCESS) stray = std::max(stray, len(q - pts[i])); }
    tol = std::max(tol, stray / 2);
    const GridPlan g = on.GetMax().x > on.GetMin().x && on.GetMax().y > on.GetMin().y ? plan(on) : GridPlan();
    std::vector<int> tris;
    if (!wlm::triangulate(s, loops, level ? 0 : int(std::ceil(g.nu)), level ? 0 : int(std::ceil(g.nv)), tol, pts, uvs, tris)) return false;
    // out of the material: turned round where the surface's own normal points in
    const double sense = face_sense(f);
    std::vector<SmVector3d> ns(pts.size(), SmVector3d(0, 0, 0)), by(pts.size(), SmVector3d(0, 0, 0));
    for (size_t i = 0; i < pts.size(); ++i) {
        SmPoint3d p; SmVector3d du, dv;
        if (s->Evaluate1stDerivatives(uvs[i], TRUE, TRUE, p, du, dv) != SM_SUCCESS) continue;
        const SmVector3d c = cross(du, dv); const double L = len(c);
        if (L > 1e-9 * std::max(1.0, len(du) * len(dv))) ns[i] = SmVector3d(c.x / L, c.y / L, c.z / L);
    }
    double good = 0, wrong = 0;
    for (size_t t = 0; t + 2 < tris.size(); t += 3) {
        const SmVector3d a = cross(pts[tris[t + 1]] - pts[tris[t]], pts[tris[t + 2]] - pts[tris[t]]), m = ns[tris[t]] + ns[tris[t + 1]] + ns[tris[t + 2]];
        (dot(a, m) >= 0 ? good : wrong) += len(a);
        for (int k = 0; k < 3; ++k) by[tris[t + k]] += a;
    }
    if (wrong > 0.02 * (good + wrong)) return false;
    const uint32_t base = o.V.size() / 3;
    for (size_t i = 0; i < pts.size(); ++i) {
        const SmVector3d n = len(ns[i]) > 0.5 ? ns[i] : unit(by[i]);
        o.V.insert(o.V.end(), {float(pts[i].x), float(pts[i].y), float(pts[i].z)});
        o.N.insert(o.N.end(), {float(n.x * sense), float(n.y * sense), float(n.z * sense)});
    }
    for (size_t t = 0; t + 2 < tris.size(); t += 3) {
        const uint32_t a = base + tris[t], b = base + tris[t + 1], c = base + tris[t + 2];
        if (sense > 0) o.T.insert(o.T.end(), {a, b, c}); else o.T.insert(o.T.end(), {a, c, b});
    }
    return true;
}
/** the faces of a tessellation with triangles the wrong way round or none, made afresh: which[i] set when faces[i] was */
struct Repairs {
    std::vector<char> bad;
    EdgePoints ep;
    double tol = 0.01, ang = 0.2;
    /** `by`: each face's polyfaces; `faces`: the faces of the Brep that was tessellated */
    void look(const std::vector<std::vector<SmPolyFace*>>& by, const std::vector<const SmFace*>& faces, const SmTessellationParams& p) {
        tol = p.dChordHeightTol > 0 ? p.dChordHeightTol : 0.01;
        ang = p.dSurfaceAngleTolDeg > 0 ? p.dSurfaceAngleTolDeg * M_PI / 180 : 0.2;
        bad.assign(faces.size(), 0);
        bool any = false;
        for (size_t i = 0; i < faces.size(); ++i) if (faces[i] && folded_share(by[i], faces[i], tol) > 1e-3) { bad[i] = 1; any = true; }
        ep.tol = tol; ep.ang = ang;
        if (any) for (size_t i = 0; i < faces.size(); ++i) if (faces[i] && !bad[i]) ep.add(faces[i], by[i]);
    }
};
/**
 * One face into the mesh: SMLib's triangles, or made afresh where those are wrong. `was`: the face this one is a copy of. A
 * copy doesn't know which side of it the material was on (a sheet by itself has none), and its triangles come facing the way
 * the surface does; where that was into the material, as it is on the wall of a bore, they're turned over.
 */
void append_face(MeshOut& o, const std::vector<SmPolyFace*>& pfs, const SmFace* f, size_t i, Repairs& r, const SmFace* was = nullptr) {
    const size_t v0 = o.N.size(), t0 = o.T.size();
    const bool bad = i < r.bad.size() && r.bad[i];
    if (!bad || !append_remeshed(o, f, r.ep, r.tol, r.ang)) { append_polyfaces(o, pfs, f); if (bad) o.wrong.push_back(uint32_t(i)); }
    if (!was || face_sense(was) == face_sense(f)) return;
    for (size_t k = v0; k < o.N.size(); ++k) o.N[k] = -o.N[k];
    for (size_t t = t0; t + 2 < o.T.size(); t += 3) std::swap(o.T[t + 1], o.T[t + 2]);
}
}  // namespace
