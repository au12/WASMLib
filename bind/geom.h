// Geometry helpers shared by the object layer and the STEP writer.
#pragma once
#include "wl.h"

#include <SmCurve.h>
#include <SmEdge.h>
#include <SmFace.h>
#include <SmFaceuse.h>
#include <SmRegion.h>
#include <SmShell.h>
#include <SmSurface.h>
#include <SmVertex.h>

#include <cmath>
#include <utility>

namespace wlg {

inline double dot(const SmVector3d& a, const SmVector3d& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double len(const SmVector3d& a) { return std::sqrt(dot(a, a)); }
inline SmVector3d unit(const SmVector3d& a, const SmVector3d& fallback = SmVector3d(0, 0, 1)) {
    const double l = len(a);
    return (!std::isfinite(l) || l <= 1e-300) ? fallback : SmVector3d(a.x / l, a.y / l, a.z / l);
}
inline SmVector3d cross(const SmVector3d& a, const SmVector3d& b) {
    return SmVector3d(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
inline SmVector3d perp(const SmVector3d& d) {
    return unit(cross(d, std::fabs(d.z) < 0.9 ? SmVector3d(0, 0, 1) : SmVector3d(1, 0, 0)));
}
// ---------------------------------------------------------------- faces: which way is out
/** +1 when the surface's normal points out of the material, -1 when it points in (SmPyLib's rule: the upward
 *  faceuse — the side the surface normal points to — belongs to the infinite region, or to a void) */
inline double face_sense(const SmFace* f) {
    const SmBrep* b = f->GetBrep();
    const SmFaceuse* up = f->GetUpwardFaceuse();
    if (!b || !up || !up->GetShell()) return 1.0;
    // the surface's normal points outward when it points into the infinite region — or into a void inside the solid
    const SmRegion* r = up->GetShell()->GetRegion();
    return r == b->GetInfiniteRegion() || (r && r->IsVoid() == TRUE) ? 1.0 : -1.0;
}
/** a place on a surface by its two numbers, kept within it: the nearest place to a point on its rim can come out a hair past the end */
inline SmPoint2d in_domain(const SmSurface* s, const SmPoint2d& q) {
    const SmExtent2d d = s->GetNaturalUVDomain();
    return SmPoint2d(std::min(std::max(q.x, d.GetMin().x), d.GetMax().x), std::min(std::max(q.y, d.GetMin().y), d.GetMax().y));
}
/** is p at a cone's tip or a ball's pole, where the surface has no way round and its normal could be anything? */
inline bool at_a_tip(const SmSurface* s, const SmVector3d& p) {
    if (s->GetType() == SmPlane_TYPE) return false;
    SmPoint3d q;
    SmTArray<SmPoint2d> uvs;
    double d = 0;
    SmVector3d o, du, dv;
    if (SmApiSurfaceClosestPoint(s, p, q, uvs, d) != SM_SUCCESS || !uvs.GetSize()) return true;
    if (SmApiEvaluateSurfaceDerivatives(s, in_domain(s, uvs[0]), o, du, dv) != SM_SUCCESS) return true;
    const SmExtent2d D = s->GetNaturalUVDomain();
    const double a = len(du) * (D.GetMax().x - D.GetMin().x), b = len(dv) * (D.GetMax().y - D.GetMin().y);
    return !(std::min(a, b) > 1e-6 * std::max(a, b)) || !(len(cross(du, dv)) > 1e-6 * len(du) * len(dv));
}
/** a point on the face: one inside it, or — for a sliver SMLib can't find a point inside (a triangle a tenth of a
 *  millimetre long) — the middle of its corners, which on a flat or nearly flat sliver lies on it. Never a cone's tip,
 *  which SMLib gives for a face that comes to one: which way the face looks can't be told there, and a STEP file had the
 *  cone inside out (up to v0.27) */
inline SmVector3d face_point(const SmFace* f) {
    SmVector3d q;
    const bool found = SmApiFaceInternalPoint(f, q) == SM_SUCCESS;
    if (found && !at_a_tip(f->GetSurface(), q)) return q;
    SmTArray<SmEdge*> es;
    f->GetEdges(es);
    if (found) {
        // (halfway along one of its edges is as good)
        for (ULONG i = 0; i < es.GetSize(); ++i) {
            if (!es[i]->GetCurve()) continue;
            SmPoint3d m;
            if (es[i]->GetCurve()->EvaluatePoint(es[i]->GetInterval().Evaluate(0.5), m) == SM_SUCCESS && !at_a_tip(f->GetSurface(), m)) return m;
        }
        return q;
    }
    SmVector3d s(0, 0, 0);
    int n = 0;
    for (ULONG i = 0; i < es.GetSize(); ++i) {
        SmVertex *a = nullptr, *b = nullptr;
        es[i]->GetVertices(a, b);
        for (const SmVertex* v : {a, b}) if (v) { const SmVector3d p = v->GetPoint(); s.x += p.x; s.y += p.y; s.z += p.z; n++; }
    }
    if (!n) wl::check(SM_ERR, "SmApiFaceInternalPoint");
    return SmVector3d(s.x / n, s.y / n, s.z / n);
}
/** the outward normal at the face point nearest p */
inline SmVector3d face_normal_near(const SmFace* f, const SmVector3d& p, SmVector3d* where = nullptr) {
    const SmSurface* s = f->GetSurface();
    SmPoint3d q;
    SmTArray<SmPoint2d> uvs;
    double d = 0;
    wl::check(SmApiSurfaceClosestPoint(s, p, q, uvs, d), "SmApiSurfaceClosestPoint");
    SmVector3d n;
    wl::check(SmApiEvaluateSurfaceNormal(s, in_domain(s, uvs[0]), n), "SmApiEvaluateSurfaceNormal");
    if (where) *where = q;
    n = unit(n);
    const double k = face_sense(f);
    return SmVector3d(n.x * k, n.y * k, n.z * k);
}

// ---------------------------------------------------------------- edges: arc length
/** an edge as a stretch of its curve: parameters run t0 → t1 from the start vertex to the end vertex */
struct EdgeRun {
    const SmCurve* c = nullptr;
    double t0 = 0, t1 = 1;
    SmVector3d a, b;
};
inline SmVector3d at(const SmCurve* c, double t, SmVector3d* d1 = nullptr) {
    SmVector3d pd[2];
    wl::check(c->Evaluate(t, d1 ? 1 : 0, TRUE, pd), "SmCurve::Evaluate");
    if (d1) *d1 = pd[1];
    return pd[0];
}
inline EdgeRun edge_run(const SmEdge* e) {
    EdgeRun r;
    r.c = e->GetCurve();
    // (sewing leaves one now and then in a body that didn't close: read through, it stopped the kernel)
    if (!r.c) throw std::runtime_error("an edge that has no curve");
    const SmExtent1d iv = e->GetInterval();
    SmVertex *vs = nullptr, *ve = nullptr;
    e->GetVertices(vs, ve);
    r.a = vs ? vs->GetPoint() : at(r.c, iv.GetMin());
    r.b = ve ? ve->GetPoint() : at(r.c, iv.GetMax());
    r.t0 = iv.GetMin();
    r.t1 = iv.GetMax();
    // the edge may run against its curve
    const SmVector3d p0 = at(r.c, r.t0);
    SmVector3d da(p0.x - r.a.x, p0.y - r.a.y, p0.z - r.a.z), db(p0.x - r.b.x, p0.y - r.b.y, p0.z - r.b.z);
    if (vs != ve && len(db) < len(da)) std::swap(r.t0, r.t1);
    return r;
}

/** a flat, a cylinder, a cone, a ball or a ring, however SMLib holds it: a revolve's side is a surface of revolution to it, an
 *  extruded arc's a surface of extrusion, an imported one often a spline */
struct Plain {
    enum Kind { NONE, FLAT, CYLINDER, CONE, BALL, RING } kind = NONE;
    SmVector3d o, z, x;             // where, its axis (a flat's normal), and the way the surface starts round it
    double R = 0, r = 0, half = 0;  // its radius (a cone's at `o`, a ring's to the middle of the tube), the tube's, a cone's half angle (opening along z)
};
/** the shape a surface is of, by points on it: held to a ten-millionth of its size; NONE when it's none of them */
inline Plain plain_of(const SmSurface* s) {
    Plain out;
    const SmExtent2d d = s->GetNaturalUVDomain();
    const double u0 = d.GetMin().x, v0 = d.GetMin().y, w = d.GetMax().x - u0, h = d.GetMax().y - v0;
    if (!(w > 0) || !(h > 0) || !std::isfinite(w) || !std::isfinite(h)) return out;
    const int N = 8;
    SmPoint3d g[N + 1][N + 1];
    double size = 0;
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) {
        // (short of the ends, where a pole's circle is a point; the ends themselves are held to it too)
        const double a = i == 0 ? 0 : i == N ? 1 : (i + 0.07) / (N + 0.14), b = j == 0 ? 0 : j == N ? 1 : (j + 0.07) / (N + 0.14);
        if (s->EvaluatePoint(SmPoint2d(u0 + a * w, v0 + b * h), g[i][j]) != SM_SUCCESS) return out;
        size = std::max(size, len(g[i][j] - g[0][0]));
    }
    const double eps = 1e-7 * std::max(1.0, size);
    const auto all = [&](auto off) { for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) if (!(std::fabs(off(g[i][j])) < eps)) return false; return true; };
    // flat?
    {
        const SmVector3d n = cross(g[N][0] - g[0][0], g[0][N] - g[0][0]), m = cross(g[N][N] - g[0][N / 2], g[N][0] - g[0][N / 2]);
        const SmVector3d z = unit(len(n) > len(m) ? n : m);
        if (std::max(len(n), len(m)) > 1e-12 * size * size && all([&](const SmPoint3d& p) { return dot(p - g[0][0], z); })) {
            out.kind = Plain::FLAT; out.o = g[0][0]; out.z = z; out.x = perp(z);
            return out;
        }
    }
    // a circle through three points: its middle, and the way it faces
    const auto round = [&](const SmPoint3d& a, const SmPoint3d& b, const SmPoint3d& c, SmPoint3d& mid, SmVector3d& n) {
        const SmVector3d p = b - a, q = c - a, m = cross(p, q);
        const double mm = dot(m, m);
        if (!(mm > 1e-14 * dot(p, p) * dot(q, q))) return false;
        mid = a + cross(m, p) * (dot(q, q) / (2 * mm)) + cross(q, m) * (dot(p, p) / (2 * mm));
        n = unit(m);
        return true;
    };
    // turned about an axis: lines of it along one parameter are circles round it
    for (int way = 0; way < 2 && out.kind == Plain::NONE; ++way) {
        const auto P = [&](int along, int turn) -> const SmPoint3d& { return way ? g[along][turn] : g[turn][along]; };
        SmPoint3d c0; SmVector3d z(0, 0, 0);
        double wide = 0; bool ok = true;
        for (int j = 0; j <= N && ok; ++j) {
            if (len(P(j, 0) - P(j, 3)) < 1e-3 * size && len(P(j, 0) - P(j, N)) < 1e-3 * size) continue;  // (a pole, or next to one)
            SmPoint3d c; SmVector3d n;
            if (!round(P(j, 1), P(j, 3), P(j, 6), c, n)) { ok = false; break; }
            const double r = len(P(j, 1) - c);
            for (int i = 0; i <= N && ok; ++i) ok = std::fabs(len(P(j, i) - c) - r) < eps && std::fabs(dot(P(j, i) - c, n)) < eps;
            if (ok && wide > 0) ok = len(cross(n, z)) < 4 * eps * (1 / r + 1 / wide) && len(cross(c - c0, z)) < 4 * eps * (1 + len(c - c0) / wide);
            if (r > wide) { wide = r; z = n; c0 = c; }
        }
        if (!ok || !(wide > 0)) continue;
        // the outline that's turned: how far along the axis, how far from it
        double H[N + 1], Q[N + 1]; SmVector3d x(0, 0, 0); double far = 0;
        for (int j = 0; j <= N; ++j) {
            const SmVector3d e = P(j, 0) - c0; H[j] = dot(e, z);
            const SmVector3d f = e - z * H[j]; Q[j] = len(f);
            if (Q[j] > far) { far = Q[j]; x = unit(f); }
        }
        const double dh = H[N] - H[0], dq = Q[N] - Q[0], l = std::hypot(dh, dq);
        bool straight = l > eps;
        for (int j = 0; j <= N && straight; ++j) straight = std::fabs((H[j] - H[0]) * dq - (Q[j] - Q[0]) * dh) / l < eps;
        if (straight) {
            if (std::fabs(dq) < eps) { out.kind = Plain::CYLINDER; out.o = c0; out.z = z; out.x = x; out.R = Q[0]; }
            else if (std::fabs(dh) > eps) {
                out.kind = Plain::CONE; out.x = x;
                out.z = dq / dh > 0 ? z : z * -1.0; out.half = std::atan(std::fabs(dq / dh));
                out.o = c0; out.R = Q[0] - H[0] * dq / dh;
                if (out.R < 0) out.kind = Plain::NONE;  // (`c0` is on the outline's own stretch: can't be)
            }
        } else {
            // round itself: about a middle on the axis (a ball) or off it (a ring)
            SmPoint3d m; SmVector3d n;
            const auto flat = [&](int j) { return SmPoint3d(Q[j], H[j], 0); };
            if (!round(flat(1), flat(4), flat(7), m, n)) continue;
            const double r = len(flat(1) - m);
            bool arc = true;
            for (int j = 0; j <= N && arc; ++j) arc = std::fabs(len(flat(j) - m) - r) < eps;
            if (!arc) continue;
            out.o = c0 + z * m.y; out.z = z; out.x = x;
            if (std::fabs(m.x) < eps) { out.kind = Plain::BALL; out.R = r; }
            else if (m.x > r + eps) { out.kind = Plain::RING; out.R = m.x; out.r = r; }
        }
    }
    if (out.kind != Plain::NONE) return out;
    // a piece of a ball laid out some other way
    {
        const SmPoint3d &a = g[1][1], &b = g[N - 1][1], &c = g[1][N - 1], &e = g[N / 2][N / 2];
        const SmVector3d p = b - a, q = c - a, t = e - a, m = cross(p, q);
        const double k = 2 * dot(t, m);
        if (std::fabs(k) > 1e-9 * size * size * size) {
            const SmPoint3d o = a + (cross(q, t) * dot(p, p) + cross(t, p) * dot(q, q) + m * dot(t, t)) * (1 / k);
            const double r = len(a - o);
            if (all([&](const SmPoint3d& x) { return len(x - o) - r; })) { out.kind = Plain::BALL; out.o = o; out.R = r; out.z = unit(m); out.x = perp(out.z); }
        }
    }
    return out;
}

}  // namespace wlg
