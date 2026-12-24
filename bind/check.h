// Was a boolean done right? Points are taken on both bodies' faces near where they meet, and what must become of each
// is worked out from the two bodies alone, before the boolean uses them up. The result is then asked about the same
// points. A crossing SMLib missed sends its "keep" and "drop" over an edge that isn't there, and whole faces, or the whole
// part, go the wrong way without an error: that's what this is for.
#pragma once
#include "wl.h"

#include <SmAxis2Placement.h>
#include <SmBrep.h>
#include <SmCone.h>
#include <SmCylinder.h>
#include <SmExtent3d.h>
#include <SmFace.h>
#include <SmPlane.h>
#include <SmPointClass.h>
#include <SmRegion.h>
#include <SmSphere.h>
#include <SmSurface.h>
#include <SmTol.h>
#include <SmTorus.h>
#include <SmVertex.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace wlc {

enum Op { CUT, JOIN, MEET };
/** where a point must be afterwards: on the skin (0), in the material (1), out in the open (-1) */
struct Witness { SmPoint3d p; int want; };

/** a point against a body: 0 on its skin, 1 in its material, -1 outside it, 2 when SMLib can't say */
inline int side(const SmBrep* b, const SmPoint3d& p, double tol) {
    SmPointClassification c(tol);
    if (b->Point3DClassify(p, tol, TRUE, c) != SM_SUCCESS) return 2;
    switch (c.GetPointClass()) {
        case SM_PC_FACE: case SM_PC_EDGE: case SM_PC_VERTEX: return 0;
        case SM_PC_REGION: { const SmRegion* r = static_cast<const SmRegion*>(c.GetObject()); return !r ? 2 : r->IsVoid() ? -1 : 1; }
        default: return 2;
    }
}

/** up to `want` points inside a face, taken from the part of it nearest `near`; `ways`: square to the face at each */
inline void points_on(const SmFace* f, const SmExtent3d& near, int want, std::vector<SmPoint3d>& out, std::vector<SmVector3d>* ways = nullptr) {
    const SmSurface* s = f->GetSurface();
    if (!s) return;
    const SmExtent2d d = f->GetUVDomain();
    double u0 = d.GetMin().x, u1 = d.GetMax().x, v0 = d.GetMin().y, v1 = d.GetMax().y;
    // on a big flat face, only the piece of it by the other body
    if (s->IsPlanar()) {
        double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
        bool ok = true;
        for (int i = 0; i < 8 && ok; ++i) {
            const SmPoint3d c((i & 1 ? near.GetMax() : near.GetMin()).x, (i & 2 ? near.GetMax() : near.GetMin()).y, (i & 4 ? near.GetMax() : near.GetMin()).z);
            SmPoint3d q; SmTArray<SmPoint2d> uvs; double g = 0;
            ok = SmApiSurfaceClosestPoint(s, c, q, uvs, g) == SM_SUCCESS && uvs.GetSize() > 0;
            if (ok) { a0 = std::min(a0, uvs[0].x); a1 = std::max(a1, uvs[0].x); b0 = std::min(b0, uvs[0].y); b1 = std::max(b1, uvs[0].y); }
        }
        if (ok) {
            const double mu = 0.02 * (a1 - a0), mv = 0.02 * (b1 - b0);
            const double x0 = std::max(u0, a0 - mu), x1 = std::min(u1, a1 + mu), y0 = std::max(v0, b0 - mv), y1 = std::min(v1, b1 + mv);
            if (x1 > x0 && y1 > y0) { u0 = x0; u1 = x1; v0 = y0; v1 = y1; }
        }
    }
    // spread evenly without lining up with anything (the R2 sequence)
    const int most = 4 * want;
    double x = 0.5, y = 0.5;
    int got = 0;
    for (int i = 0; i < most && got < want; ++i) {
        const SmPoint2d uv(u0 + x * (u1 - u0), v0 + y * (v1 - v0));
        x += 0.7548776662466927; x -= std::floor(x);
        y += 0.5698402909980532; y -= std::floor(y);
        SmPointClassification c(SmTol::GetZoneTol3d(f));
        if (f->PointClassify(uv, SmTol::GetZoneTol3d(f), FALSE, TRUE, c) != SM_SUCCESS || c.GetPointClass() != SM_PC_FACE) continue;
        SmPoint3d p;
        if (s->EvaluatePoint(uv, p) != SM_SUCCESS) continue;
        if (ways) {
            SmVector3d d[4], n(0, 0, 0);
            if (s->Evaluate(uv, 1, 1, TRUE, TRUE, TRUE, d) == SM_SUCCESS) { n = d[2] * d[1]; if (n.Unitize() != SM_SUCCESS) n = SmVector3d(0, 0, 0); }
            ways->push_back(n);
        }
        out.push_back(p);
        ++got;
    }
}

/** what must become of points on the bodies' faces (up to `per` on a face), once the `b`s are cut from, joined to or met with
 *  the `a`s (which are joined first, as the `b`s are). A point closer to another body's skin than `clear` says nothing either
 *  way: the places a little in from it and a little out are asked instead (a part joined to a copy of itself a hair away had
 *  no point that did say, and a hole of its was filled in without a word). No more than about `most` in all: on a part of
 *  thousands of faces, some of them are asked. */
inline std::vector<Witness> witnesses(const std::vector<const SmBrep*>& a, const std::vector<const SmBrep*>& b, Op op, int per = 4, double clear = 1e-3, int most = 150) {
    std::vector<Witness> w;
    std::vector<const SmBrep*> all(a);
    all.insert(all.end(), b.begin(), b.end());
    const size_t n = all.size(), na = a.size();
    std::vector<SmExtent3d> box(n);
    for (size_t i = 0; i < n; ++i) all[i]->CalculateBoundingBox(box[i]);
    const auto outside = [&](size_t j, const SmPoint3d& p) { const SmPoint3d lo = box[j].GetMin(), hi = box[j].GetMax(); return p.x < lo.x - clear || p.x > hi.x + clear || p.y < lo.y - clear || p.y > hi.y + clear || p.z < lo.z - clear || p.z > hi.z + clear; };
    std::vector<SmPoint3d> ps;
    std::vector<SmVector3d> ns;
    ULONG faces = 0;
    for (size_t k = 0; k < n; ++k) { SmTArray<SmFace*> fs; all[k]->GetFaces(fs); faces += fs.GetSize(); }
    const ULONG every = std::max<ULONG>(1, faces / ULONG(most));
    if (faces > ULONG(most / per)) per = std::max(1, int(most / std::min<ULONG>(faces, ULONG(most))));
    for (size_t k = 0; k < n; ++k) {
        SmTArray<SmFace*> fs;
        all[k]->GetFaces(fs);
        int far = 0;
        // (a small body's faces are all asked, whatever the other's size)
        const ULONG step = fs.GetSize() < 20 ? 1 : every;
        for (ULONG i = 0; i < fs.GetSize(); i += step) {
            SmExtent3d fb;
            if (fs[i]->CalculateBoundingBox(fb) != SM_SUCCESS) continue;
            // (looked at by the one of the others it comes nearest to the middle of)
            size_t by = n; double nearest = 1e300;
            for (size_t j = 0; j < n; ++j) if (j != k && !fb.AreDisjoint(box[j], clear)) {
                const SmPoint3d p = fb.GetMin(), q = fb.GetMax(), c = box[j].GetMin(), d = box[j].GetMax();
                const double e = std::fabs(p.x + q.x - c.x - d.x) + std::fabs(p.y + q.y - c.y - d.y) + std::fabs(p.z + q.z - c.z - d.z);
                if (e < nearest) { nearest = e; by = j; }
            }
            // faces no other body comes near stay as they are: a few of them are asked all the same, in case everything went
            if (by == n && far++ >= 2) continue;
            ps.clear(); ns.clear();
            points_on(fs[i], by == n ? box[k] : box[by], by == n ? 1 : per, ps, &ns);
            const double off = std::min(0.5, std::max(10 * clear, 2e-3 * box[k].GetMin().DistanceBetween(box[k].GetMax())));
            for (size_t at_ = 0; at_ < ps.size(); ++at_) {
                const SmPoint3d& p = ps[at_];
                bool inA = false, inB = false, says = true;
                for (size_t j = 0; j < n && says; ++j) {
                    if (j == k || outside(j, p)) continue;
                    const int at = side(all[j], p, clear);
                    if (at != 1 && at != -1) says = false;
                    else if (at > 0) (j < na ? inA : inB) = true;
                }
                if (!says) {
                    for (const double h : {off, -off}) {
                        if (ns[at_].Length() < 0.5) break;
                        const SmPoint3d q = p + ns[at_] * h;
                        bool in[2] = {false, false}, sure = true;
                        for (size_t j = 0; j < n && sure; ++j) {
                            if (outside(j, q)) continue;
                            const int at = side(all[j], q, clear);
                            if (at != 1 && at != -1) sure = false;
                            else if (at > 0) in[j < na ? 0 : 1] = true;
                        }
                        if (sure) w.push_back({q, (op == JOIN ? in[0] || in[1] : op == MEET ? in[0] && in[1] : in[0] && !in[1]) ? 1 : -1});
                    }
                    continue;
                }
                const bool mine = k < na, deep = mine ? inA : inB, other = mine ? inB : inA;  // (deep: inside another of its own side)
                int want;
                if (op == JOIN) want = deep || other ? 1 : 0;
                else if (op == MEET) want = !other ? -1 : deep ? 1 : 0;
                else want = mine ? (other ? -1 : deep ? 1 : 0) : (deep || !other ? -1 : 0);
                w.push_back({p, want});
            }
        }
    }
    return w;
}

/** how many of the points aren't where they must be in the result (null: nothing left) */
inline int wrong(const SmBrep* r, const std::vector<Witness>& w, double tol = 1e-4) {
    int n = 0;
    for (const Witness& x : w) { const int at = r ? side(r, x.p, tol) : -1; if (at != 2 && at != x.want) ++n; }
    return n;
}

/**
 * Two bodies with something of theirs all but in line: a flat side a few thousandths of a millimetre off the other's, a
 * round one's axis or its far side that near a flat side or a corner, two flat sides a hair out of parallel. The smallest
 * such distance between `least` and `most`, or 0. It's where SMLib's booleans can go wrong without a word (a face is on both
 * sides of what it takes for one thing), so it's where the result is looked at. Only what lies by the other body counts.
 * `by`: the way to move `b` so that everything under 0.00005 mm out of line lines up, and what's in line stays so (nothing
 * when one move won't do both).
 */
struct Hair { double d = 0; SmVector3d by{0, 0, 0}; };
inline Hair hair_apart(const SmBrep* a, const SmBrep* b, double least = 2e-8, double most = 0.0075) {
    struct Round { SmVector3d c, z; double r = 0, R = 0; int k = 0; };  // k: 0 a cylinder, 1 a cone (its axis), 2 a ball, 3 a ring
    struct Flat { SmVector3d n; double at; };
    struct Side { std::vector<SmVector3d> points; std::vector<Round> rounds; std::vector<Flat> flats; };
    const auto dot = [](const SmVector3d& p, const SmVector3d& q) { return p.x * q.x + p.y * q.y + p.z * q.z; };
    const auto cross = [](const SmVector3d& p, const SmVector3d& q) { return SmVector3d(p.y * q.z - p.z * q.y, p.z * q.x - p.x * q.z, p.x * q.y - p.y * q.x); };
    const auto len = [&](const SmVector3d& p) { return std::sqrt(dot(p, p)); };
    SmExtent3d box[2];
    a->CalculateBoundingBox(box[0]);
    b->CalculateBoundingBox(box[1]);
    if (box[0].AreDisjoint(box[1], most)) return {};
    Side side[2];
    std::vector<SmVector3d> dirs;
    const auto way = [&](const SmVector3d& n) { for (const SmVector3d& d : dirs) if (std::fabs(dot(d, n)) > 1 - 1e-14) return; if (dirs.size() < 32) dirs.push_back(n); };
    for (int k = 0; k < 2; ++k) {
        const SmExtent3d& other = box[1 - k];
        SmTArray<SmFace*> fs;
        (k ? b : a)->GetFaces(fs);
        const bool many = fs.GetSize() > 24;
        for (ULONG i = 0; i < fs.GetSize(); ++i) {
            SmExtent3d fb;
            if (many && fs[i]->CalculateBoundingBox(fb) == SM_SUCCESS && fb.AreDisjoint(other, most)) continue;
            const SmSurface* s = fs[i]->GetSurface();
            SmAxis2Placement pl;
            double r = 0, R = 0;
            switch (s->GetType()) {
                case SmPlane_TYPE: if (((const SmPlane*)s)->GetCanonical(pl) == SM_SUCCESS) { SmVector3d n = pl.GetZAxis(); n = n * (1 / len(n)); side[k].flats.push_back({n, dot(n, pl.GetOrigin())}); way(n); } break;
                case SmCylinder_TYPE: if (((const SmCylinder*)s)->GetCanonical(pl, r) == SM_SUCCESS) side[k].rounds.push_back({pl.GetOrigin(), pl.GetZAxis(), r, 0, 0}); break;
                case SmCone_TYPE: if (((const SmCone*)s)->GetCanonical(pl, r, R) == SM_SUCCESS) side[k].rounds.push_back({pl.GetOrigin(), pl.GetZAxis(), r, 0, std::fabs(R) < 1e-12 ? 0 : 1}); break;
                case SmSphere_TYPE: if (((const SmSphere*)s)->GetCanonical(pl, r) == SM_SUCCESS) side[k].rounds.push_back({pl.GetOrigin(), pl.GetZAxis(), r, 0, 2}); break;
                case SmTorus_TYPE: if (((const SmTorus*)s)->GetCanonical(pl, R, r) == SM_SUCCESS) side[k].rounds.push_back({pl.GetOrigin(), pl.GetZAxis(), r, R, 3}); break;
                default: break;
            }
        }
        SmTArray<SmVertex*> vs;
        (k ? b : a)->GetVertices(vs);
        const SmPoint3d lo = other.GetMin(), hi = other.GetMax();
        for (ULONG i = 0; i < vs.GetSize(); ++i) {
            const SmPoint3d p = vs[i]->GetPoint();
            if (p.x > lo.x - most && p.x < hi.x + most && p.y > lo.y - most && p.y < hi.y + most && p.z > lo.z - most && p.z < hi.z + most) side[k].points.push_back(p);
        }
        for (Round& q : side[k].rounds) {
            q.z = q.z * (1 / len(q.z));
            way(q.z);
            const SmVector3d x = cross(q.z, std::fabs(q.z.x) < 0.8 ? SmVector3d(1, 0, 0) : SmVector3d(0, 1, 0));
            way(x * (1 / len(x)));
        }
    }
    double found = most;
    // the move that lines them all up: each says how far along its own direction, one after another; the ones in line, none
    std::vector<std::pair<SmVector3d, double>> asks, base;
    bool one = true;
    const auto ask = [&](const SmVector3d& n, double d) {
        if (!one || std::fabs(d) > 5e-5) return;
        SmVector3d r = n;
        double left = d;
        for (const auto& e : base) { const double c = dot(n, e.first); r = r - e.first * c; left -= c * e.second; }
        const double l = len(r);
        if (l > 1e-3) base.push_back({r * (1 / l), left / l});
        else if (std::fabs(left) > least) one = false;
    };
    // two flat sides a hair out of parallel, near one another
    for (const Flat& p : side[0].flats) for (const Flat& q : side[1].flats) {
        const double t = len(cross(p.n, q.n));
        if (t < 1e-9 || t > 2e-3) continue;
        const double off = std::fabs(p.at - (dot(p.n, q.n) > 0 ? q.at : -q.at));
        if (off < 0.5 && std::max(least, off) < found) { found = std::max(least, off); one = false; }
    }
    std::vector<double> at[2];
    for (const SmVector3d& n : dirs) {
        for (int k = 0; k < 2; ++k) {
            at[k].clear();
            for (const SmVector3d& p : side[k].points) at[k].push_back(dot(p, n));
            for (const Flat& f : side[k].flats) { const double c = dot(f.n, n); if (std::fabs(c) > 1 - 1e-13) at[k].push_back(c > 0 ? f.at : -f.at); }
            for (const Round& q : side[k].rounds) {
                const double c = std::fabs(dot(q.z, n)), o = dot(q.c, n);
                const auto both = [&](double d) { at[k].push_back(o - d); at[k].push_back(o + d); };
                if (q.k == 2) { at[k].push_back(o); both(q.r); }
                else if (c < 1e-6) { at[k].push_back(o); if (q.k == 0) both(q.r); else if (q.k == 3) { both(q.R + q.r); both(std::fabs(q.R - q.r)); } }
                else if (q.k == 3 && c > 1 - 1e-12) { at[k].push_back(o); both(q.r); }
            }
            std::sort(at[k].begin(), at[k].end());
        }
        for (size_t i = 0, j = 0; i < at[0].size() && j < at[1].size();) {
            const double d = at[0][i] - at[1][j];
            if (std::fabs(d) > least && std::fabs(d) < found) found = std::fabs(d);
            if (std::fabs(d) < 5e-5 && (asks.empty() || len(asks.back().first - n) > 0 || std::fabs(asks.back().second - d) > least)) asks.push_back({n, d});
            // (on past runs of the same level on both sides, whichever is behind)
            if (d < 0) ++i; else ++j;
        }
    }
    if (!(found < most)) return {};
    // (the plainest directions first: a slanted side's share of a millionth says little about which way it lies)
    std::sort(asks.begin(), asks.end(), [](const auto& p, const auto& q) { return std::fabs(p.second) > std::fabs(q.second); });
    for (const auto& a : asks) ask(a.first, a.second);
    SmVector3d by(0, 0, 0);
    if (one) for (const auto& e : base) by += e.first * e.second;
    return Hair{found, by};
}

}  // namespace wlc
