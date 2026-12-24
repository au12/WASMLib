// Triangles for one face, from the points along its edges that the faces beside it use: for the faces SMLib's tessellator gets
// wrong. It triangulates in the surface's parameter plane as it goes, and where a loop touches itself or another, runs over a
// pole or doubles back it can fold triangles over one another, or give none at all (a flat side a cone's rim just touches came
// out 30 % too big, a ball joined to a cylinder with a tenth of its skin twice). Here the face's outline is laid out in the
// parameter plane, points are added inside it as close as the curvature asks, and the lot is triangulated with the outline as
// given (a constrained Delaunay triangulation, on whole-number coordinates so that every test in it is exact): what comes out
// covers the face once, and meets its neighbours point for point.
#pragma once
#include "geom.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <unordered_map>
#include <vector>

namespace wlm {
using namespace wlg;

/** a constrained Delaunay triangulation on a whole-number grid (coordinates within ±2^26) */
class Cdt {
public:
    struct Tri { int v[3], n[3]; };  // corners anticlockwise; n[i] is across the side opposite v[i], -1 for none
    std::vector<int64_t> X, Y;
    std::vector<Tri> T;

    Cdt() {
        const int64_t F = int64_t(1) << 28;  // three corners round everything
        X = {-F, F, 0}; Y = {-F, -F, F};
        T.push_back({{0, 1, 2}, {-1, -1, -1}});
        at = {0, 0, 0};
    }
    /** the point's number: a new one, or the one that's already there */
    int add(int64_t x, int64_t y) {
        int t = last, e = -1;
        // walk to the triangle it's in
        for (int guard = 0;; ++guard) {
            if (guard > int(T.size()) * 4 + 100) return -1;
            const Tri& q = T[t];
            int out = -1; e = -1;
            for (int k = 0; k < 3; ++k) {
                const int a = q.v[(k + 1) % 3], b = q.v[(k + 2) % 3], s = side(a, b, x, y);
                if (s < 0) { out = k; break; }
                if (s == 0) e = k;
            }
            if (out < 0) break;
            if (q.n[out] < 0) return -1;
            t = q.n[out];
        }
        for (int k = 0; k < 3; ++k) if (X[T[t].v[k]] == x && Y[T[t].v[k]] == y) { last = t; return T[t].v[k]; }
        const int p = int(X.size());
        X.push_back(x); Y.push_back(y); at.push_back(t);
        std::vector<std::pair<int, int>> todo;  // triangle, corner p's opposite side to look across
        if (e < 0) {
            const Tri q = T[t];
            const int t1 = int(T.size()), t2 = t1 + 1;
            T.push_back({}); T.push_back({});
            T[t] = {{p, q.v[1], q.v[2]}, {q.n[0], t1, t2}};
            T[t1] = {{p, q.v[2], q.v[0]}, {q.n[1], t2, t}};
            T[t2] = {{p, q.v[0], q.v[1]}, {q.n[2], t, t1}};
            relink(q.n[1], t, t1); relink(q.n[2], t, t2);
            at[q.v[0]] = t1; at[q.v[1]] = t; at[q.v[2]] = t;
            todo = {{t, 0}, {t1, 0}, {t2, 0}};
        } else {
            // on the side opposite corner e: both triangles there in two
            const Tri q = T[t];
            const int a = q.v[e], b = q.v[(e + 1) % 3], c = q.v[(e + 2) % 3], u = q.n[e];
            const bool held = isHeld(b, c);
            const int t1 = int(T.size());
            T.push_back({});
            // t: a b p, t1: a p c
            T[t] = {{a, b, p}, {-1, t1, q.n[(e + 2) % 3]}};
            T[t1] = {{a, p, c}, {-1, q.n[(e + 1) % 3], t}};
            relink(q.n[(e + 1) % 3], t, t1);
            at[a] = t; at[b] = t; at[c] = t1; at[p] = t;
            todo = {{t, 2}, {t1, 1}};
            if (u >= 0) {
                const Tri w = T[u];
                int f = 0; while (w.n[f] != t) ++f;
                const int d = w.v[f];
                const int u1 = int(T.size());
                T.push_back({});
                // w = d c b: u: d c p, u1: d p b
                T[u] = {{d, c, p}, {t1, u1, w.n[(f + 2) % 3]}};
                T[u1] = {{d, p, b}, {t, w.n[(f + 1) % 3], u}};
                relink(w.n[(f + 1) % 3], u, u1);
                T[t].n[0] = u1; T[t1].n[0] = u;
                at[d] = u; at[c] = u;
                todo.push_back({u, 2}); todo.push_back({u1, 1});
            }
            if (held) { const int k = holds[key(b, c)]; holds.erase(key(b, c)); holds[key(b, p)] += k; holds[key(p, c)] += k; }
        }
        last = t;
        while (!todo.empty()) {
            auto [s, k] = todo.back(); todo.pop_back();
            // (the corner may have moved since)
            k = corner(s, p); if (k < 0) continue;
            const int n = T[s].n[k]; if (n < 0) continue;
            const int b = T[s].v[(k + 1) % 3], c = T[s].v[(k + 2) % 3]; if (isHeld(b, c)) continue;
            int f = 0; while (T[n].n[f] != s) ++f;
            if (inCircle(T[s].v[0], T[s].v[1], T[s].v[2], T[n].v[f])) { flip(s, k); todo.push_back({s, 0}); todo.push_back({n, 0}); }
        }
        return p;
    }
    /** keep the straight line from a to b as sides of the triangulation; false when it would cross one already kept */
    bool hold(int a, int b, int depth = 0) {
        if (a == b) return true;
        if (depth > 2000) return false;
        // round a, to the triangle the line leaves through (or a side that already lies along it)
        const int64_t bx = X[b], by = Y[b];
        int t = at[a], start = t, k = corner(t, a);
        if (k < 0) return false;
        // back round to where the fan begins, in case a is on the rim
        for (int guard = 0; guard < 100000; ++guard) { const int n = T[t].n[(k + 2) % 3]; if (n < 0 || n == start) break; t = n; k = corner(t, a); }
        start = t;
        int ex = -1;
        for (int guard = 0; guard < 100000; ++guard) {
            const int p = T[t].v[(k + 1) % 3], q = T[t].v[(k + 2) % 3];
            if (p == b || q == b) { ++holds[key(a, b)]; return true; }
            const int sp = side(a, p, bx, by), sq = side(a, q, bx, by);
            if (sp == 0 && ahead(a, p, b)) { ++holds[key(a, p)]; return hold(p, b, depth + 1); }
            if (sq == 0 && ahead(a, q, b)) { ++holds[key(a, q)]; return hold(q, b, depth + 1); }
            if (sp > 0 && sq < 0) { ex = t; break; }
            const int n = T[t].n[(k + 1) % 3]; if (n < 0 || n == start) break;
            t = n; k = corner(t, a);
        }
        if (ex < 0) return false;
        // the sides it crosses
        std::vector<std::pair<int, int>> cross;
        t = ex; k = corner(t, a);
        int p = T[t].v[(k + 1) % 3], q = T[t].v[(k + 2) % 3];
        for (int guard = 0; guard < 100000; ++guard) {
            if (isHeld(p, q)) return false;
            cross.push_back({p, q});
            const int n = T[t].n[k]; if (n < 0) return false;
            int f = 0; while (T[n].n[f] != t) ++f;
            const int d = T[n].v[f];
            if (d == b) break;
            const int s = side(a, b, X[d], Y[d]);
            if (s == 0) { const bool ok = hold(a, d, depth + 1); return ok && hold(d, b, depth + 1); }
            // on through the side of n the line leaves by
            t = n;
            if (s < 0) { p = d; } else { q = d; }
            k = opposite(t, p, q);
            if (k < 0) return false;
        }
        // turn them out of the way, one after another
        size_t at0 = 0, guard = 0; std::vector<std::pair<int, int>> made;
        while (at0 < cross.size()) {
            if (++guard > 200000) return false;
            auto [u, v] = cross[at0++];
            int s = sideTri(u, v); if (s < 0) continue;
            int m = opposite(s, u, v); const int n = T[s].n[m]; if (n < 0) return false;
            int f = 0; while (T[n].n[f] != s) ++f;
            const int c = T[s].v[m], d = T[n].v[f];
            // only across a quadrilateral that bulges at both ends
            if (side(c, d, X[u], Y[u]) * side(c, d, X[v], Y[v]) >= 0) { cross.push_back({u, v}); continue; }
            flip(s, m);
            const int sc = side(a, b, X[c], Y[c]), sd = side(a, b, X[d], Y[d]);
            if (sc * sd < 0 && c != a && c != b && d != a && d != b) cross.push_back({c, d}); else made.push_back({c, d});
        }
        ++holds[key(a, b)];
        // and tidy the new sides
        for (int round = 0, moved = 1; moved && round < 50; ++round) {
            moved = 0;
            for (auto& [u, v] : made) {
                if (isHeld(u, v)) continue;
                const int s = sideTri(u, v); if (s < 0) continue;
                const int m = opposite(s, u, v), n = T[s].n[m]; if (n < 0) continue;
                int f = 0; while (T[n].n[f] != s) ++f;
                const int c = T[s].v[m], d = T[n].v[f];
                if (side(c, d, X[u], Y[u]) * side(c, d, X[v], Y[v]) < 0 && inCircle(T[s].v[0], T[s].v[1], T[s].v[2], d)) { flip(s, m); u = c; v = d; moved = 1; }
            }
        }
        return true;
    }
    bool kept(int a, int b) const { return isHeld(a, b); }
    /** which triangles are inside: across an odd number of kept lines from the outside (a line kept twice doesn't count) */
    std::vector<char> inside() const {
        std::vector<char> in(T.size(), 2);
        std::vector<int> todo;
        for (size_t t = 0; t < T.size(); ++t) for (int k = 0; k < 3; ++k) if (T[t].v[k] < 3 && in[t] == 2) { in[t] = 0; todo.push_back(int(t)); }
        while (!todo.empty()) {
            const int t = todo.back(); todo.pop_back();
            for (int k = 0; k < 3; ++k) {
                const int n = T[t].n[k]; if (n < 0 || in[n] != 2) continue;
                const auto it = holds.find(key(T[t].v[(k + 1) % 3], T[t].v[(k + 2) % 3]));
                in[n] = it != holds.end() && (it->second & 1) ? !in[t] : in[t];
                todo.push_back(n);
            }
        }
        return in;
    }

private:
    std::vector<int> at;  // a triangle each point is a corner of
    std::unordered_map<uint64_t, int> holds;
    int last = 0;

    static uint64_t key(int a, int b) { return a < b ? (uint64_t(a) << 32) | uint32_t(b) : (uint64_t(b) << 32) | uint32_t(a); }
    bool isHeld(int a, int b) const { return !holds.empty() && holds.count(key(a, b)) > 0; }
    int side(int a, int b, int64_t x, int64_t y) const {
        const int64_t d = (X[b] - X[a]) * (y - Y[a]) - (Y[b] - Y[a]) * (x - X[a]);  // (within 2^60)
        return d > 0 ? 1 : d < 0 ? -1 : 0;
    }
    bool ahead(int a, int p, int b) const { return (X[p] - X[a]) * (X[b] - X[a]) + (Y[p] - Y[a]) * (Y[b] - Y[a]) > 0; }
    bool inCircle(int a, int b, int c, int d) const {
        const __int128 ax = X[a] - X[d], ay = Y[a] - Y[d], bx = X[b] - X[d], by = Y[b] - Y[d], cx = X[c] - X[d], cy = Y[c] - Y[d];
        return (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay) + (cx * cx + cy * cy) * (ax * by - bx * ay) > 0;
    }
    int corner(int t, int v) const { for (int k = 0; k < 3; ++k) if (T[t].v[k] == v) return k; return -1; }
    int opposite(int t, int a, int b) const { for (int k = 0; k < 3; ++k) if (T[t].v[k] != a && T[t].v[k] != b) return corner(t, a) >= 0 && corner(t, b) >= 0 ? k : -1; return -1; }
    void relink(int t, int from, int to) { if (t < 0) return; for (int k = 0; k < 3; ++k) if (T[t].n[k] == from) { T[t].n[k] = to; return; } }
    /** a triangle with the side a–b, looked for round a */
    int sideTri(int a, int b) const {
        const int s = at[a]; int t = s, k = corner(t, a);
        for (int way = 0; way < 2; ++way) {
            t = s; k = corner(t, a);
            for (int g = 0; g < 100000 && t >= 0; ++g) { if (corner(t, b) >= 0) return t; t = T[t].n[(k + 1 + way) % 3]; if (t == s || t < 0) break; k = corner(t, a); }
        }
        return -1;
    }
    /** the side opposite corner k of t, turned to the other diagonal: t and its neighbour each keep corner 0 = t's old corner k */
    void flip(int t, int k) {
        const int n = T[t].n[k];
        int f = 0; while (T[n].n[f] != t) ++f;
        const int a = T[t].v[k], b = T[t].v[(k + 1) % 3], c = T[t].v[(k + 2) % 3], d = T[n].v[f];
        const int ab = T[t].n[(k + 2) % 3], ca = T[t].n[(k + 1) % 3];
        int fb = corner(n, b), fc = corner(n, c);
        const int bd = T[n].n[fc], dc = T[n].n[fb];
        T[t] = {{a, b, d}, {bd, n, ab}};
        T[n] = {{a, d, c}, {dc, ca, t}};
        relink(bd, n, t); relink(ca, t, n);
        at[a] = t; at[b] = t; at[d] = t; at[c] = n;
    }
};

/** a corner of the outline: where it is in the parameter plane, and which point in space (a seam has one point in two places) */
struct Node { double u, v; int p; };

/** the outline with a corner wherever two of its lines cross; false when none do */
inline bool part_crossings(const SmSurface* s, const std::vector<std::vector<Node>>& loops, std::vector<SmPoint3d>& pts, std::vector<SmPoint2d>& uvs, std::vector<std::vector<Node>>& out) {
    struct Line { size_t l, i; Node a, b; std::vector<std::pair<double, Node>> on; };
    std::vector<Line> lines;
    for (size_t l = 0; l < loops.size(); ++l) for (size_t i = 0; i < loops[l].size(); ++i) lines.push_back({l, i, loops[l][i], loops[l][(i + 1) % loops[l].size()], {}});
    bool any = false;
    for (size_t i = 0; i < lines.size(); ++i) for (size_t j = i + 1; j < lines.size(); ++j) {
        Line &p = lines[i], &q = lines[j];
        if (std::max(p.a.u, p.b.u) <= std::min(q.a.u, q.b.u) || std::max(q.a.u, q.b.u) <= std::min(p.a.u, p.b.u) || std::max(p.a.v, p.b.v) <= std::min(q.a.v, q.b.v) || std::max(q.a.v, q.b.v) <= std::min(p.a.v, p.b.v)) continue;
        const double pu = p.b.u - p.a.u, pv = p.b.v - p.a.v, qu = q.b.u - q.a.u, qv = q.b.v - q.a.v, d = pu * qv - pv * qu;
        if (d == 0) continue;
        const double t = ((q.a.u - p.a.u) * qv - (q.a.v - p.a.v) * qu) / d, w = ((q.a.u - p.a.u) * pv - (q.a.v - p.a.v) * pu) / d;
        if (!(t > 0 && t < 1 && w > 0 && w < 1)) continue;
        const SmPoint2d uv(p.a.u + pu * t, p.a.v + pv * t);
        SmPoint3d x;
        if (s->EvaluatePoint(uv, x) != SM_SUCCESS) return false;
        const Node n{uv.x, uv.y, int(pts.size())};
        pts.push_back(x); uvs.push_back(uv);
        p.on.push_back({t, n}); q.on.push_back({w, n});
        any = true;
    }
    if (!any) return false;
    out.assign(loops.size(), {});
    for (Line& p : lines) {
        out[p.l].push_back(p.a);
        std::sort(p.on.begin(), p.on.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        for (const auto& k : p.on) out[p.l].push_back(k.second);
    }
    return true;
}

/**
 * One face's triangles from its outline: `loops` of nodes (points numbered into `pts`, their places in the parameter plane in
 * `uvs`), points added inside on a grid of `nu` × `nv` steps across its box (0: none). New points go on the end of both;
 * triangles run anticlockwise about du × dv. Where an outline crosses itself (a ring cut by a flat side that just reaches its
 * inside is a figure of eight) the crossing is made a corner of both lines first; false when that isn't enough.
 */
inline bool triangulate(const SmSurface* s, const std::vector<std::vector<Node>>& loops, int nu, int nv, double tol, std::vector<SmPoint3d>& pts, std::vector<SmPoint2d>& uvs, std::vector<int>& tris, bool crossed = false) {
    double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300;
    for (const auto& l : loops) for (const Node& q : l) { u0 = std::min(u0, q.u); u1 = std::max(u1, q.u); v0 = std::min(v0, q.v); v1 = std::max(v1, q.v); }
    if (!(u1 > u0) || !(v1 > v0)) return false;
    // both ways to about the same scale as on the surface, so that near in the plane is near in space
    double lu = 0, lv = 0;
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) {
        SmPoint3d p; SmVector3d du, dv;
        if (s->Evaluate1stDerivatives(SmPoint2d(u0 + (u1 - u0) * (i + 0.5) / 5, v0 + (v1 - v0) * (j + 0.5) / 5), TRUE, TRUE, p, du, dv) != SM_SUCCESS) continue;
        lu += len(du) / 25; lv += len(dv) / 25;
    }
    double wu = lu * (u1 - u0), wv = lv * (v1 - v0);
    if (!(wu > 0) || !(wv > 0)) wu = wv = 1;
    const double big = std::max(wu, wv), M = double(int64_t(1) << 26);
    wu = std::max(wu / big, 0.002); wv = std::max(wv / big, 0.002);
    const auto gx = [&](double u) { return int64_t(std::llround(((u - u0) / (u1 - u0) - 0.5) * wu * M)); };
    const auto gy = [&](double v) { return int64_t(std::llround(((v - v0) / (v1 - v0) - 0.5) * wv * M)); };
    Cdt c;
    std::vector<int> point = {-1, -1, -1};  // the space point of each point of the plane
    const auto put = [&](int64_t x, int64_t y, int p) { const int k = c.add(x, y); if (k < 0) return -1; if (k == int(point.size())) point.push_back(p); return k; };
    std::vector<std::vector<int>> ids;
    for (const auto& l : loops) { ids.emplace_back(); for (const Node& q : l) { const int k = put(gx(q.u), gy(q.v), q.p); if (k < 0) return false; ids.back().push_back(k); } }
    // how far a place is from the outline, in steps of the grid: nothing is added right beside it
    struct Seg { double ax, ay, bx, by; };
    std::vector<Seg> segs;
    const double su = wu * M / std::max(1, nu), sv = wv * M / std::max(1, nv);
    for (const auto& l : ids) for (size_t i = 0; i < l.size(); ++i) { const int a = l[i], b = l[(i + 1) % l.size()]; if (a != b) segs.push_back({c.X[a] / su, c.Y[a] / sv, c.X[b] / su, c.Y[b] / sv}); }
    std::vector<std::vector<int>> bins(size_t(nu + 1) * (nv + 1));
    const auto bi = [&](double x) { return std::max(0, std::min(nu, int(std::floor(x + 0.5 * nu + 0.5)))); };
    const auto bj = [&](double y) { return std::max(0, std::min(nv, int(std::floor(y + 0.5 * nv + 0.5)))); };
    if (nu > 1 || nv > 1) for (size_t k = 0; k < segs.size(); ++k) {
        const Seg& g = segs[k];
        for (int i = bi(std::min(g.ax, g.bx) - 0.5); i <= bi(std::max(g.ax, g.bx) + 0.5); ++i) for (int j = bj(std::min(g.ay, g.by) - 0.5); j <= bj(std::max(g.ay, g.by) + 0.5); ++j) bins[i * (nv + 1) + j].push_back(int(k));
    }
    for (int i = 0; i <= nu && (nu > 1 || nv > 1); ++i) for (int j = 0; j <= nv; ++j) {
        const double x = i - 0.5 * nu, y = j - 0.5 * nv;
        bool clear = true;
        for (int k : bins[i * (nv + 1) + j]) {
            const Seg& g = segs[k]; const double dx = g.bx - g.ax, dy = g.by - g.ay, L = dx * dx + dy * dy, t = L > 0 ? std::max(0.0, std::min(1.0, ((x - g.ax) * dx + (y - g.ay) * dy) / L)) : 0;
            if (std::hypot(x - g.ax - t * dx, y - g.ay - t * dy) < 0.4) { clear = false; break; }
        }
        if (!clear) continue;
        const double u = u0 + (u1 - u0) * i / nu, v = v0 + (v1 - v0) * j / nv;
        SmPoint3d q; if (s->EvaluatePoint(SmPoint2d(u, v), q) != SM_SUCCESS) continue;
        const int before = int(point.size()), k = put(gx(u), gy(v), int(pts.size()));
        if (k == before) { pts.push_back(q); uvs.push_back(SmPoint2d(u, v)); }
    }
    for (const auto& l : ids) for (size_t i = 0; i < l.size(); ++i) if (!c.hold(l[i], l[(i + 1) % l.size()])) {
        if (crossed) return false;
        std::vector<std::vector<Node>> parted;
        return part_crossings(s, loops, pts, uvs, parted) && triangulate(s, parted, nu, nv, tol, pts, uvs, tris, true);
    }
    std::vector<char> in = c.inside();
    // where a side cuts across the surface instead of following it (between rows of the grid, beside a hole), a point of the
    // surface half way along it, until none does
    if (!s->IsPlanar()) {
        std::unordered_map<uint64_t, char> fine;  // (sides looked at and found close enough)
        // (a corner on an edge can lie off the surface itself, as an imported face's do: a side is no nearer than its ends are,
        // however often it's cut. One plain round face took 17,000 triangles, none bigger than a speck of dust, for it)
        std::vector<SmVector3d> own;
        const auto stray = [&](int p) -> const SmVector3d& {
            while (own.size() < pts.size()) { SmPoint3d q; const size_t i = own.size(); own.push_back(s->EvaluatePoint(uvs[i], q) == SM_SUCCESS ? SmVector3d(q.x - pts[i].x, q.y - pts[i].y, q.z - pts[i].z) : SmVector3d(0, 0, 0)); }
            return own[p];
        };
        const size_t most = 4 * point.size() + 20000;
        for (int round = 0; round < 16 && point.size() < most; ++round) {
            std::vector<std::pair<int64_t, int64_t>> more;
            for (size_t t = 0; t < c.T.size(); ++t) for (int k = 0; k < 3 && in[t] == 1; ++k) {
                const int a = c.T[t].v[(k + 1) % 3], b = c.T[t].v[(k + 2) % 3];
                if (c.kept(a, b) || !fine.emplace((uint64_t(std::min(a, b)) << 32) | uint32_t(std::max(a, b)), 1).second) continue;
                const int64_t x = (c.X[a] + c.X[b]) / 2, y = (c.Y[a] + c.Y[b]) / 2;
                SmPoint3d q; SmVector3d du, dv;
                if (s->Evaluate1stDerivatives(SmPoint2d(u0 + (u1 - u0) * (x / (wu * M) + 0.5), v0 + (v1 - v0) * (y / (wv * M) + 0.5)), TRUE, TRUE, q, du, dv) != SM_SUCCESS) continue;
                const SmVector3d n = cross(du, dv); const double nn = len(n);
                if (!(nn > 0)) continue;
                const SmPoint3d &A = pts[point[a]], &B = pts[point[b]];
                const SmVector3d ea = stray(point[a]), eb = stray(point[b]);
                const SmVector3d off(q.x - 0.5 * (A.x + B.x + ea.x + eb.x), q.y - 0.5 * (A.y + B.y + ea.y + eb.y), q.z - 0.5 * (A.z + B.z + ea.z + eb.z));
                if (std::fabs(dot(off, n)) / nn > 1.5 * tol) more.push_back({x, y});
            }
            if (more.empty()) break;
            for (const auto& m : more) {
                const SmPoint2d uv(u0 + (u1 - u0) * (m.first / (wu * M) + 0.5), v0 + (v1 - v0) * (m.second / (wv * M) + 0.5));
                SmPoint3d q; if (s->EvaluatePoint(uv, q) != SM_SUCCESS) continue;
                const int before = int(point.size()), k = put(m.first, m.second, int(pts.size()));
                if (k == before) { pts.push_back(q); uvs.push_back(uv); }
            }
            in = c.inside();
        }
    }
    for (size_t t = 0; t < c.T.size(); ++t) {
        if (in[t] != 1) continue;
        const int a = point[c.T[t].v[0]], b = point[c.T[t].v[1]], d = point[c.T[t].v[2]];
        if (a == b || b == d || d == a) continue;  // (against a pole: nothing there in space)
        tris.insert(tris.end(), {a, b, d});
    }
    return !tris.empty();
}

}  // namespace wlm
