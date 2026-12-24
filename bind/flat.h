// Flat faces with straight sides: a triangle mesh made into a body of them, and such a body turned back into triangles.
// Nothing here knows of JavaScript, so it builds natively as well (tools/native).
//
// From a mesh: triangles that lie in one plane and join by their edges are one face, with a loop for each hole in it; every
// other triangle is a face of its own. Corners and edges are the same ones on both sides from the start, so nothing is sewn.
// (Sewn, each triangle a sheet of its own joined by how close their edges come, one in five of the hundred meshes we tried
// didn't close, over corners nearer one another than the sewing's reach, and the time grew with nearly the square of the
// number of triangles: 12 s for 25,000, now 0.4.)
#pragma once
#include "facemesh.h"

#include <SmAxis2Placement.h>
#include <SmBrep.h>
#include <SmBrepData.h>
#include <SmContext.h>
#include <SmEdgeuse.h>
#include <SmLine.h>
#include <SmLoop.h>
#include <SmLoopuse.h>
#include <SmPlane.h>
#include <SmVertex.h>
#include <SmVertexuse.h>

#include <stdexcept>
#include <string>

/** which side of each skin is solid, worked out afresh (WASMLib's, in smlib's SmApiBrep.cpp) */
void wl_SettleRegions(SmBrep* pBrep, bool bLook);

namespace wlflat {
using namespace wlg;

inline SmVector3d mul(const SmVector3d& a, double k) { return SmVector3d(a.x * k, a.y * k, a.z * k); }
inline SmVector3d dif(const SmVector3d& a, const SmVector3d& b) { return SmVector3d(a.x - b.x, a.y - b.y, a.z - b.z); }
inline uint64_t key(unsigned a, unsigned b) { return (uint64_t(a) << 32) | b; }

/** a closed triangle mesh, and what lies across each side of each triangle */
struct Mesh {
    const std::vector<double>& V;
    const std::vector<unsigned>& F;
    std::vector<unsigned> mate;  // side h = 3t + k runs from corner k of triangle t to the next; mate[h] is the same side, run by the neighbour
    double eps = 1e-6;           // how far off a plane or a line a corner still counts as on it: what single precision rounds away
    static unsigned next(unsigned h) { return h % 3 == 2 ? h - 2 : h + 1; }
    SmVector3d at(unsigned v) const { return SmVector3d(V[3 * v], V[3 * v + 1], V[3 * v + 2]); }
    SmVector3d wide(unsigned t) const { const SmVector3d a = at(F[3 * t]); return cross(dif(at(F[3 * t + 1]), a), dif(at(F[3 * t + 2]), a)); }

    Mesh(const std::vector<double>& v, const std::vector<unsigned>& f) : V(v), F(f) {}
    /** false unless every side has exactly one neighbour, running the other way */
    bool join() {
        const size_t nh = F.size(), nv = V.size() / 3;
        std::unordered_map<uint64_t, unsigned> half;
        half.reserve(2 * nh);
        for (unsigned h = 0; h < nh; ++h) {
            const unsigned a = F[h], b = F[next(h)];
            if (a == b || a >= nv || b >= nv || !half.emplace(key(a, b), h).second) return false;
        }
        mate.assign(nh, 0);
        for (unsigned h = 0; h < nh; ++h) { const auto it = half.find(key(F[next(h)], F[h])); if (it == half.end()) return false; mate[h] = it->second; }
        double most = 0;
        for (const double x : V) most = std::max(most, std::fabs(x));
        eps = std::min(1e-5, 1e-6 + 1.2e-7 * most);
        return true;
    }
};

/** one face to be: its plane, and its loops of corners, the material on their left (the first goes round it, the others round holes) */
struct Area {
    SmVector3d n, x;       // its normal, and a direction in it
    unsigned from = 0;     // a corner in its plane
    std::vector<std::vector<unsigned>> loops;
};

/** the areas of a mesh; `apart`: every triangle by itself */
class Areas {
public:
    std::vector<int> of;   // which area each triangle is in
    std::vector<Area> all;
    Areas(const Mesh& mesh, bool apart) : m(mesh) {
        const size_t nt = m.F.size() / 3;
        broken.assign(nt, apart ? 1 : 0);
        for (int round = 0; round < 4; ++round) {
            grow();
            if (outline()) return;
        }
        broken.assign(nt, 1);
        grow();
        outline();
    }

private:
    const Mesh& m;
    std::vector<char> broken;  // triangles that stay by themselves

    void grow() {
        const size_t nt = m.F.size() / 3;
        of.assign(nt, -1);
        all.clear();
        std::vector<std::pair<double, unsigned>> order(nt);
        std::vector<SmVector3d> w(nt);
        std::vector<double> longest(nt);
        for (unsigned t = 0; t < nt; ++t) {
            w[t] = m.wide(t);
            for (int k = 0; k < 3; ++k) longest[t] = std::max(longest[t], len(dif(m.at(m.F[3 * t + (k + 1) % 3]), m.at(m.F[3 * t + k]))));
            order[t] = {-len(w[t]), t};
        }
        std::sort(order.begin(), order.end());
        std::vector<unsigned> todo;
        for (const auto& o : order) {
            const unsigned s = o.second;
            if (of[s] >= 0) continue;
            const int id = int(all.size());
            all.emplace_back();
            of[s] = id;
            const SmVector3d n = unit(w[s]);
            const double d = dot(n, m.at(m.F[3 * s]));
            SmVector3d sum = w[s];
            if (!broken[s] && len(w[s]) > 20 * m.eps * longest[s]) {
                todo.assign(1, s);
                while (!todo.empty()) {
                    const unsigned t = todo.back(); todo.pop_back();
                    for (int k = 0; k < 3; ++k) {
                        const unsigned u = m.mate[3 * t + k] / 3;
                        if (of[u] >= 0 || broken[u]) continue;
                        bool on = true;
                        for (int j = 0; j < 3 && on; ++j) on = std::fabs(dot(n, m.at(m.F[3 * u + j])) - d) <= m.eps;
                        // (the same way up; one too thin to say goes along)
                        const double l = len(w[u]);
                        if (!on || (l > 20 * m.eps * longest[u] && dot(n, w[u]) < 0.9 * l)) continue;
                        of[u] = id;
                        sum = SmVector3d(sum.x + w[u].x, sum.y + w[u].y, sum.z + w[u].z);
                        todo.push_back(u);
                    }
                }
            }
            // (laid along its first triangle's longest side, where a thin one is known best)
            int k = 0;
            for (int j = 1; j < 3; ++j) if (len(dif(m.at(m.F[3 * s + (j + 1) % 3]), m.at(m.F[3 * s + j]))) > len(dif(m.at(m.F[3 * s + (k + 1) % 3]), m.at(m.F[3 * s + k])))) k = j;
            Area& a = all.back();
            a.from = m.F[3 * s + k];
            a.x = unit(dif(m.at(m.F[3 * s + (k + 1) % 3]), m.at(a.from)));
            a.n = len(sum) > 0 ? unit(sum) : perp(a.x);
        }
    }
    bool edge(unsigned h) const { return of[h / 3] != of[m.mate[h] / 3]; }
    /** the loops round each area, corners part way along a straight side left out; false when an area doesn't make a face (it's broken up for the next round) */
    bool outline() {
        const unsigned nh = unsigned(m.F.size());
        // the side after h round its area
        const auto after = [&](unsigned h) { unsigned g = Mesh::next(h); while (!edge(g)) g = Mesh::next(m.mate[g]); return g; };
        std::unordered_map<unsigned, unsigned> meet;   // sides round each corner that part two areas
        for (unsigned h = 0; h < nh; ++h) if (edge(h) && h < m.mate[h]) { meet[m.F[h]]++; meet[m.F[Mesh::next(h)]]++; }
        for (unsigned h = 0; h < nh; ++h) if (broken[h / 3]) meet[m.F[h]] = 99;   // (a triangle by itself keeps its three)
        // each run of sides between two corners where more than two areas meet, straightened: the same on both sides of it
        std::unordered_map<unsigned, char> along;
        std::vector<char> seen(nh, 0);
        const auto run = [&](const std::vector<unsigned>& c, bool closed) {
            // (Douglas-Peucker: a corner stays when it's further than eps off the line between two that stay)
            const size_t n = c.size();
            std::vector<char> stay(n, 0);
            std::vector<std::pair<size_t, size_t>> todo;
            stay[0] = stay[n - 1] = 1;
            if (closed) {
                size_t far = 0; double best = -1;
                for (size_t i = 1; i + 1 < n; ++i) { const double l = len(dif(m.at(c[i]), m.at(c[0]))); if (l > best) { best = l; far = i; } }
                if (!far) return;
                stay[far] = 1;
                todo = {{0, far}, {far, n - 1}};
            } else todo = {{0, n - 1}};
            while (!todo.empty()) {
                const auto [i, j] = todo.back(); todo.pop_back();
                if (j < i + 2) continue;
                const SmVector3d a = m.at(c[i]), ab = dif(m.at(c[j]), a);
                const double L = dot(ab, ab);
                size_t far = 0; double best = m.eps;
                for (size_t k = i + 1; k < j; ++k) {
                    const SmVector3d ap = dif(m.at(c[k]), a);
                    const double t = L > 0 ? std::max(0.0, std::min(1.0, dot(ap, ab) / L)) : 0, off = len(dif(ap, mul(ab, t)));
                    if (off > best) { best = off; far = k; }
                }
                if (far) { stay[far] = 1; todo.push_back({i, far}); todo.push_back({far, j}); }
            }
            for (size_t i = 1; i + 1 < n; ++i) if (!stay[i]) along[c[i]] = 1;
        };
        const auto walk = [&](unsigned h0, bool closed) {
            std::vector<unsigned> c{m.F[h0]};
            unsigned h = h0;
            while (true) {
                seen[h] = seen[m.mate[h]] = 1;
                const unsigned b = m.F[Mesh::next(h)];
                c.push_back(b);
                if (closed ? b == c[0] : meet[b] != 2) break;
                h = after(h);
                if (seen[h] && !closed) break;
            }
            run(c, closed);
        };
        for (unsigned h = 0; h < nh; ++h) if (edge(h) && !seen[h] && meet[m.F[h]] != 2) walk(h, false);
        for (unsigned h = 0; h < nh; ++h) if (edge(h) && !seen[h]) walk(h, true);
        // the loops
        std::vector<char> done(nh, 0), bad(all.size(), 0);
        for (Area& a : all) a.loops.clear();
        std::unordered_map<uint64_t, int> used;   // (a side of a face: one face only)
        for (unsigned h0 = 0; h0 < nh; ++h0) {
            if (done[h0] || !edge(h0)) continue;
            const int id = of[h0 / 3];
            std::vector<unsigned> l;
            unsigned h = h0;
            do { done[h] = 1; if (!along.count(m.F[h])) l.push_back(m.F[h]); h = after(h); } while (h != h0);
            if (l.size() < 3) bad[id] = 1;
            for (size_t i = 0; i < l.size(); ++i) { const auto it = used.emplace(key(l[i], l[(i + 1) % l.size()]), id); if (!it.second) bad[id] = bad[it.first->second] = 1; }
            all[id].loops.push_back(std::move(l));
        }
        for (size_t i = 0; i < all.size(); ++i) {
            Area& a = all[i];
            if (a.loops.empty()) bad[i] = 1;
            if (bad[i]) continue;
            // (no corner twice, and one loop round all the others)
            std::vector<unsigned> v;
            for (const auto& l : a.loops) v.insert(v.end(), l.begin(), l.end());
            std::sort(v.begin(), v.end());
            if (std::adjacent_find(v.begin(), v.end()) != v.end()) { bad[i] = 1; continue; }
            const SmVector3d y = cross(a.n, a.x), o = m.at(a.from);
            size_t round = a.loops.size(), rounds = 0;
            for (size_t k = 0; k < a.loops.size(); ++k) {
                double s = 0;
                for (size_t j = 0; j < a.loops[k].size(); ++j) { const SmVector3d p = dif(m.at(a.loops[k][j]), o), q = dif(m.at(a.loops[k][(j + 1) % a.loops[k].size()]), o); s += dot(p, a.x) * dot(q, y) - dot(q, a.x) * dot(p, y); }
                if (s > 0) { round = k; rounds++; }
            }
            if (rounds != 1) { bad[i] = 1; continue; }
            std::swap(a.loops[0], a.loops[round]);
        }
        bool ok = true;
        for (unsigned t = 0; t < of.size(); ++t) if (bad[of[t]] && !broken[t]) { broken[t] = 1; ok = false; }
        return ok;
    }
};

/**
 * A solid from a closed triangle mesh (`V`: x y z of each corner, `F`: three corners a triangle, anticlockwise seen from
 * outside the material), its flat areas one face each (`apart`: every triangle a face). Every edge has to have two triangles,
 * one running each way; null if it hasn't. Skins that don't touch are told apart, and which side of each is solid is worked
 * out from how they lie (a void in a block, a block in the void). The caller's to delete.
 */
inline SmBrep* solid_from_mesh(const SmContext& ctx, const std::vector<double>& V, const std::vector<unsigned>& F, bool apart = false) {
    if (F.size() < 12) return nullptr;
    Mesh m(V, F);
    if (!m.join()) return nullptr;
    const Areas areas(m, apart);
    const unsigned nt = unsigned(F.size() / 3), na = unsigned(areas.all.size());
    // the areas of each skin, one after another
    std::vector<int> skin(nt, -1);
    std::vector<std::vector<unsigned>> skins;
    {
        std::vector<char> in(na, 0);
        std::vector<unsigned> todo;
        for (unsigned s = 0; s < nt; ++s) {
            if (skin[s] >= 0) continue;
            skin[s] = int(skins.size());
            skins.emplace_back();
            todo.assign(1, s);
            for (size_t i = 0; i < todo.size(); ++i) {
                const unsigned t = todo[i];
                if (!in[areas.of[t]]) { in[areas.of[t]] = 1; skins.back().push_back(unsigned(areas.of[t])); }
                for (int k = 0; k < 3; ++k) { const unsigned u = m.mate[3 * t + k] / 3; if (skin[u] < 0) { skin[u] = skin[s]; todo.push_back(u); } }
            }
        }
    }
    SmBrepConstructor c;
    SmBrep* brep = c.StartBrep(ctx);
    const auto need = [](const void* p, const char* what) { if (!p) throw std::runtime_error(std::string("a solid from a mesh: ") + what); };
    const auto ok = [](SmStatus s, const char* what) { if (s != SM_SUCCESS) throw std::runtime_error(std::string("a solid from a mesh: ") + what); };
    try {
        need(brep, "no body");
        std::unordered_map<uint64_t, SmEdge*> edges;   // by the way the first face along it ran
        edges.reserve(2 * nt);
        std::vector<SmVertex*> corner(V.size() / 3, nullptr);
        std::vector<const void*> of(V.size() / 3, nullptr);   // (a corner two skins touch at is a corner of each)
        const void* now = nullptr;
        const auto P = [&](unsigned i) { return SmPoint3d(V[3 * i], V[3 * i + 1], V[3 * i + 2]); };
        const auto at = [&](unsigned v) { if (of[v] != now) { corner[v] = c.StartVertex(P(v)); need(corner[v], "no corner"); c.EndVertex(); of[v] = now; } return corner[v]; };
        for (const auto& mine : skins) {
            now = &mine;
            need(c.StartRegion(TRUE, nullptr), "no region");
            SmShell *out = nullptr, *in = nullptr;
            ok(c.StartShell(out, in), "no shell");
            for (const unsigned i : mine) {
                const Area& a = areas.all[i];
                const SmVector3d x = unit(dif(a.x, mul(a.n, dot(a.x, a.n)))), y = cross(a.n, x), o = m.at(a.from);
                SmPlane* plane = nullptr;
                ok(SmPlane::CreateCanonical(ctx, SmAxis2Placement(P(a.from), x, y), plane), "no plane");
                double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
                for (const unsigned v : a.loops[0]) { const SmVector3d d = dif(m.at(v), o); const double uv[2] = {dot(d, x), dot(d, y)}; for (int k = 0; k < 2; ++k) { lo[k] = std::min(lo[k], uv[k]); hi[k] = std::max(hi[k], uv[k]); } }
                const double pad = 0.1 * std::max(hi[0] - lo[0], hi[1] - lo[1]) + 1e-3;
                need(c.StartFace(SM_OT_SAME), "no face");
                ok(c.SetFaceSurface(plane, SmExtent2d(lo[0] - pad, lo[1] - pad, hi[0] + pad, hi[1] + pad)), "no surface");
                for (const auto& l : a.loops) {
                    need(c.StartLoop(SM_OT_SAME), "no loop");
                    for (size_t j = 0; j < l.size(); ++j) {
                        const unsigned p = l[j], q = l[(j + 1) % l.size()];
                        const auto was = edges.find(key(q, p));
                        if (was != edges.end()) need(c.StartEdge(SM_OT_OPPOSITE, was->second, nullptr, nullptr), "no edge");
                        else {
                            SmEdge* e = c.StartEdge(SM_OT_SAME, nullptr, at(p), at(q));
                            need(e, "no edge");
                            SmLine* line = nullptr;
                            ok(SmLine::CreateLineSegment(ctx, 3, P(p), P(q), line), "no line");
                            ok(c.SetEdgeCurve(line, FALSE), "no curve");
                            const SmExtent1d iv = line->GetNaturalInterval();
                            ok(c.SetLimits(SmVertexNode(iv.GetMin()), SmVertexNode(iv.GetMax())), "no ends");
                            edges[key(p, q)] = e;
                        }
                        c.EndEdge();
                    }
                    ok(c.EndLoop(), "a loop left open");
                }
                ok(c.EndFace(), "a face left open");
            }
            ok(c.EndShell(FALSE), "a shell left open");
            ok(c.EndRegion(), "a region left open");
        }
        ok(c.EndBrep(), "the body left open");
        wl_SettleRegions(brep, skins.size() > 1);
        if (brep->IsManifoldSolid() != TRUE) { delete brep; return nullptr; }
        return brep;
    } catch (...) { delete brep; throw; }
}

/** a flat face with straight sides: its loops of corners, in the order they run round its surface's normal; false for any other */
inline bool straight_loops(const SmFace* f, std::vector<std::vector<const SmVertex*>>& loops) {
    loops.clear();
    const SmSurface* s = f->GetSurface();
    const SmFaceuse* u = f->GetUpwardFaceuse();
    if (!s || !u || !s->IsKindOf(SmPlane_TYPE)) return false;
    SmTArray<SmLoopuse*> ls;
    u->GetLoopuses(ls);
    SmTArray<SmEdgeuse*> es;
    for (ULONG l = 0; l < ls.GetSize(); ++l) {
        es.RemoveAll();
        ls[l]->GetEdgeuses(es);
        if (es.GetSize() < 3) return false;
        loops.emplace_back();
        for (ULONG k = 0; k < es.GetSize(); ++k) {
            const SmEdge* e = es[k]->GetEdge();
            const SmVertexuse* v = es[k]->GetVertexuse();
            if (!e || !e->GetCurve() || !e->GetCurve()->IsKindOf(SmLine_TYPE) || !v || !v->GetVertex()) return false;
            loops.back().push_back(v->GetVertex());
        }
    }
    return !loops.empty();
}
/** such a face's triangles, three corners each, anticlockwise seen from outside the material; false when they can't be made */
inline bool flat_triangles(const SmFace* f, const std::vector<std::vector<const SmVertex*>>& loops, std::vector<const SmVertex*>& tris) {
    const size_t start = tris.size();
    const bool turned = face_sense(f) < 0;
    if (loops.size() == 1 && loops[0].size() == 3) tris.insert(tris.end(), {loops[0][0], loops[0][1], loops[0][2]});
    else {
        SmAxis2Placement pl;
        if (((const SmPlane*)f->GetSurface())->GetCanonical(pl) != SM_SUCCESS) return false;
        const SmVector3d n = unit(pl.GetZAxis()), x = perp(n), y = cross(n, x), o = loops[0][0]->GetPoint();
        double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
        std::vector<std::vector<std::pair<double, double>>> at;
        for (const auto& l : loops) {
            at.emplace_back();
            for (const SmVertex* v : l) {
                const SmVector3d d = dif(v->GetPoint(), o);
                const double u = dot(d, x), w = dot(d, y);
                at.back().push_back({u, w});
                lo[0] = std::min(lo[0], u); hi[0] = std::max(hi[0], u); lo[1] = std::min(lo[1], w); hi[1] = std::max(hi[1], w);
            }
        }
        const double k = 0.99 * double(int64_t(1) << 26) / std::max({hi[0] - lo[0], hi[1] - lo[1], 1e-12}) * 2, mu = 0.5 * (lo[0] + hi[0]), mw = 0.5 * (lo[1] + hi[1]);
        wlm::Cdt c;
        std::vector<const SmVertex*> point(3, nullptr);
        std::vector<std::vector<int>> ids;
        for (size_t l = 0; l < loops.size(); ++l) {
            ids.emplace_back();
            for (size_t i = 0; i < loops[l].size(); ++i) {
                const int q = c.add(std::llround((at[l][i].first - mu) * k), std::llround((at[l][i].second - mw) * k));
                if (q < 0 || (q < int(point.size()) && point[q] != loops[l][i])) return false;
                if (q == int(point.size())) point.push_back(loops[l][i]);
                ids.back().push_back(q);
            }
        }
        for (const auto& l : ids) for (size_t i = 0; i < l.size(); ++i) if (!c.hold(l[i], l[(i + 1) % l.size()])) return false;
        const std::vector<char> in = c.inside();
        size_t made = 0, corners = 0;
        for (const auto& l : loops) corners += l.size();
        for (size_t t = 0; t < c.T.size(); ++t) {
            if (in[t] != 1) continue;
            const SmVertex *p = point[c.T[t].v[0]], *q = point[c.T[t].v[1]], *r = point[c.T[t].v[2]];
            if (!p || !q || !r) { tris.resize(start); return false; }
            tris.insert(tris.end(), {p, q, r});
            made++;
        }
        // (n corners and h holes make n + 2h − 2: any other number, and it doesn't cover the face once)
        if (made != corners + 2 * loops.size() - 4) { tris.resize(start); return false; }
    }
    if (turned) for (size_t i = start; i + 2 < tris.size(); i += 3) std::swap(tris[i + 1], tris[i + 2]);
    return true;
}

}  // namespace wlflat
