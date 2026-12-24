// filfuzz <seed> <how many> <part.brep…>: random edges of saved parts rounded or bevelled at random sizes, then what came out
// crossed with a box and rounded again. Built with the memory checker (tools/native/build.sh filfuzz -fsanitize=address) any
// read of what's gone stops it, with the case it was on in the file $LAST names; FROM= starts further on, SLOW=2 says which took
// longer than that many seconds. DadCAD's bench/breps.ts saves parts for it.
#include "../../bind/build.cpp"
#include <cstdio>
#include <SmApiImportExport.h>
#include <map>
#include <chrono>
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
std::string wl::take_trail() { return ""; }
const char* wl::status_name(long s) { return "?"; }
void wl::raise(const char* name, const std::string& why) { throw std::runtime_error(std::string(name) + ": " + why); }
static unsigned long long S; static double rnd() { S = S * 6364136223846793005ull + 1442695040888963407ull; return double(S >> 33) / 2147483648.0; }
static SmBrep* rd(const char* n) { SmBrep* b = nullptr; SmApiReadBrepFromFile(n, FALSE, TRUE, b); return b; }
int main(int c, char** a) {
  SmApiGetOrCreateContext(); const unsigned long long seed = atoll(a[1]); const int N = atoi(a[2]); const char* last = getenv("LAST"); int ok = 0, no = 0;
  std::map<int, SmBrep*> had; const double R[] = {0.2, 0.5, 1, 1, 1.5, 2, 2.5, 3, 4, 5, 8};
  for (int i = getenv("FROM") ? atoi(getenv("FROM")) : 0; i < N; ++i) {
    S = seed * 1000003ull + i; rnd(); rnd(); const int k = 3 + int(rnd() * (c - 3)); if (!had.count(k)) had[k] = rd(a[k]); SmBrep* src = had[k]; if (!src) continue;
    if (last) { FILE* f = fopen(last, "w"); fprintf(f, "seed %llu i %d case %s\n", seed, i, a[k]); fclose(f); }
    SmBrep* b = nullptr; if (SmApiBrepCopy(src, b) != SM_SUCCESS || !b) continue;
    for (int round = 0; round < 3 && b; ++round) {
      SmTArray<SmEdge*> es, set; b->GetEdges(es); if (!es.GetSize()) break;
      if (rnd() < 0.3) { SmTArray<SmFace*> fs; b->GetFaces(fs); fs[int(rnd() * fs.GetSize())]->GetEdges(set); } else if (rnd() < 0.15 && es.GetSize() < 60) set = es; else for (int n = 1 + int(rnd() * 5); n--;) set.AddUnique(es[int(rnd() * es.GetSize())]);
      const double r = R[int(rnd() * 11)] * (rnd() < 0.2 ? 0.9999 : 1); SmApiStatus s; const double t0 = now();
      if (rnd() < 0.6) s = SmApiFilletEdges(b, set, r, 1, 1, 1.0);
      else { SmTArray<double> rs; SmTArray<SmFilletSurfaceGeneratorType> t; for (ULONG j = 0; j < set.GetSize(); ++j) { rs.Add(r); t.Add(SM_FSG_LINEAR); } s = SmApiFilletEdgesPerEdge(b, set, rs, t, 1, 1.0); }
      const double took = now() - t0; if (took > (getenv("SLOW") ? atof(getenv("SLOW")) : 1e9)) { printf("slow: %.1f s, seed %llu i %d round %d, %s, %u edges, %g mm, %s\n", took, seed, i, round, a[k], (unsigned)set.GetSize(), r, s == SM_SUCCESS ? "made" : "refused"); fflush(stdout); }
      if (s == SM_SUCCESS) ok++; else { no++; break; }
      if (rnd() < 0.4) { SmPoint3d lo, hi; SmApiBrepBoundingBox(b, FALSE, lo, hi); SmBrep *x = nullptr, *q = nullptr; const SmVector3d d = hi - lo; const SmPoint3d o(lo.x + rnd() * d.x, lo.y + rnd() * d.y, lo.z + rnd() * d.z);
        if (SmApiCreateBox(o, 0.3 * d.x + 1, 0.3 * d.y + 1, 0.3 * d.z + 1, x) == SM_SUCCESS && x) { const SmApiStatus z = rnd() < 0.7 ? SmApiBooleanDifference(b, x, q) : SmApiBooleanUnion(b, x, q); if (z != SM_SUCCESS || !q) { if (z != SM_SUCCESS) { delete b; delete x; } b = nullptr; break; } b = q; } }
    }
    delete b;
    if (i % 200 == 199) { printf("%d: %d made, %d refused\n", i + 1, ok, no); fflush(stdout); }
  }
  printf("%d made, %d refused\n", ok, no);
}
