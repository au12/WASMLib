// Every call an app made into WASMLib, made again natively: under AddressSanitizer, which finds what WebAssembly hides
// (there address 0 can be read, and freed memory is just memory), or beside another build of the kernel.
//
//   tools/native/build.sh player -fsanitize=address      builds the kernel and this with the checker in
//   build-asan/player calls.txt                          plays a recording back
//
// A recording is a line a call, four fields with tabs between: the function's name, 1 if it threw, its arguments as JSON
// with every handle as {"$":n} (n counts the handles in the order they were first given out), and where in its answer new
// handles were, [["map.3",17],…]. DadCAD's bench/record.ts writes one from a test or from an import.
//
// Environment: DIFF=1 names every call that ended the other way than it did when recorded (threw or didn't); SAY=1 names
// each as it's made; SHOW=1 says what each came back with; TIME=1 says which functions took the time; UNTIL=n stops after
// line n; OWN=1 says when a call leaves an edge that isn't its curve's owner, or a face that isn't its surface's (what
// SMLib asks a curve or surface when it needs to know whose it is).
#include <emscripten/bind.h>
#include <emscripten/val.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <unordered_map>

#include <SmBrep.h>
#include <SmCurve.h>
#include <SmEdge.h>
#include <SmFace.h>
#include <SmSurface.h>
#include <SmTopology.h>
using emscripten::table;
using emscripten::val;

/** each handle by its number in the recording: what it is here (0: the call that gave it out gave nothing) */
static std::unordered_map<long, double> handles;

/** the recording's JSON, its handles turned into the ones here (`lost`: one of them never was, so the call can't be made) */
struct Json {
  const char* p;
  bool lost = false;
  void space() { while (*p == ' ') p++; }
  std::string text() {
    std::string s;
    for (p++; *p != '"'; p++) {
      if (*p != '\\') { s += *p; continue; }
      switch (*++p) {
        case 'n': s += '\n'; break;
        case 't': s += '\t'; break;
        case 'r': s += '\r'; break;
        case 'b': s += '\b'; break;
        case 'f': s += '\f'; break;
        case 'u': s += char(strtol(std::string(p + 1, 4).c_str(), nullptr, 16)); p += 4; break;
        default: s += *p;
      }
    }
    p++;
    return s;
  }
  val special(const std::string& key, const val& x) {
    if (key == "x") { const std::string t = x.as<std::string>(); return val(t == "NaN" ? NAN : t[0] == '-' ? -INFINITY : INFINITY); }
    const auto it = handles.find(long(x.as<double>()));
    if (it == handles.end() || it->second == 0) { lost = true; return val(0.0); }
    return val(it->second);
  }
  val value() {
    space();
    if (*p == '{') {
      val o = val::object();
      p++; space();
      if (*p == '}') { p++; return o; }
      for (;;) {
        space();
        const std::string key = text();
        space(); p++;
        const val x = value();
        if (key == "$" || key == "x") o = special(key, x); else o.set(key.c_str(), x);
        space();
        if (*p++ != ',') return o;
      }
    }
    if (*p == '[') {
      val a = val::array();
      p++; space();
      if (*p == ']') { p++; return a; }
      for (unsigned n = 0;; n++) { a.put(n, value()); space(); if (*p++ != ',') return a; }
    }
    if (*p == '"') return val(text());
    if (!strncmp(p, "true", 4)) { p += 4; return val(true); }
    if (!strncmp(p, "false", 5)) { p += 5; return val(false); }
    if (!strncmp(p, "null", 4)) { p += 4; return val::null(); }
    char* end;
    const double d = strtod(p, &end);
    p = end;
    return val(d);
  }
};

/** what's at "map.3" in an answer */
static val at(val r, const std::string& path) {
  for (size_t i = 0; i < path.size();) {
    size_t j = path.find('.', i);
    if (j == std::string::npos) j = path.size();
    const std::string k = path.substr(i, j - i);
    r = isdigit((unsigned char)k[0]) ? r[unsigned(atoi(k.c_str()))] : r[k];
    i = j + 1;
  }
  return r;
}

/** OWN=1: does each edge of the Breps in an answer own its curve, and each face its surface? */
static void owners(long line, const std::string& name, const val& v, int depth = 0) {
  if (v.isNumber()) {
    const double x = v.as<double>();
    bool known = false;
    for (const auto& h : handles) known = known || (x > 65536 && h.second == x);
    if (!known) return;
    SmObject* o = reinterpret_cast<SmObject*>(uintptr_t(x));
    if (!o->IsKindOf(SmBrep_TYPE)) return;
    SmTArray<SmEdge*> es;
    SmTArray<SmFace*> fs;
    static_cast<SmBrep*>(o)->GetEdges(es);
    static_cast<SmBrep*>(o)->GetFaces(fs);
    unsigned long badE = 0, badF = 0;
    for (ULONG i = 0; i < es.GetSize(); ++i) badE += es[i]->GetCurve() && es[i]->GetCurve()->GetOwner() != es[i];
    for (ULONG i = 0; i < fs.GetSize(); ++i) badF += fs[i]->GetSurface() && fs[i]->GetSurface()->GetOwner() != fs[i];
    if (badE || badF) printf("line %ld %s: %lu of %u edges don't own their curve, %lu of %u faces their surface\n", line, name.c_str(), badE, unsigned(es.GetSize()), badF, unsigned(fs.GetSize()));
    return;
  }
  if (depth < 2) for (const auto& x : v.r->a) owners(line, name, x, depth + 1);
  if (depth < 1) for (const auto& x : v.r->o) if (x.first == "brep") owners(line, name, x.second, depth + 1);
}

// (SMLib keeps some things for the life of the program)
extern "C" const char* __asan_default_options() { return "detect_leaks=0:allocator_may_return_null=1"; }

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "player <recording>\n"); return 2; }
  setvbuf(stdout, nullptr, _IOLBF, 1 << 16);
  std::ifstream in(argv[1]);
  const bool say = getenv("SAY"), diff = getenv("DIFF"), own = getenv("OWN"), show = getenv("SHOW");
  const long until = getenv("UNTIL") ? atol(getenv("UNTIL")) : -1;
  const auto t0 = std::chrono::steady_clock::now();
  long line = 0, skipped = 0, other = 0;
  const bool timed = getenv("TIME");
  struct Took { double all = 0, most = 0; long n = 0, at = 0; };
  std::map<std::string, Took> took;
  table()["init"]({});
  for (std::string s; std::getline(in, s);) {
    line++;
    const size_t a = s.find('\t'), b = s.find('\t', a + 1), c = s.rfind('\t');
    const std::string name = s.substr(0, a), args = s.substr(b + 1, c - b - 1), out = s.substr(c + 1);
    const bool threwThen = s[a + 1] == '1';
    Json given{args.c_str()}, places{out.c_str()};
    const val av = given.value(), ov = places.value();
    const auto f = table().find(name);
    if (given.lost || f == table().end()) { skipped++; continue; }
    if (say || line == until) printf("%ld %s\n", line, name.c_str());
    fflush(stdout);
    val r;
    bool threw = false;
    std::string why;
    const auto t1 = std::chrono::steady_clock::now();
    try { r = f->second(av.r->a); }
    catch (const std::exception& e) { threw = true; why = e.what(); }
    catch (...) { threw = true; }
    if (timed) {
      const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count();
      Took& t = took[name];
      t.all += ms; t.n++;
      if (ms > t.most) { t.most = ms; t.at = line; }
    }
    if (threw != threwThen) {
      other++;
      if (diff) printf("line %ld %s: %s %s\n", line, name.c_str(), threw ? "refused here only" : "refused there only", why.c_str());
      // (a boolean uses its two shapes up when it works: what the recording then frees itself is gone here already)
      if (!threw && name.rfind("SmApiBoolean", 0) == 0)
        for (auto& h : handles) for (unsigned q = 0; q < 2; q++) if (h.second && h.second == av[q].as<double>()) h.second = 0;
    }
    if (show && !threw) {
      printf("line %ld %s:", line, name.c_str());
      if (r.isNumber()) printf(" %.15g", r.as<double>());
      for (const auto& x : r.r->o) if (x.first != "brep") { if (x.second.isNumber()) printf(" %s %.15g", x.first.c_str(), x.second.as<double>()); else if (x.second.r->k == val::BOOL) printf(" %s %s", x.first.c_str(), x.second.as<bool>() ? "yes" : "no"); else if (x.second.r->k == val::ARR) printf(" %s [%u]", x.first.c_str(), unsigned(x.second.r->a.size())); }
      printf("\n");
    }
    if (own && !threw && name != "destroy" && name.rfind("brep", 0) != 0) {
      owners(line, name, r);
      if (name.rfind("SmApiFillet", 0) == 0 && av.r->a.size()) owners(line, name + " (the part)", av[0u]);
    }
    if (line == until) { printf("%s\n", threw ? why.c_str() : "done"); return 0; }
    if (!threw) for (const auto& x : ov.r->a) { const val h = at(r, x[0u].as<std::string>()); handles[long(x[1u].as<double>())] = h.isNumber() ? h.as<double>() : 0; }
  }
  std::vector<std::pair<std::string, Took>> by(took.begin(), took.end());
  std::sort(by.begin(), by.end(), [](const auto& a, const auto& b) { return a.second.all > b.second.all; });
  for (size_t i = 0; i < by.size() && i < 14; ++i) printf("%9.0f ms  %6ld x %s, the longest %.0f ms (line %ld)\n", by[i].second.all, by[i].second.n, by[i].first.c_str(), by[i].second.most, by[i].second.at);
  printf("%ld calls, %ld left out (a handle that never was), %ld ended the other way; %.1f s\n", line, skipped, other,
         std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
