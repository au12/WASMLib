// (see val.h) Emscripten's binding declarations for the native programs: every function a binding declares is kept by its
// name, to be called with values, as JavaScript would.
#pragma once
#include <functional>
#include <map>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include "val.h"

namespace emscripten {
using Fn = std::function<val(const std::vector<val>&)>;
inline std::map<std::string, Fn>& table() { static std::map<std::string, Fn> t; return t; }

template <class T> std::decay_t<T> arg(const std::vector<val>& a, size_t i) {
  const val v = i < a.size() ? a[i] : val();
  if constexpr (std::is_same_v<std::decay_t<T>, val>) return v;
  else return v.template as<std::decay_t<T>>();
}
template <class R, class... A, size_t... I> val callIt(R (*f)(A...), const std::vector<val>& a, std::index_sequence<I...>) {
  if constexpr (std::is_void_v<R>) { f(arg<A>(a, I)...); return val(); }
  else return val(f(arg<A>(a, I)...));
}
template <class R, class... A> void function(const char* name, R (*f)(A...)) {
  table()[name] = [f](const std::vector<val>& a) { return callIt(f, a, std::index_sequence_for<A...>{}); };
}
/** (a mesh's numbers go nowhere here) */
template <class T> inline val typed_memory_view(size_t, const T*) { return val(val::ARR); }
}
#define EMSCRIPTEN_BINDINGS(name)                                                    \
  static void wl_bindings_##name();                                                  \
  namespace { struct wl_reg_##name { wl_reg_##name() { wl_bindings_##name(); } } wl_reg_it_##name; } \
  static void wl_bindings_##name()
