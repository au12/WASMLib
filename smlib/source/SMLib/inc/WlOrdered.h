// SPDX-FileCopyrightText: Copyright (c) 2026 Adam Underkofler and WASMLib contributors (https://github.com/au12/WASMLib)
// SPDX-License-Identifier: Apache-2.0

// WASMLib: a map and a set gone through in the order things were put in. SMLib's maps between topology objects were
// std::unordered_map and std::unordered_set of pointers, gone through in the order of their addresses, and which address an
// object gets depends on everything the program did before: the same boolean kept one of two merged faces or the other, the
// same face was triangulated two ways, and now and then the same step on the same part came off once and failed the next time.

#ifndef __WL_ORDERED_H__
#define __WL_ORDERED_H__

#include <algorithm>
#include <list>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

/** what a program here asks of std::unordered_set. Most hold one to four things: they're looked through, and only a long one
 *  gets an index */
template <class T>
class WlOrderedSet
{
  std::vector<T>                m_sItems;
  std::unordered_map<T, size_t> m_sAt;       // where each is, once there are more than a few
  static const size_t           m_lFew = 24;

  size_t Where(const T & crItem) const
  {
    if (m_sItems.size() <= m_lFew) { return size_t(std::find(m_sItems.begin(), m_sItems.end(), crItem) - m_sItems.begin()); }
    const auto it = m_sAt.find(crItem);
    return it == m_sAt.end() ? m_sItems.size() : it->second;
  }

public:
  using value_type     = T;
  using const_iterator = typename std::vector<T>::const_iterator;
  using iterator       = const_iterator;

  const_iterator begin() const { return m_sItems.begin(); }
  const_iterator end()   const { return m_sItems.end(); }
  size_t size()  const { return m_sItems.size(); }
  bool   empty() const { return m_sItems.empty(); }
  void   clear()       { m_sItems.clear(); m_sAt.clear(); }
  const_iterator find (const T & crItem) const { return m_sItems.begin() + Where(crItem); }
  size_t         count(const T & crItem) const { return Where(crItem) < m_sItems.size() ? 1 : 0; }

  std::pair<const_iterator, bool> insert(const T & crItem)
  {
    const size_t at = Where(crItem);
    if (at < m_sItems.size()) { return { m_sItems.begin() + at, false }; }
    m_sItems.push_back(crItem);
    if (m_sItems.size() == m_lFew + 1) { for (size_t i = 0; i < m_sItems.size(); ++i) { m_sAt[m_sItems[i]] = i; } }
    else if (m_sItems.size() > m_lFew)  { m_sAt[crItem] = at; }
    return { m_sItems.end() - 1, true };
  }
  template <class IT>
  void insert(IT from, IT to) { for (; from != to; ++from) { insert(*from); } }

  size_t erase(const T & crItem)
  {
    const size_t at = Where(crItem);
    if (at >= m_sItems.size()) { return 0; }
    m_sItems.erase(m_sItems.begin() + at);
    if (m_sItems.size() > m_lFew) { m_sAt.erase(crItem); for (size_t i = at; i < m_sItems.size(); ++i) { m_sAt[m_sItems[i]] = i; } }
    else                          { m_sAt.clear(); }
    return 1;
  }
};

/** what a program here asks of std::unordered_map */
template <class K, class V>
class WlOrderedMap
{
  using Items = std::list<std::pair<const K, V>>;
  Items                                              m_sItems;
  std::unordered_map<K, typename Items::iterator>    m_sAt;

public:
  using value_type     = std::pair<const K, V>;
  using iterator       = typename Items::iterator;
  using const_iterator = typename Items::const_iterator;

  WlOrderedMap() = default;
  WlOrderedMap(const WlOrderedMap & crOther) { insert(crOther.begin(), crOther.end()); }
  WlOrderedMap & operator=(const WlOrderedMap & crOther) { if (this != &crOther) { clear(); insert(crOther.begin(), crOther.end()); } return *this; }

  iterator       begin()       { return m_sItems.begin(); }
  iterator       end()         { return m_sItems.end(); }
  const_iterator begin() const { return m_sItems.begin(); }
  const_iterator end()   const { return m_sItems.end(); }
  size_t size()  const { return m_sItems.size(); }
  bool   empty() const { return m_sItems.empty(); }
  void   clear()       { m_sAt.clear(); m_sItems.clear(); }
  iterator       find(const K & crKey)       { const auto it = m_sAt.find(crKey); return it == m_sAt.end() ? m_sItems.end() : it->second; }
  const_iterator find(const K & crKey) const { const auto it = m_sAt.find(crKey); return it == m_sAt.end() ? m_sItems.end() : const_iterator(it->second); }
  size_t         count(const K & crKey) const { return m_sAt.count(crKey); }

  V & operator[](const K & crKey)
  {
    const auto it = m_sAt.find(crKey);
    if (it != m_sAt.end()) { return it->second->second; }
    m_sItems.emplace_back(crKey, V());
    m_sAt.emplace(crKey, std::prev(m_sItems.end()));
    return m_sItems.back().second;
  }
  // (as std::unordered_map's: what's there already stays)
  template <class IT>
  void insert(IT from, IT to) { for (; from != to; ++from) { if (!m_sAt.count(from->first)) { (*this)[from->first] = from->second; } } }

  size_t erase(const K & crKey)
  {
    const auto it = m_sAt.find(crKey);
    if (it == m_sAt.end()) { return 0; }
    m_sItems.erase(it->second);
    m_sAt.erase(it);
    return 1;
  }
};

#endif // __WL_ORDERED_H__
