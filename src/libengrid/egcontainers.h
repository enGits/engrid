// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +                                                                      +
// + This file is part of enGrid.                                         +
// +                                                                      +
// + Copyright 2008-2014 enGits GmbH                                      +
// +                                                                      +
// + enGrid is free software: you can redistribute it and/or modify       +
// + it under the terms of the GNU General Public License as published by +
// + the Free Software Foundation, either version 3 of the License, or    +
// + (at your option) any later version.                                  +
// +                                                                      +
// + enGrid is distributed in the hope that it will be useful,            +
// + but WITHOUT ANY WARRANTY; without even the implied warranty of       +
// + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        +
// + GNU General Public License for more details.                         +
// +                                                                      +
// + You should have received a copy of the GNU General Public License    +
// + along with enGrid. If not, see <http://www.gnu.org/licenses/>.       +
// +                                                                      +
// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#ifndef EGCONTAINERS_H
#define EGCONTAINERS_H

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <vector>

/**
 * A vector with room for N elements inside the object; the heap is used only beyond that.
 * For the per-node and per-cell scratch lists of the mesher (the cells of an edge, the boundary codes
 * of a node, the neighbours of a node), where QVector/QSet temporaries made malloc/free a third of
 * the surface mesher's time. The interface is the subset of QVector the mesher uses.
 */
template <class T, int N>
class EgSmallVector
{
  T              m_Stack[N];
  std::vector<T> m_Heap;
  T             *m_Data;
  int            m_Size;

  void grow(int n)
  {
    if (n > N && m_Data == m_Stack) {
      m_Heap.assign(m_Stack, m_Stack + m_Size);
      m_Heap.resize(n);
      m_Data = m_Heap.data();
    } else if (n > N) {
      m_Heap.resize(n);
      m_Data = m_Heap.data();
    }
  }

public:

  typedef T value_type;

  EgSmallVector() : m_Data(m_Stack), m_Size(0) {}
  explicit EgSmallVector(int n) : m_Data(m_Stack), m_Size(0) { resize(n); }
  EgSmallVector(const EgSmallVector &o) : m_Data(m_Stack), m_Size(0) { *this = o; }

  EgSmallVector& operator=(const EgSmallVector &o)
  {
    if (this != &o) {
      resize(o.m_Size);
      std::copy(o.m_Data, o.m_Data + o.m_Size, m_Data);
    }
    return *this;
  }

  int  size()  const { return m_Size; }
  bool empty() const { return m_Size == 0; }
  bool isEmpty() const { return m_Size == 0; }

  void clear() { m_Size = 0; }

  void resize(int n)
  {
    grow(n);
    for (int i = m_Size; i < n; ++i) {
      m_Data[i] = T();
    }
    m_Size = n;
  }

  void push_back(const T &t)
  {
    grow(m_Size + 1);
    m_Data[m_Size++] = t;
  }
  void append(const T &t) { push_back(t); }

  /// append if not yet present; the list stays in insertion order
  bool insertUnique(const T &t)
  {
    for (int i = 0; i < m_Size; ++i) {
      if (m_Data[i] == t) {
        return false;
      }
    }
    push_back(t);
    return true;
  }

  bool contains(const T &t) const
  {
    for (int i = 0; i < m_Size; ++i) {
      if (m_Data[i] == t) {
        return true;
      }
    }
    return false;
  }

  T&       operator[](int i)       { return m_Data[i]; }
  const T& operator[](int i) const { return m_Data[i]; }
  T&       first()                 { return m_Data[0]; }
  const T& first()           const { return m_Data[0]; }
  T&       last()                  { return m_Data[m_Size - 1]; }
  const T& last()            const { return m_Data[m_Size - 1]; }

  T*       data()       { return m_Data; }
  const T* data() const { return m_Data; }
  T*       begin()       { return m_Data; }
  T*       end()         { return m_Data + m_Size; }
  const T* begin() const { return m_Data; }
  const T* end()   const { return m_Data + m_Size; }
};

template <class T, int N>
std::ostream& operator<<(std::ostream &out, const EgSmallVector<T,N> &v)
{
  out << "[";
  for (int i = 0; i < v.size(); ++i) {
    if (i > 0) {
      out << ", ";
    }
    out << v[i];
  }
  out << "]";
  return out;
}

/**
 * Re-order a list of distinct non-negative integer keys into the order in which a Qt5 QSet<int>
 * (or QSet<vtkIdType>, for values below 2^31) with the global hash seed 0 iterates them after they
 * were inserted in the list's order.
 *
 * The mesher used to collect neighbours, boundary codes and edge cells in QSets and then iterate them;
 * that iteration order reaches the results (the node a corner snaps to, the order of the smoothing
 * stencil, the sequence of deletion candidates). Building the same lists without the container is only
 * a change of speed if the order is kept, and this reproduces it: a QSet<int> with seed 0 hashes an int
 * to itself, chains the keys of a bucket in insertion order, starts with 17 buckets and re-hashes to the
 * next size of Qt's prime table whenever the size reaches the bucket count; a re-hash appends the keys
 * to their new buckets in the old iteration order.
 */
template <class V>
void egQSetOrder(V &keys)
{
  // Qt's bucket counts: primeForNumBits(4) = 17 and then the next entry of its prime table on every re-hash
  static const unsigned int primes[] = { 17, 37, 67, 131, 257, 521, 1031, 2053, 4099, 8209, 16411, 32771, 65537, 131101,
                                         262147, 524309, 1048583, 2097169, 4194319, 8388617, 16777259, 33554467, 67108879 };
  int n = keys.size();
  if (n < 2) {
    return;
  }
  if (n <= (int) primes[0]) {
    // no re-hash happened: the order is by bucket (key modulo 17), insertion order within a bucket --
    // a stable insertion sort, no allocation
    for (int i = 1; i < n; ++i) {
      typename V::value_type key = keys[i];
      unsigned int b = ((unsigned int) key) % primes[0];
      int j = i - 1;
      while (j >= 0 && ((unsigned int) keys[j]) % primes[0] > b) {
        keys[j + 1] = keys[j];
        --j;
      }
      keys[j + 1] = key;
    }
    return;
  }
  // With P_k buckets the set holds the first P_k keys; a re-hash appends them to their new buckets in the
  // old iteration order and the keys inserted afterwards follow in insertion order. Hence the order after
  // phase k is a stable sort by (key modulo P_k) of the previous order followed by the new keys -- one
  // counting sort per phase.
  std::vector<typename V::value_type> order;
  std::vector<typename V::value_type> sorted;
  std::vector<int> count;
  order.reserve(n);
  sorted.resize(n);
  int pos = 0;
  for (int k = 0; k < (int) (sizeof(primes)/sizeof(primes[0])); ++k) {
    unsigned int P = primes[k];
    int end = std::min((int) P, n);
    for (int i = pos; i < end; ++i) {
      order.push_back(keys[i]);
    }
    pos = end;
    count.assign(P + 1, 0);
    for (size_t i = 0; i < order.size(); ++i) {
      ++count[((unsigned int) order[i]) % P + 1];
    }
    for (unsigned int b = 0; b < P; ++b) {
      count[b + 1] += count[b];
    }
    for (size_t i = 0; i < order.size(); ++i) {
      sorted[count[((unsigned int) order[i]) % P]++] = order[i];
    }
    std::copy(sorted.begin(), sorted.begin() + order.size(), order.begin());
    if (pos == n) {
      break;
    }
  }
  for (int i = 0; i < n; ++i) {
    keys[i] = order[i];
  }
}

#endif // EGCONTAINERS_H
