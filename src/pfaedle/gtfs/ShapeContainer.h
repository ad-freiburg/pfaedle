// Copyright 2018, University of Freiburg,
// Chair of Algorithms and Data Structures.
// Authors: Patrick Brosi <brosi@informatik.uni-freiburg.de>

#ifndef PFAEDLE_GTFS_SHAPECONTAINER_H_
#define PFAEDLE_GTFS_SHAPECONTAINER_H_

#include <unistd.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include "ad/cppgtfs/gtfs/Shape.h"
#include "ad/cppgtfs/gtfs/flat/Shape.h"
#include "pfaedle/Def.h"
#include "util/Misc.h"

namespace pfaedle {
namespace gtfs {

struct Shape {
  explicit Shape(const std::string& id) : id(id) {}
  typedef Shape* Ref;
  static std::string getId(Ref r) { return r ? r->id : ""; }

  bool addPoint(const ad::cppgtfs::gtfs::ShapePoint& p) {
    if (points.empty() || points.back().seq < p.seq) {
      points.push_back(p);
      return true;
    }
    // keep sorted (note check above, will only be reached if unsorted)
    auto it = std::lower_bound(
        points.begin(), points.end(), p,
        ad::cppgtfs::gtfs::ShapePointCompare());
    if (it != points.end() && it->seq == p.seq) return false;
    points.insert(it, p);
    return true;
  }

  const std::string& getId() const { return id; }

  const ad::cppgtfs::gtfs::ShapePoints& getPoints() const { return points; }

  std::string id;
  ad::cppgtfs::gtfs::ShapePoints points;
};

template <typename T>
class ShapeContainer {
 public:
  ShapeContainer();
  ~ShapeContainer();
  T* add(const T& obj);

  void setStorePoints(bool store) { _storePts = store; }
  bool storesPoints() const { return _storePts; }

  bool remove(const std::string& id);
  const T* get(const std::string& id) const;
  T* get(const std::string& id);
  const T* getRef(const std::string& id) const;
  T* getRef(const std::string& id);
  size_t size() const;
  void finalize() {}
  bool has(const std::string& id) const;

  T* add(const ad::cppgtfs::gtfs::Shape& s);
  void open();
  bool nextStoragePt(ad::cppgtfs::gtfs::flat::ShapePoint* ret);

 private:
  // node-based, so pointers to the shapes (held by trips) remain stable
  std::unordered_map<std::string, T> _shapes;
  bool _storePts = false;
  std::fstream _storage;
  size_t _ptr;
  size_t _max;
  std::string _curId;
  std::stringstream _writeBuffer;
  std::fpos<std::mbstate_t> _lastBuff;
};

#include "ShapeContainer.tpp"

}  // namespace gtfs
}  // namespace pfaedle

#endif  // PFAEDLE_GTFS_SHAPECONTAINER_H_
