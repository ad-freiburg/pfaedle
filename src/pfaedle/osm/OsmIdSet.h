// Copyright 2018, University of Freiburg,
// Chair of Algorithms and Data Structures.
// Authors: Patrick Brosi <brosi@informatik.uni-freiburg.de>

#ifndef PFAEDLE_OSM_OSMIDSET_H_
#define PFAEDLE_OSM_OSMIDSET_H_

#include <fcntl.h>
#include <unistd.h>
#include <set>
#include <string>
#include <vector>
#include "pfaedle/osm/Osm.h"

#ifndef POSIX_FADV_SEQUENTIAL
#define POSIX_FADV_SEQUENTIAL 2
#endif

namespace pfaedle {
namespace osm {

// buffer sizes _must_ be multiples of 8
static const size_t BUFFER_S = 8 * 64 * 1024;
static const size_t SORT_BUFFER_S = 8 * 64 * 1024;
static const size_t OBUFFER_S = 8 * 1024 * 1024;

/*
 * A disk-based set for OSM ids. Stored on disk, on first access either
 * a sorted id vector or a dense lookup vector (whatever is smaller) is build
 */
class OsmIdSet {
 public:
  OsmIdSet();
  ~OsmIdSet();

  // Add an OSM id
  void add(osmid id);

  // Check if an OSM id is contained
  bool has(osmid id) const;

  // Count the number of lookups for debugging
  static size_t LOOKUPS;

 private:
  std::string _tmpPath;
  mutable bool _closed;
  mutable int _file;
  unsigned char* _buffer;
  unsigned char* _outBuffer;
  mutable bool _sorted;
  osmid _last;
  osmid _smallest;
  osmid _biggest;

  size_t _obufpos;

  mutable std::vector<uint64_t> _filter;
  mutable std::vector<osmid> _ids;
  mutable bool _exact;

  mutable size_t _fsize;

  void buildFilter() const;
  bool getBit(uint64_t i) const { return (_filter[i / 64] >> (i % 64)) & 1; }
  void setBit(uint64_t i) const { _filter[i / 64] |= uint64_t(1) << (i % 64); }
  void diskAdd(osmid id);
  void close() const;
  void sort() const;
  std::string getFName() const;
  int openTmpFile() const;
  size_t cwrite(int f, const void* buf, size_t n) const;
  size_t cread(int f, void* buf, size_t n) const;

  static int qsortCmp(const void* a, const void* b) {
    if (*static_cast<const uint64_t*>(a) < *static_cast<const uint64_t*>(b))
      return -1;
    if (*static_cast<const uint64_t*>(a) > *static_cast<const uint64_t*>(b))
      return 1;
    return 0;
  }
};
}  // namespace osm
}  // namespace pfaedle

#endif  // PFAEDLE_OSM_OSMIDSET_H_
