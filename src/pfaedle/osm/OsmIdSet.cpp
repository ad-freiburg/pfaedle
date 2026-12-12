// Copyright 2018, University of Freiburg,
// Chair of Algorithms and Data Structures.
// Authors: Patrick Brosi <brosi@informatik.uni-freiburg.de>

#include <stdio.h>
#include <unistd.h>
#include <algorithm>
#include <cassert>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iostream>
#include <sstream>
#include <string>
#include "pfaedle/Def.h"
#include "pfaedle/osm/OsmIdSet.h"

using pfaedle::osm::OsmIdSet;

size_t OsmIdSet::LOOKUPS = 0;

// _____________________________________________________________________________
OsmIdSet::OsmIdSet()
    : _closed(false),
      _sorted(true),
      _last(0),
      _smallest(-1),
      _biggest(0),
      _obufpos(0),
      _exact(false),
      _fsize(0) {
  _file = openTmpFile();

  _buffer = new unsigned char[BUFFER_S];
  _outBuffer = new unsigned char[BUFFER_S];
}

// _____________________________________________________________________________
OsmIdSet::~OsmIdSet() {
  if (_file >= 0) ::close(_file);
  delete[] _buffer;
  if (!_closed) delete[] _outBuffer;
}

// _____________________________________________________________________________
void OsmIdSet::add(osmid id) {
  if (_closed) throw std::exception();

  diskAdd(id);

  if (_last > id) _sorted = false;
  _last = id;
  if (id < _smallest) _smallest = id;
  if (id > _biggest) _biggest = id;
}

// _____________________________________________________________________________
void OsmIdSet::diskAdd(osmid id) {
  memcpy(_outBuffer + _obufpos, &id, 8);

  _obufpos += 8;

  if (_obufpos >= BUFFER_S) {
    ssize_t w = cwrite(_file, _outBuffer, BUFFER_S);
    _fsize += w;
    _obufpos = 0;
  }
}

// _____________________________________________________________________________
bool OsmIdSet::has(osmid id) const {
  LOOKUPS++;
  if (!_closed) close();

  // trivial cases
  if (id < _smallest || id > _biggest) {
    return false;
  }

  if (_exact) return getBit(id - _smallest);

  return std::binary_search(_ids.begin(), _ids.end(), id);
}

// _____________________________________________________________________________
void OsmIdSet::close() const {
  ssize_t w = cwrite(_file, _outBuffer, _obufpos);
  _fsize += w;
  delete[] _outBuffer;
  _closed = true;

  // if order was not sorted, sort now
  if (!_sorted) sort();

  buildFilter();

  // the ids are now held in memory, free the (already unlinked) tmp file
  ::close(_file);
  _file = -1;
}

// _____________________________________________________________________________
void OsmIdSet::buildFilter() const {
  size_t n = _fsize / 8;
  if (n == 0) return;

  uint64_t fullRange = _biggest - _smallest;
  fullRange += 1;

  _exact = false;
  if (fullRange / 64 <= n) {
    // build an exact dense lookup vector, would be smaller than sorted ids
    _exact = true;
  }

  if (_exact) {
    _filter.assign((fullRange + 63) / 64, 0);
  } else {
    _ids.reserve(n);
  }

  lseek(_file, 0, SEEK_SET);
  ssize_t r;

  // build either the lookup vector or the sorted id vector from the disk file
  while ((r = cread(_file, _buffer, BUFFER_S)) > 0) {
    for (ssize_t i = 0; i + 8 <= r; i += 8) {
      osmid id;
      memcpy(&id, _buffer + i, 8);
      if (_exact) {
        setBit(id - _smallest);
      } else {
        _ids.push_back(id);
      }
    }
  }
}

// _____________________________________________________________________________
void OsmIdSet::sort() const {
  // sort file via an external merge sort

  size_t parts = _fsize / SORT_BUFFER_S + 1;
  size_t partsBufSize = ((SORT_BUFFER_S / 8) / parts + 1) * 8;

  unsigned char* buf = new unsigned char[SORT_BUFFER_S];
  unsigned char** partbufs = new unsigned char*[parts];
  size_t* partpos = new size_t[parts];
  size_t* partsize = new size_t[parts];

  // sort the 'parts' number of file parts independently
  for (size_t i = 0; i < parts; i++) {
    partbufs[i] = new unsigned char[partsBufSize];
    partpos[i] = 0;
    partsize[i] = 0;
    lseek(_file, SORT_BUFFER_S * i, SEEK_SET);
    ssize_t n = read(_file, buf, SORT_BUFFER_S);
    if (n < 0) continue;
    qsort(buf, n / 8, 8, qsortCmp);
    lseek(_file, SORT_BUFFER_S * i, SEEK_SET);
    cwrite(_file, buf, n);

    memcpy(partbufs[i], buf, std::min<size_t>(n, partsBufSize));
    partsize[i] = n;
  }

  // now the individial parts are sorted
  int newFile = openTmpFile();

  for (size_t i = 0; i < _fsize; i += 8) {
    uint64_t smallest = UINT64_MAX;
    ssize_t smallestP = -1;

    // look for smallest element (not optimal, but running time is not
    // really critical here)
    for (size_t j = 0; j < parts; j++) {
      if (partpos[j] == partsize[j]) continue;  // bucket already empty
      if (*reinterpret_cast<uint64_t*>(
              &partbufs[j][partpos[j] % partsBufSize]) <= smallest) {
        smallestP = j;
        smallest = *reinterpret_cast<uint64_t*>(
            &partbufs[j][partpos[j] % partsBufSize]);
      }
    }

    assert(smallestP > -1);

    memcpy(buf + (i % SORT_BUFFER_S), &smallest, 8);

    if ((i % SORT_BUFFER_S) == SORT_BUFFER_S - 8 || i == _fsize - 8) {
      // write to output file
      cwrite(newFile, buf, i % SORT_BUFFER_S + 8);
    }

    partpos[smallestP] += 8;

    if (partpos[smallestP] % partsBufSize == 0) {
      lseek(_file, SORT_BUFFER_S * smallestP + partpos[smallestP], SEEK_SET);
      cread(_file, partbufs[smallestP], partsBufSize);
    }
  }

  // cleanup
  delete[] buf;
  for (size_t j = 0; j < parts; j++) delete[] partbufs[j];
  delete[] partbufs;
  delete[] partpos;
  delete[] partsize;

  ::close(_file);
  _file = newFile;
  _sorted = true;
}

// _____________________________________________________________________________
size_t OsmIdSet::cwrite(int f, const void* buf, size_t n) const {
  ssize_t w = write(f, buf, n);
  if (w < 0) {
    throw std::runtime_error("Could not write to tmp file.\n");
  }

  return w;
}

// _____________________________________________________________________________
size_t OsmIdSet::cread(int f, void* buf, size_t n) const {
  ssize_t w = read(f, buf, n);
  if (w < 0) {
    throw std::runtime_error("Could not read from tmp file.\n");
  }

  return w;
}

// _____________________________________________________________________________
int OsmIdSet::openTmpFile() const {
  const std::string& fname = util::getTmpFName("<tmp>", ".pfaedle-tmp", "");
  int file = open(fname.c_str(), O_RDWR | O_CREAT, 0666);

  // immediately unlink
  unlink(fname.c_str());

  if (file < 0) {
    std::cerr << "Could not open temporary file " << fname << std::endl;
    exit(1);
  }

#ifdef __unix__
  posix_fadvise(file, 0, 0, POSIX_FADV_SEQUENTIAL);
#endif
  return file;
}
