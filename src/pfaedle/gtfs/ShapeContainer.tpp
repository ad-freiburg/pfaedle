// Copyright 2018, University of Freiburg,
// Chair of Algorithms and Data Structures.
// Authors: Patrick Brosi <brosi@informatik.uni-freiburg.de>

#include <iostream>
#include <string>

// ____________________________________________________________________________
template <typename T>
ShapeContainer<T>::ShapeContainer() : _lastBuff(0) {
  std::string f = util::getTmpFName("<tmp>", ".pfaedle-tmp", "");
  _storage.open(f, std::fstream::in | std::fstream::out | std::fstream::trunc);

  // immediately unlink
  unlink(f.c_str());

  if (!_storage.good()) {
    std::cerr << "Could not open temporary file " << f << std::endl;
    exit(1);
  }
}

// ____________________________________________________________________________
template <typename T>
ShapeContainer<T>::~ShapeContainer() {
  _storage << _writeBuffer.rdbuf();
  _storage.flush();
  _storage.close();
}

// ____________________________________________________________________________
template <typename T>
T* ShapeContainer<T>::add(const T& ent) {
  auto it = _shapes.find(ent.getId());
  if (it != _shapes.end()) return &it->second;
  return &_shapes.emplace(ent.getId(), T(ent.getId())).first->second;
}

// ____________________________________________________________________________
template <typename T>
bool ShapeContainer<T>::remove(const std::string& id) {
  // copy, as id may reference the key of the erased element
  std::string idCopy = id;
  return _shapes.erase(idCopy);
}

// ____________________________________________________________________________
template <typename T>
T* ShapeContainer<T>::get(const std::string& id) {
  if (!_storePts) return 0;
  auto it = _shapes.find(id);
  if (it == _shapes.end()) return 0;
  return &it->second;
}

// ____________________________________________________________________________
template <typename T>
const T* ShapeContainer<T>::get(const std::string& id) const {
  if (!_storePts) return 0;
  auto it = _shapes.find(id);
  if (it == _shapes.end()) return 0;
  return &it->second;
}

// ____________________________________________________________________________
template <typename T>
bool ShapeContainer<T>::has(const std::string& id) const {
  return _shapes.count(id);
}

// ____________________________________________________________________________
template <typename T>
size_t ShapeContainer<T>::size() const {
  return _shapes.size();
}

// ____________________________________________________________________________
template <typename T>
T* ShapeContainer<T>::add(const ad::cppgtfs::gtfs::Shape& s) {
  if (has(s.getId())) return getRef(s.getId());
  size_t size = s.getPoints().size();
  T* ret = add(T(s.getId()));

  if (_storePts) {
    ret->points.reserve(size);
    for (const auto& p : s.getPoints()) ret->addPoint(p);
  }

  _writeBuffer << s.getId();
  _writeBuffer.put(' ');
  _writeBuffer.write(reinterpret_cast<const char*>(&size), sizeof(size));

  for (const auto& p : s.getPoints()) {
    _writeBuffer.write(reinterpret_cast<const char*>(&p.lat), sizeof(p.lat));
    _writeBuffer.write(reinterpret_cast<const char*>(&p.lng), sizeof(p.lng));
    _writeBuffer.write(reinterpret_cast<const char*>(&p.travelDist),
                       sizeof(p.travelDist));
  }

  if (_writeBuffer.tellp() - _lastBuff > 1000 * 5000) {
    _lastBuff = _writeBuffer.tellp();
    _storage << _writeBuffer.rdbuf();
    _writeBuffer.clear();
  }

  return ret;
}

// ____________________________________________________________________________
template <typename T>
void ShapeContainer<T>::open() {
  _storage << _writeBuffer.rdbuf();
  _storage.flush();
  _writeBuffer.clear();

  _ptr = 0;
  _max = 0;
  _storage.clear();
  _storage.seekg(0, std::ios::beg);
}

// ____________________________________________________________________________
template <typename T>
bool ShapeContainer<T>::nextStoragePt(
    ad::cppgtfs::gtfs::flat::ShapePoint* ret) {
  while (_storage.good() && !_storage.fail()) {
    if (!_ptr) {
      _storage >> _curId;
      _storage.ignore();

      _storage.read(reinterpret_cast<char*>(&_max), sizeof(_max));
    }

    if (!_storage.good() || _storage.fail()) return false;

    _storage.read(reinterpret_cast<char*>(&ret->lat), sizeof(ret->lat));
    _storage.read(reinterpret_cast<char*>(&ret->lng), sizeof(ret->lng));
    _storage.read(reinterpret_cast<char*>(&ret->travelDist),
                  sizeof(ret->travelDist));

    ret->seq = _ptr + 1;
    ret->id = _curId;

    if (_ptr + 1 == _max)
      _ptr = 0;
    else
      _ptr++;

    if (!_storage.good() || _storage.fail()) return false;

    if (has(ret->id)) return true;
  }

  return false;
}

// ____________________________________________________________________________
template <typename T>
const T* ShapeContainer<T>::getRef(const std::string& id) const {
  auto it = _shapes.find(id);
  if (it == _shapes.end()) return 0;
  return &it->second;
}

// ____________________________________________________________________________
template <typename T>
T* ShapeContainer<T>::getRef(const std::string& id) {
  auto it = _shapes.find(id);
  if (it == _shapes.end()) return 0;
  return &it->second;
}
