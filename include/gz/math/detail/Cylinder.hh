/*
 * Copyright (C) 2018 Open Source Robotics Foundation
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
*/
#ifndef GZ_MATH_DETAIL_CYLINDER_HH_
#define GZ_MATH_DETAIL_CYLINDER_HH_

#include <algorithm>
#include <cmath>
#include <optional>
#include "gz/math/Cylinder.hh"
#include "gz/math/detail/WetVolume.hh"

namespace gz::math
{
//////////////////////////////////////////////////
template<typename T>
Cylinder<T>::Cylinder(const T _length, const T _radius,
    const Quaternion<T> &_rotOffset)
{
  this->length = _length;
  this->radius = _radius;
  this->rotOffset = _rotOffset;
}

//////////////////////////////////////////////////
template<typename T>
Cylinder<T>::Cylinder(const T _length, const T _radius,
    const Material &_mat, const Quaternion<T> &_rotOffset)
{
  this->length = _length;
  this->radius = _radius;
  this->material = _mat;
  this->rotOffset = _rotOffset;
}

//////////////////////////////////////////////////
template<typename T>
T Cylinder<T>::Radius() const
{
  return this->radius;
}

//////////////////////////////////////////////////
template<typename T>
void Cylinder<T>::SetRadius(const T _radius)
{
  this->radius = _radius;
}

//////////////////////////////////////////////////
template<typename T>
T Cylinder<T>::Length() const
{
  return this->length;
}

//////////////////////////////////////////////////
template<typename T>
void Cylinder<T>::SetLength(const T _length)
{
  this->length = _length;
}

//////////////////////////////////////////////////
template<typename T>
Quaternion<T> Cylinder<T>::RotationalOffset() const
{
  return this->rotOffset;
}

//////////////////////////////////////////////////
template<typename T>
void Cylinder<T>::SetRotationalOffset(const Quaternion<T> &_rotOffset)
{
  this->rotOffset = _rotOffset;
}

//////////////////////////////////////////////////
template<typename T>
const Material &Cylinder<T>::Mat() const
{
  return this->material;
}

//////////////////////////////////////////////////
template<typename T>
void Cylinder<T>::SetMat(const Material &_mat)
{
  this->material = _mat;
}

//////////////////////////////////////////////////
template<typename T>
bool Cylinder<T>::operator==(const Cylinder &_cylinder) const
{
  return equal(this->radius, _cylinder.Radius()) &&
    equal(this->length, _cylinder.Length()) &&
    this->material == _cylinder.Mat();
}

//////////////////////////////////////////////////
template<typename T>
bool Cylinder<T>::MassMatrix(MassMatrix3d &_massMat) const
{
  return _massMat.SetFromCylinderZ(
      this->material, this->length,
      this->radius, this->rotOffset);
}

//////////////////////////////////////////////////
template<typename T>
std::optional < MassMatrix3<T> > Cylinder<T>::MassMatrix() const
{
  gz::math::MassMatrix3<T> _massMat;

  if(!_massMat.SetFromCylinderZ(
      this->material, this->length,
      this->radius, this->rotOffset))
  {
    return std::nullopt;
  }
  else
  {
    return std::make_optional(_massMat);
  }
}

//////////////////////////////////////////////////
template<typename T>
T Cylinder<T>::Volume() const
{
  return GZ_PI * std::pow(this->radius, 2) *
         this->length;
}

namespace detail
{
//////////////////////////////////////////////////
/// \brief Volume and first moments of the part of a cylinder below a plane
/// that is neither horizontal nor vertical. The cylinder is centered at the
/// origin, with its axis along z.
/// \param[in] _r Radius of the cylinder.
/// \param[in] _length Length of the cylinder.
/// \param[in] _nxy Length of the xy part of the normal of the plane.
/// \param[in] _nz Z component of the normal of the plane.
/// \param[in] _d Offset of the plane.
/// \param[out] _vol Volume below the plane.
/// \param[out] _mPerp First moment along the xy part of the normal.
/// \param[out] _mZ First moment along z.
template<typename T>
void cylinderBelowPlane(const T _r, const T _length, const T _nxy,
                        const T _nz, const T _d,
                        T &_vol, T &_mPerp, T &_mZ)
{
  const T r = _r;
  const T halfLen = _length / 2;
  const T fullArea = GZ_PI * r * r;

  // The slice at height z is the part of a disk up to the signed distance
  // p(z) = (d - nz * z) / nxy from its center. Let s be the distance from
  // the end of the cylinder with the smallest p, then p = pLo + slope * s.
  const T slope = std::abs(_nz) / _nxy;
  const T pLo = _d / _nxy - slope * halfLen;
  const T pHi = _d / _nxy + slope * halfLen;
  const T sign = (_nz > 0) ? static_cast<T>(-1) : static_cast<T>(1);

  // Slices are empty for s < s1, and full disks for s > s2.
  const T zero = 0;
  const T s1 = (pLo >= -r) ? zero : std::min((-r - pLo) / slope, _length);
  const T s2 = (pHi <= r) ? _length : std::max((r - pLo) / slope, zero);

  _vol = fullArea * (_length - s2);
  _mPerp = 0;
  _mZ = sign * _vol * s2 / 2;

  const T pLoC = std::max(pLo, -r);
  const T pHiC = std::min(pHi, r);
  if (s1 >= s2)
    return;

  // Closed form, with antiderivatives in p.
  const T width = std::min(slope * (s2 - s1), 2 * r);
  if (width > r / 4)
  {
    const T dF = circSegAreaAntideriv(pHiC, r) - circSegAreaAntideriv(pLoC, r);
    const T dH = circSegPAntideriv(pHiC, r) - circSegPAntideriv(pLoC, r);
    const T dJ = r2p2_32_Antideriv(pHiC, r) - r2p2_32_Antideriv(pLoC, r);
    _vol += dF / slope;
    _mPerp -= 2 * dJ / (3 * slope);
    _mZ += (_d * dF - _nxy * dH) / (slope * _nz);
    return;
  }

  // The differences above lose all precision when p barely changes, so use
  // Gauss-Legendre quadrature instead. With q the distance from p to the
  // nearest edge of the disk, everything is smooth in v = sqrt(q), and 8
  // points are enough for this width.
  const bool lower = pLoC + pHiC <= 0;
  const T q0 = std::max(lower ? r + pLoC : r - pHiC, zero);
  const T v0 = std::sqrt(q0);
  const T v1 = std::sqrt(q0 + width);
  const T sumV = v0 + v1;
  if (sumV <= 0)
    return;

  constexpr double kNodes[] = {0.1834346424956498, 0.5255324099163290,
                               0.7966664774136267, 0.9602898564975363};
  constexpr double kWeights[] = {0.3626837833783620, 0.3137066458778873,
                                 0.2223810344533745, 0.1012285362903763};
  for (int i = 0; i < 8; ++i)
  {
    const T x = static_cast<T>((i % 2 ? 1 : -1) * kNodes[i / 2]);
    const T t = (1 + x) / 2;
    const T v = v0 + t * width / sumV;
    const T ds = static_cast<T>(kWeights[i / 2]) * (s2 - s1) * v / sumV;
    const T fromEdge = (s2 - s1) * t * (v + v0) / sumV;
    const T s = lower ? s1 + fromEdge : s2 - fromEdge;

    // Area of the segment between p and the nearest edge, which is
    // r^2 (angle - sin(angle)) / 2. Use a series for small angles.
    const T angle = 4 * std::asin(std::min(v / std::sqrt(2 * r),
                                           static_cast<T>(1)));
    const T a2 = angle * angle;
    const T diff = (angle < static_cast<T>(0.5)) ?
      angle * a2 / 6 * (1 - a2 / 20 * (1 - a2 / 42 * (1 - a2 / 72))) :
      angle - std::sin(angle);
    const T segment = r * r * diff / 2;
    const T area = lower ? segment : fullArea - segment;

    // Half of the chord
    const T half = v * std::sqrt(std::max(2 * r - v * v, zero));

    _vol += area * ds;
    _mPerp -= 2 * half * half * half / 3 * ds;
    _mZ += sign * area * (s - halfLen) * ds;
  }
}
}  // namespace detail

//////////////////////////////////////////////////
template<typename T>
T Cylinder<T>::VolumeBelow(const Plane<T> &_plane) const
{
  auto r = this->radius;
  auto halfLen = this->length / 2;

  if (r <= 0 || this->length <= 0)
    return 0;

  // Transform plane to Z-aligned cylinder frame
  auto localNormal =
    this->rotOffset.RotateVectorReverse(_plane.Normal());
  auto d = _plane.Offset();
  auto nx = localNormal.X();
  auto ny = localNormal.Y();
  auto nz = localNormal.Z();
  auto nxy = std::sqrt(nx * nx + ny * ny);
  auto fullArea = GZ_PI * r * r;

  // Horizontal plane (no radial component)
  if (nxy < 1e-15 * (std::abs(nz) + 1e-30))
  {
    if (std::abs(nz) < 1e-30)
      return (d >= 0) ? this->Volume() : 0;
    auto [zLo, zHi] = detail::horizontalZBounds(d, nz, halfLen);
    return fullArea * (zHi - zLo);
  }

  // Vertical plane (no axial component)
  if (std::abs(nz) < 1e-15 * nxy)
  {
    auto p = d / nxy;
    T area;
    if (p >= r) area = fullArea;
    else if (p <= -r) area = 0;
    else area = detail::circSegArea(p, r);
    return area * this->length;
  }

  // General case: both nxy > 0 and nz != 0
  T vol, mPerp, mZ;
  detail::cylinderBelowPlane<T>(r, this->length, nxy, nz, d, vol, mPerp, mZ);
  return vol;
}

//////////////////////////////////////////////////
template<typename T>
std::optional<Vector3<T>>
 Cylinder<T>::CenterOfVolumeBelow(const Plane<T> &_plane) const
{
  auto r = this->radius;
  auto halfLen = this->length / 2;

  if (r <= 0 || this->length <= 0)
    return std::nullopt;

  auto localNormal =
    this->rotOffset.RotateVectorReverse(_plane.Normal());
  auto d = _plane.Offset();
  auto nx = localNormal.X();
  auto ny = localNormal.Y();
  auto nz = localNormal.Z();
  auto nxy = std::sqrt(nx * nx + ny * ny);
  auto fullArea = GZ_PI * r * r;

  // Horizontal plane
  if (nxy < 1e-15 * (std::abs(nz) + 1e-30))
  {
    if (std::abs(nz) < 1e-30)
    {
      return (d >= 0) ? std::optional(this->Centroid()) : std::nullopt;
    }
    auto [zLo, zHi] = detail::horizontalZBounds(d, nz, halfLen);
    if (zHi <= zLo)
      return std::nullopt;
    auto cz = (zLo + zHi) / 2;
    return this->rotOffset.RotateVector(Vector3<T>(0, 0, cz));
  }

  // Vertical plane
  if (std::abs(nz) < 1e-15 * nxy)
  {
    auto p = d / nxy;
    T area;
    if (p >= r) area = fullArea;
    else if (p <= -r) area = 0;
    else area = detail::circSegArea(p, r);

    if (area <= 0)
      return std::nullopt;

    // Centroid z = 0 by symmetry.
    // Centroid in 2D normal direction:
    // m_perp = -(2/3)*(R^2-p^2)^(3/2) for |p| < R, else 0
    T cx = 0, cy = 0;
    if (std::abs(p) < r)
    {
      auto diff = r * r - p * p;
      auto mPerp = -(static_cast<T>(2) / 3) * diff * std::sqrt(diff);
      cx = (nx / nxy) * mPerp / area;
      cy = (ny / nxy) * mPerp / area;
    }
    return this->rotOffset.RotateVector(Vector3<T>(cx, cy, 0));
  }

  // General case
  T vol, mPerp, mZ;
  detail::cylinderBelowPlane<T>(r, this->length, nxy, nz, d, vol, mPerp, mZ);
  if (vol <= 0)
    return std::nullopt;

  auto centroid = Vector3<T>(
    nx / nxy * mPerp / vol, ny / nxy * mPerp / vol, mZ / vol);
  return this->rotOffset.RotateVector(centroid);
}

//////////////////////////////////////////////////
template<typename T>
bool Cylinder<T>::SetDensityFromMass(const T _mass)
{
  T newDensity = this->DensityFromMass(_mass);
  if (newDensity > 0)
    this->material.SetDensity(newDensity);
  return newDensity > 0;
}

/////////////////////////////////////////////////
template<typename T>
Vector3<T> Cylinder<T>::Centroid() const
{
  return Vector3<T>::Zero;
}

//////////////////////////////////////////////////
template<typename T>
T Cylinder<T>::DensityFromMass(const T _mass) const
{
  if (this->radius <= 0 || this->length <=0 || _mass <= 0)
    return -1.0;

  return _mass / this->Volume();
}
}  // namespace gz::math
#endif  // GZ_MATH_DETAIL_CYLINDER_HH_
