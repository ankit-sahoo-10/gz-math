/*
 * Copyright (C) 2020 Open Source Robotics Foundation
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
#ifndef GZ_MATH_DETAIL_CAPSULE_HH_
#define GZ_MATH_DETAIL_CAPSULE_HH_

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <gz/math/Capsule.hh>
#include <gz/math/Cylinder.hh>
#include <gz/math/Helpers.hh>
#include <gz/math/Inertial.hh>

namespace gz::math
{
//////////////////////////////////////////////////
template<typename T>
Capsule<T>::Capsule(const T _length, const T _radius)
{
  this->length = _length;
  this->radius = _radius;
}

//////////////////////////////////////////////////
template<typename T>
Capsule<T>::Capsule(const T _length, const T _radius, const Material &_mat)
{
  this->length = _length;
  this->radius = _radius;
  this->material = _mat;
}

//////////////////////////////////////////////////
template<typename T>
T Capsule<T>::Radius() const
{
  return this->radius;
}

//////////////////////////////////////////////////
template<typename T>
void Capsule<T>::SetRadius(const T _radius)
{
  this->radius = _radius;
}

//////////////////////////////////////////////////
template<typename T>
T Capsule<T>::Length() const
{
  return this->length;
}

//////////////////////////////////////////////////
template<typename T>
void Capsule<T>::SetLength(const T _length)
{
  this->length = _length;
}

//////////////////////////////////////////////////
template<typename T>
const Material &Capsule<T>::Mat() const
{
  return this->material;
}

//////////////////////////////////////////////////
template<typename T>
void Capsule<T>::SetMat(const Material &_mat)
{
  this->material = _mat;
}

//////////////////////////////////////////////////
template<typename T>
bool Capsule<T>::operator==(const Capsule &_capsule) const
{
  return equal(this->radius, _capsule.Radius()) &&
    equal(this->length, _capsule.Length()) &&
    this->material == _capsule.Mat();
}

//////////////////////////////////////////////////
template<typename T>
std::optional< MassMatrix3<T> > Capsule<T>::MassMatrix() const
{
  // mass and moment of inertia of cylinder about centroid
  MassMatrix3<T> cylinder;
  cylinder.SetFromCylinderZ(this->material, this->length, this->radius);

  // mass and moment of inertia of hemisphere about centroid
  const T r2 = this->radius * this->radius;
  const T hemisphereMass = this->material.Density() *
      2. / 3. * GZ_PI * r2 * this->radius;
  // efunda.com/math/solids/solids_display.cfm?SolidName=Hemisphere
  const T ixx = 83. / 320. * hemisphereMass * r2;
  const T izz = 2. / 5.  * hemisphereMass * r2;
  MassMatrix3<T> hemisphere(hemisphereMass, Vector3<T>(ixx, ixx, izz),
                            Vector3<T>::Zero);;

  // Distance from centroid of cylinder to centroid of hemisphere,
  // since centroid of hemisphere is 3/8 radius from its flat base
  const T dz = this->length / 2. + this->radius * 3. / 8.;
  Inertial<T> upperCap(hemisphere, Pose3<T>(0, 0, dz, 0, 0, 0));
  Inertial<T> lowerCap(hemisphere, Pose3<T>(0, 0, -dz, 0, 0, 0));

  // Use Inertial class to add MassMatrix3 objects at different poses
  Inertial<T> capsule =
      Inertial<T>(cylinder, Pose3<T>::Zero) + upperCap + lowerCap;

  if (!capsule.MassMatrix().IsValid())
  {
    return std::nullopt;
  }

  return std::make_optional(capsule.MassMatrix());
}

//////////////////////////////////////////////////
template<typename T>
T Capsule<T>::Volume() const
{
  return GZ_PI * std::pow(this->radius, 2) *
         (this->length + 4. / 3. * this->radius);
}

namespace detail
{
//////////////////////////////////////////////////
/// \brief Volume and first moment of the part of the lower hemisphere
/// {|p| <= r, z <= 0} that is below the plane _n . p <= _offset.
/// \param[in] _r Radius of the hemisphere.
/// \param[in] _n Unit normal of the plane.
/// \param[in] _offset Offset of the plane along _n.
/// \param[out] _vol Volume of the part below the plane.
/// \param[out] _moment First moment of that part about the center of the
/// sphere, i.e. its volume times its centroid.
template<typename T>
void hemisphereBelowPlane(const T _r, const Vector3<T> &_n, const T _offset,
                          T &_vol, Vector3<T> &_moment)
{
  _vol = 0;
  _moment = Vector3<T>::Zero;

  const T r = _r;
  const T top = std::min(_offset, r);
  if (r <= 0 || top <= -r)
    return;

  const T nz = _n.Z();
  const T m = std::sqrt(std::max(static_cast<T>(0), 1 - nz * nz));

  // Horizontal plane: the part below it is a slab z in [lo, hi].
  if (m < static_cast<T>(1e-12))
  {
    T lo = -r;
    T hi = 0;
    if (nz > 0)
      hi = std::min(hi, _offset);
    else
      lo = std::max(lo, -_offset);
    if (hi <= lo)
      return;

    auto vol = [r](T _z) { return GZ_PI * (r * r * _z - _z * _z * _z / 3); };
    auto mz = [r](T _z)
    {
      return GZ_PI * (r * r * _z * _z / 2 - _z * _z * _z * _z / 4);
    };
    _vol = vol(hi) - vol(lo);
    _moment.Z(mz(hi) - mz(lo));
    return;
  }

  // Slice the hemisphere with planes parallel to the cutting plane, at a
  // signed distance s from the center. Each slice is a disk of radius
  // rho = sqrt(r^2 - s^2), cut by the line z = 0. In the slice, with u
  // measured along e (the direction of +z projected onto the plane), the
  // part with z <= 0 is u <= -c * s, with c = nz / m.
  //
  // The slice is a full disk when -c * s >= rho and empty when
  // -c * s <= -rho, which splits s at +/- a, a = r * m. For |s| < a it is
  // a circular segment. The volume and moments below are integrals of the
  // slice area and its first moment over s in [-r, top], done in closed
  // form.
  const Vector3<T> e = (Vector3<T>::UnitZ - _n * nz) / m;
  const T c = nz / m;
  const T absC = std::abs(c);
  // false for a vertical plane, where c = 0
  const bool tilted = absC > 0;
  const T signC = (c > 0) ? static_cast<T>(1) : static_cast<T>(-1);
  const T k = 1 + c * c;
  const T sqrtK = std::sqrt(k);
  const T a = r * m;
  const T r2 = r * r;
  const T a2 = a * a;

  T vol = 0;
  T momentN = 0;
  T momentE = 0;

  // Slices that are full disks: s in [-r, -a] if nz > 0, [a, r] if nz < 0.
  if (std::abs(nz) > 0)
  {
    T lo = (nz > 0) ? -r : a;
    T hi = std::min((nz > 0) ? -a : r, top);
    if (hi > lo)
    {
      auto vFull = [r2](T _s) { return GZ_PI * (r2 * _s - _s * _s * _s / 3); };
      auto mFull = [r2](T _s)
      {
        return GZ_PI * (r2 * _s * _s / 2 - _s * _s * _s * _s / 4);
      };
      vol += vFull(hi) - vFull(lo);
      momentN += mFull(hi) - mFull(lo);
    }
  }

  // Slices that are circular segments: s in [-a, a].
  const T lo = -a;
  const T hi = std::min(a, top);
  if (hi > lo)
  {
    // w = sqrt(r^2 - k s^2), written so that it is exactly 0 at s = +/- a
    auto w = [k, a](T _s)
    {
      return std::sqrt(std::max(static_cast<T>(0), k * (a - _s) * (a + _s)));
    };
    auto asinA = [a](T _s)
    {
      return std::asin(std::clamp(_s / a, static_cast<T>(-1),
                                  static_cast<T>(1)));
    };

    // Half angle of the segment, acos(c s / rho). atan2 keeps it exact at
    // the ends of the interval, where rho = |c s|. With c = 0 every slice
    // is a half disk.
    auto halfAngle = [c, tilted](T _s, T _w)
    {
      return tilted ? std::atan2(_w, c * _s) : static_cast<T>(GZ_PI / 2);
    };

    // Antiderivative of the segment area.
    auto vPart = [&](T _s)
    {
      const T ws = w(_s);
      const T g = halfAngle(_s, ws);
      T v = (r2 * _s - _s * _s * _s / 3) * g;
      if (tilted)
      {
        v += c * ws * ws * ws / (3 * k) - c * r2 * ws / (3 * k)
           - 2 * r2 * r / 3 * signC * std::atan(ws / (r * absC));
      }
      return v;
    };

    // Antiderivative of s times the segment area.
    auto mnPart = [&](T _s)
    {
      const T ws = w(_s);
      const T g = halfAngle(_s, ws);
      const T as = asinA(_s);
      T v = (r2 * _s * _s / 2 - _s * _s * _s * _s / 4) * g;
      if (tilted)
      {
        const T s2OverW = r2 / (2 * k * sqrtK) * as - _s * ws / (2 * k);
        const T oneOverW = as / sqrtK;
        v += c * r2 * (s2OverW - r2 * oneOverW) / 4
           + signC * r2 * r2 / 4 * std::atan2(absC * _s, ws);
        const T root = std::sqrt(std::max(static_cast<T>(0),
                                          (a - _s) * (a + _s)));
        v -= c * sqrtK * (_s / 8 * (2 * _s * _s - a2) * root
                          + a2 * a2 / 8 * as);
      }
      return v;
    };

    // Antiderivative of the first moment of the segment along e, which is
    // -2/3 (rho^2 - c^2 s^2)^(3/2) = -2/3 k^(3/2) (a^2 - s^2)^(3/2).
    auto mePart = [&](T _s)
    {
      const T root = std::sqrt(std::max(static_cast<T>(0),
                                        (a - _s) * (a + _s)));
      return -2 * k * sqrtK / 3 *
        (_s / 8 * (5 * a2 - 2 * _s * _s) * root
         + 3 * a2 * a2 / 8 * asinA(_s));
    };

    vol += vPart(hi) - vPart(lo);
    momentN += mnPart(hi) - mnPart(lo);
    momentE += mePart(hi) - mePart(lo);
  }

  _vol = vol;
  _moment = _n * momentN + e * momentE;
}

//////////////////////////////////////////////////
/// \brief Volume and first moment of the part of a capsule below a plane.
/// \param[in] _radius Radius of the capsule.
/// \param[in] _length Length of the cylindrical part of the capsule.
/// \param[in] _plane The plane.
/// \param[out] _vol Volume below the plane.
/// \param[out] _moment First moment of that volume about the center of
/// the capsule.
template<typename T>
void capsuleBelowPlane(const T _radius, const T _length,
                       const Plane<T> &_plane, T &_vol, Vector3<T> &_moment)
{
  _vol = 0;
  _moment = Vector3<T>::Zero;

  const T normalLength = _plane.Normal().Length();
  if (normalLength <= 0)
  {
    // Degenerate plane: every point is below it if the offset is not
    // negative, and none is otherwise.
    if (_plane.Offset() >= 0)
    {
      _vol = GZ_PI * _radius * _radius * (_length + 4 * _radius / 3);
    }
    return;
  }

  const Vector3<T> n = _plane.Normal() / normalLength;
  const T d = _plane.Offset() / normalLength;
  const T halfLen = _length / 2;

  // Cylinder in the middle
  Plane<T> unitPlane(n, d);
  Cylinder<T> cyl(_length, _radius);
  const T vCyl = cyl.VolumeBelow(unitPlane);
  _vol += vCyl;
  if (vCyl > 0)
  {
    auto covCyl = cyl.CenterOfVolumeBelow(unitPlane);
    if (covCyl.has_value())
      _moment += *covCyl * vCyl;
  }

  T v;
  Vector3<T> mom;

  // Bottom hemisphere, centered at (0, 0, -halfLen) and pointing down.
  hemisphereBelowPlane(_radius, n, d + n.Z() * halfLen, v, mom);
  _vol += v;
  _moment += mom + Vector3<T>(0, 0, -halfLen) * v;

  // Top hemisphere, centered at (0, 0, halfLen) and pointing up. Mirror it
  // in z so that it points down, along with the plane.
  const Vector3<T> nMirror(n.X(), n.Y(), -n.Z());
  hemisphereBelowPlane(_radius, nMirror, d - n.Z() * halfLen, v, mom);
  _vol += v;
  _moment += Vector3<T>(mom.X(), mom.Y(), -mom.Z())
           + Vector3<T>(0, 0, halfLen) * v;
}
}  // namespace detail

//////////////////////////////////////////////////
template<typename T>
T Capsule<T>::VolumeBelow(const Plane<T> &_plane) const
{
  if (this->radius <= 0 || this->length <= 0)
    return 0;

  T vol;
  Vector3<T> moment;
  detail::capsuleBelowPlane(this->radius, this->length, _plane, vol, moment);
  return std::clamp(vol, static_cast<T>(0), this->Volume());
}

//////////////////////////////////////////////////
template<typename T>
std::optional<Vector3<T>>
 Capsule<T>::CenterOfVolumeBelow(const Plane<T> &_plane) const
{
  if (this->radius <= 0 || this->length <= 0)
    return std::nullopt;

  T vol;
  Vector3<T> moment;
  detail::capsuleBelowPlane(this->radius, this->length, _plane, vol, moment);
  if (vol <= 0)
    return std::nullopt;

  return moment / vol;
}

//////////////////////////////////////////////////
template<typename T>
bool Capsule<T>::SetDensityFromMass(const T _mass)
{
  T newDensity = this->DensityFromMass(_mass);
  if (isnan(newDensity))
    return false;

  this->material.SetDensity(newDensity);
  return true;
}

/////////////////////////////////////////////////
template<typename T>
Vector3<T> Capsule<T>::Centroid() const
{
  return Vector3<T>::Zero;
}

//////////////////////////////////////////////////
template<typename T>
T Capsule<T>::DensityFromMass(const T _mass) const
{
  if (this->radius <= 0 || this->length <=0 || _mass <= 0)
    return std::numeric_limits<T>::quiet_NaN();

  return _mass / this->Volume();
}
}  // namespace gz::math
#endif  // GZ_MATH_DETAIL_CAPSULE_HH_
