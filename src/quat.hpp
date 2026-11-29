// *****************************************************************************************************************************
// quat.hpp
// Linear Math Libraries
// Quaternion Libraries
// Template definition for data type
// Author(s): Cory Douthat
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#ifndef QUAT_HPP_
#define QUAT_HPP_

#define _USE_MATH_DEFINES	// For PI definition
#include <cmath>
#include <cstring>
#include <type_traits>

#include "vec.hpp"
#include "mat.hpp"

template <typename T>
class Mat2;
template <typename T>
class Mat3;
template <typename T>
class Mat4;

// TODO: Check / maintain unit quaternion?

template <typename T = float>
class Quat
{
public:
    // DATA
    union
    {
        struct { T w; T x; T y; T z; };
        struct { T a; T b; T c; T d; };
        //struct { T a; T i; T j; T k; };
        T v[4];
    };

    // FUNCTIONS
    // Constructors
    Quat() : a(1), b(0), c(0), d(0) {}											// Constructor: initialize to identity
    Quat(const T& a2, const T& b2, const T& c2, const T& d2) : a(a2), b(b2), c(c2), d(d2) {}	    // Constructor: a, bi, cj, dk
    Quat(const Quat<T>& b2) { memcpy(this, &b2, sizeof(*this)); }			// Constructor: copy
    template <typename T2>
    explicit(!std::is_convertible_v<T2, T>) Quat(const Quat<T2>& b2) : a(T(b2.a)), b(T(b2.b)), c(T(b2.c)), d(T(b2.d)) {}	// Constructor: copy (conversion; explicit if T2 -> T is)

    // Basic Operators
    const Quat<T>& operator =(const Quat<T>& b);							// Operator =
    template <typename T2>
        requires std::is_convertible_v<T2, T>
    const Quat<T>& operator =(const Quat<T2>& b);							// Operator = (assignment/conversion)
    T& operator [](unsigned int i) { return v[i]; }							// Operator []
    const T& operator [](unsigned int i)const { return v[i]; }				// Operator [] const
    bool operator ==(const Quat<T>& b)const;								// Operator ==
    bool operator !=(const Quat<T>& b)const { return !(*this == b); }		// Operator !=
    // Quat Operators
    Quat<T> operator +(const Quat<T>& q2)const;								// Operator +
    Quat<T> operator -(const Quat<T>& q2)const;								// Operator -
    Quat<T> operator *(const Quat<T>& q2)const;								// Multiplication (non-commutative)
    //const Quat<T>& operator +=(const Quat<T> &q2) { return *this = *this + q2; }	// Operator +=
    //const Quat<T>& operator -=(const Quat<T> &a2) { return *this = *this - q2; }	// Operator -=
    // Scalar Operators
    // DANGEROUS - THESE DO NOT SCALE ROTATION
    Quat<T> operator *(T s)const;											// Operator * (scalar)
    Quat<T> operator /(T s)const;											// Operator / (scalar)
    // const Quat<T>& operator *=(T s) { return *this = *this * s; }			// Operator *= (scalar)
    // const Quat<T>& operator /=(T s) { return *this = *this / s; }			// Operator /= (scalar)
    // Other Member Functions
    Quat<T> conj()const;													// Conjugate of Quat
    Quat<T> inv()const;														// Inverse of Quat
    Quat<T> qexp()const;													// Calculate exponential (base e) of Quat
    Quat<T> qln()const;														// Calculate logarithm (base e) of Quat
    Quat<T> qpow(T x)const;													// Raise Quat to a power x
    T norm()const;															// Norm of Quat ||q||
    Quat<T> unit()const;													// Get unit Quat q/||q||
    const Quat<T>& unitize();												// Unitize Quat
    Quat<T> rotate(const Quat<T>& q2)const;									// Rotate vector in Quat format
    bool similar(const Quat<T>& b, T margin = 0.01)const;					// Check if Quats are similar
    const T* getData()const { return (const T*)(&v); }						// Get pointer to raw data

    static Quat<T> slerp(const Quat<T>& q1, const Quat<T>& q2, T t);		// Slerp (interpolation) between two Quats

    // Functions relating to vectors (Vec3)
//#ifdef VEC_HPP_
    Quat(T angle, const Vec3<T>& axis);										// Constructor: Axis-Angle
    Quat(const Vec4<T>& b) { memcpy(this->v, b.getData(), sizeof(*this)); }	// Constructor: 4D vector
    Vec3<T> operator *(const Vec3<T>& vec)const { return rotate(vec); }		// Operator * (Vec3)
    Vec3<T> rotate(const Vec3<T>& p)const;									// Rotate vector by quat
    Vec3<T> toEuler()const;													// To Euler angles (scaled Vec3)
    static Quat<T> fromEuler(const Vec3<T>& v);								// Generate from Euler angles (scaled Vec3)
//#endif

    // Functions relating to Matrices
//#ifdef MAT_HPP_
    //Quat(const Mat3<T> &b);												// Constructor: Mat3
    //Quat(const Mat4<T> &b);												// Constructor: Mat4
	static Quat<T> fromMat3(const Mat3<T>& m);								// Generate from a rotation matrix (must be orthonormal)
    Mat3<T> rotMat()const { return rotMat3(); }							    // Extract rotation matrix
    Mat3<T> rotMat3()const;													// Extract rotation matrix
    Mat4<T> rotMat4()const;													// Extract rotation matrix
//#endif
};

// Shortcut Types
typedef Quat<float> Quatf;
typedef Quat<double> Quatd;
typedef Quat<int> Quati;
typedef Quat<short> Quats;

// CONSTRUCTORS
// *****************************************************************************************************************************
//#ifdef VEC_HPP_
// Constructor: Axis-Angle
template <typename T>
Quat<T>::Quat(T angle, const Vec3<T>& axis)
{
	if (angle != T(0) && axis != Vec3<T>(0, 0, 0))
	{
		Vec3<T> r = axis.norm();
		T temp = sin(angle / 2);

		a = cos(angle / 2);
		b = temp * r.x;
		c = temp * r.y;
		d = temp * r.z;
	}
	else
	{
		a = 1;
		b = 0;
		c = 0;
		d = 0;
	}
}

//#endif

//#ifdef MAT_HPP_
//// Constructor: Mat3
//template <typename T>
//Quat<T>::Quat(const Mat3<T> &b)
//{
//	// TODO
//}
//
//// Constructor: Mat4
//template <typename T>
//Quat<T>::Quat(const Mat4<T> &b)
//{
//	// TODO
//}
//#endif

// BASIC OPERATORS
// *****************************************************************************************************************************
// Operator =
template <typename T>
const Quat<T>& Quat<T>::operator =(const Quat<T>& b)
{
	memcpy(this, &b, sizeof(*this));
	return *this;
}

// Operator = (assignment/conversion)
template <typename T>
template <typename T2>
	requires std::is_convertible_v<T2, T>
const Quat<T>& Quat<T>::operator =(const Quat<T2>& qb)
{
	a = T(qb.a);
	b = T(qb.b);
	c = T(qb.c);
	d = T(qb.d);

	return *this;
}

// Operator ==
template <typename T>
bool Quat<T>::operator ==(const Quat<T>& b)const
{
	return memcmp(this, &b, sizeof(*this)) == 0;
}


// QUATERNION OPERATORS
// *****************************************************************************************************************************
// Operator +
template <typename T>
Quat<T> Quat<T>::operator +(const Quat<T>& q2)const
{
	return Quat<T>(a + q2.a, b + q2.b, c + q2.c, d + q2.d);
}

// Operator -
template <typename T>
Quat<T> Quat<T>::operator -(const Quat<T>& q2)const
{
	return Quat<T>(a - q2.a, b - q2.b, c - q2.c, d - q2.d);
}

// Multiplication (non-commutative)
template <typename T>
Quat<T> Quat<T>::operator *(const Quat<T>& q2)const
{
	Quat<T> temp;

	temp.v[0] = v[0] * q2.v[0] - v[1] * q2.v[1] - v[2] * q2.v[2] - v[3] * q2.v[3];
	temp.v[1] = v[0] * q2.v[1] + v[1] * q2.v[0] + v[2] * q2.v[3] - v[3] * q2.v[2];
	temp.v[2] = v[0] * q2.v[2] - v[1] * q2.v[3] + v[2] * q2.v[0] + v[3] * q2.v[1];
	temp.v[3] = v[0] * q2.v[3] + v[1] * q2.v[2] - v[2] * q2.v[1] + v[3] * q2.v[0];

	return temp;
}

// SCALAR OPERATORS
// *****************************************************************************************************************************
// Operator * (scalar)
template <typename T>
Quat<T> Quat<T>::operator *(T s)const
{
	return Quat<T>(a * s, b * s, c * s, d * s);
}

// Operator / (scalar)
template <typename T>
Quat<T> Quat<T>::operator /(T s)const
{
	return Quat<T>(a / s, b / s, c / s, d / s);
}

// OTHER MEMBER FUNCTIONS
// *****************************************************************************************************************************
// Conjugate of Quat
template <typename T>
Quat<T> Quat<T>::conj()const
{
	return Quat<T>(a, -b, -c, -d);
}

// Inverse of Quat
template <typename T>
Quat<T> Quat<T>::inv()const
{
	// TODO: conj() only if unit quaternion:
	// TODO: check for this by tracking in a member variable?
	return conj();

	// TODO: (check) - Else non-unit quaternion
	//return Quat(a, -b, -c, -d) / (a*a + b*b + c*c + d*d);
}

// Calculate exponential (base e) of Quat
template <typename T>
Quat<T> Quat<T>::qexp()const
{
	// https://math.stackexchange.com/questions/939229/unit-quaternion-to-a-scalar-power

	// Check for zero quaternion / denominator == 0
	T len = norm();
	T len_xyz = sqrt(b * b + c * c + d * d);

	if (len == 0 || len_xyz == 0)
		return Quat<T>(1, 0, 0, 0);

	Quat<T> sgn = *this / len;

	return (Quat<T>(cos(len_xyz), 0, 0, 0) * exp(a) + sgn * sin(len_xyz));
}

// Calculate logarithm (base e) of Quat
template <typename T>
Quat<T> Quat<T>::qln()const
{
	// https://math.stackexchange.com/questions/939229/unit-quaternion-to-a-scalar-power

	T len = norm();
	T len_xyz = sqrt(x * x + y * y + z * z);

	// ln(0) is undefined, but best we can do is return a zero quat?
	if (len == 0 || len_xyz == 0)
		return Quat<T>(1, 0, 0, 0);

	T qa = log(len);

	Vec3<T> qv = (Vec3<T>(x, y, z) / len_xyz) * acos(a / len);

	return Quat<T>(qa, qv.x, qv.y, qv.z);
}

// Raise Quat to a power x
template <typename T>
Quat<T> Quat<T>::qpow(T x)const
{
	// https://math.stackexchange.com/questions/939229/unit-quaternion-to-a-scalar-power
	// TODO: Is this optimized?

	return (qln() * x).qexp();
}

// Norm of Quat ||q||
template <typename T>
T Quat<T>::norm()const
{
	// TODO: more efficient way?
	return sqrt(a * a + b * b + c * c + d * d);
}

// Get unit Quat q/||q||
template <typename T>
Quat<T> Quat<T>::unit()const
{
	T norm = this->norm();

	if (norm == 0)
		return Quat<T>();	// Identity quaternion
	else
		return *this / norm;
}

// Unitize this Quat
template <typename T>
const Quat<T>& Quat<T>::unitize()
{
	T norm = this->norm();

	if (norm == 0)
		return *this = Quat<T>();	// Identity quaternion
	else
		return *this = *this / norm;
}

// Rotate vector in Quat format
template <typename T>
Quat<T> Quat<T>::rotate(const Quat<T>& q2)const
{
	// TODO: Check if multiplier is a unit quaternion?
	// TODO: Optimize?
	return Quat<T>(*this * q2 * this->inv());
}

// Check if Quats are similar
template <typename T>
bool Quat<T>::similar(const Quat<T>& b, T margin)const
{
	return ((a - b.a <= margin) && (b - b.b <= margin) && (c - b.c <= margin) && (d - b.d <= margin));
}

// Slerp (interpolation) between two Quats
template <typename T>
Quat<T> Quat<T>::slerp(const Quat<T>& q1, const Quat<T>& q2, T t)
{
	// TODO: Need to check if they're unit quaternions?
	if (t > 1.0)
		t = 1.0;

	// Math results in zero quat if both are equal - not sure if that's correct
	if (t <= 0 || q1 == q2)
		return q1;

	if (t > 1)
		return q2;

	// https://en.wikipedia.org/wiki/Slerp#Quaternion_Slerp
	// TODO: may need to handle unitization more wholistically (not just this function) for rotation quats
	return (q1 * (q1.inv() * q2).qpow(t)).unitize();
}

//#ifdef VEC_HPP_
// Rotate vector by quat
template <typename T>
Vec3<T> Quat<T>::rotate(const Vec3<T>& p)const
{
	// TODO: Check if multiplier is a unit quaternion
	// TODO: Optimize?
	// TODO: Instead use formula from Wikipedia under "Used Methods": vnew = v + 2r x (r x v + wv)
	// https://en.wikipedia.org/wiki/Quaternions_and_spatial_rotation
	Quat<T> pq = Quat<T>(0, p.x, p.y, p.z);
	Quat<T> temp = rotate(pq);
	return Vec3<T>(temp.b, temp.c, temp.d);
}

// To Euler angles (scaled Vec3)
template <typename T>
Vec3<T> Quat<T>::toEuler()const
{
	Vec3<T> temp;
	// Based on code from Wikipedia article
	// https://en.wikipedia.org/wiki/Conversion_between_quaternions_and_Euler_angles
	T csqr = c * c;

	// roll (x-axis rotation)
	T t0 = T(2.0) * (a * b + c * d);
	T t1 = T(1.0) - T(2.0) * (b * b + csqr);
	temp.x = atan2(t0, t1);

	// pitch (y-axis rotation)
	T t2 = T(2.0) * (a * c - d * b);
	t2 = t2 > T(1.0) ? T(1.0) : t2;
	t2 = t2 < T(-1.0) ? T(-1.0) : t2;
	temp.y = asin(t2);

	// yaw (z-axis rotation)
	T t3 = T(2.0) * (a * d + b * c);
	T t4 = T(1.0) - T(2.0) * (csqr + d * d);
	temp.z = atan2(t3, t4);

	return temp;
}

// Generate Quat from Euler angles (scaled Vec3)
template <typename T>
Quat<T> Quat<T>::fromEuler(const Vec3<T>& v)
{
	T angle = v.len();
	if (angle != 0)
		return Quat<T>(angle, v / angle);
	else
		return Quat<T>();
}

// Generate Quat from a rotation matrix (inverse of Mat3::rot(q))
// Shepperd's method - branch on the largest diagonal term to avoid dividing by a small number
// Note: m must be a pure rotation (orthonormal, det +1) - scale/shear is not handled
template <typename T>
Quat<T> Quat<T>::fromMat3(const Mat3<T>& m)
{
	// r(i, j) = row i, column j (Mat3 is column major: get(col, row))
	const T r00 = m.get(0, 0), r01 = m.get(1, 0), r02 = m.get(2, 0);
	const T r10 = m.get(0, 1), r11 = m.get(1, 1), r12 = m.get(2, 1);
	const T r20 = m.get(0, 2), r21 = m.get(1, 2), r22 = m.get(2, 2);
	const T trace = r00 + r11 + r22;
	Quat<T> q;

	if (trace > T(0))
	{
		T s = sqrt(trace + T(1)) * T(2);	// 4w
		q.a = s / T(4);
		q.b = (r21 - r12) / s;
		q.c = (r02 - r20) / s;
		q.d = (r10 - r01) / s;
	}
	else if (r00 > r11 && r00 > r22)
	{
		T s = sqrt(T(1) + r00 - r11 - r22) * T(2);	// 4x
		q.a = (r21 - r12) / s;
		q.b = s / T(4);
		q.c = (r01 + r10) / s;
		q.d = (r02 + r20) / s;
	}
	else if (r11 > r22)
	{
		T s = sqrt(T(1) + r11 - r00 - r22) * T(2);	// 4y
		q.a = (r02 - r20) / s;
		q.b = (r01 + r10) / s;
		q.c = s / T(4);
		q.d = (r12 + r21) / s;
	}
	else
	{
		T s = sqrt(T(1) + r22 - r00 - r11) * T(2);	// 4z
		q.a = (r10 - r01) / s;
		q.b = (r02 + r20) / s;
		q.c = (r12 + r21) / s;
		q.d = s / T(4);
	}

	// Guard against drift from a slightly non-orthonormal input
	T n = q.norm();
	if (n != T(0))
	{
		q.a /= n; q.b /= n; q.c /= n; q.d /= n;
	}

	return q;
}

//#endif

//#ifdef MAT_HPP_
// Extract rotation matrix (Mat3)
template <typename T>
Mat3<T> Quat<T>::rotMat3()const
{
	return Mat3<T>(
		a * a + b * b - c * c - d * d, 2 * b * c - 2 * a * d, 2 * b * d + 2 * a * c,
		2 * b * c + 2 * a * d, a * a - b * b + c * c - d * d, 2 * c * d - 2 * a * b,
		2 * b * d - 2 * a * c, 2 * c * d + 2 * a * b, a * a - b * b - c * c + d * d
	);
}

// Extract rotation matrix (Mat4)
template <typename T>
Mat4<T> Quat<T>::rotMat4()const
{
	return Mat4<T>(
		a * a + b * b - c * c - d * d, 2 * b * c - 2 * a * d, 2 * b * d + 2 * a * c, 0,
		2 * b * c + 2 * a * d, a * a - b * b + c * c - d * d, 2 * c * d - 2 * a * b, 0,
		2 * b * d - 2 * a * c, 2 * c * d + 2 * a * b, a * a - b * b - c * c + d * d, 0,
		0, 0, 0, 1
	);
}
//#endif

#endif