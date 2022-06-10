#pragma once

#include <iostream>
#include <cmath>

template<int D, typename V>
struct vec_base {
private:
	// Casting to V
	inline V& toV() { return *reinterpret_cast<V*>(this); }
	inline const V& toV() const { return *reinterpret_cast<const V*>(this); }

public:
	// Coordinate access
	inline const double& operator[](int i) const { return reinterpret_cast<const double*>(this)[i]; }
	inline double& operator[](int i) { return reinterpret_cast<double*>(this)[i]; }

	// Operators with scalar
	inline V& operator*=(double x) { for(int i = 0; i < D; ++i) (*this)[i] *= x; return toV(); }
	inline V operator*(double x) const { return V(toV()) *= x; }
	inline friend V operator*(double x, const vec_base &v) { return v * x; }

	// Operators with vectors
	inline V& operator-=(const V& other) { for(int i = 0; i < D; ++i) (*this)[i] -= other[i]; return toV(); }
	inline V operator-(const V& other) const { return V(toV()) -= other; }

	// Dot product
	inline double operator*(const V& other) { double d = 0.; for(int i = 0; i < D; ++i) d += (*this)[i]*other[i]; return d; }

	// Norm
	inline double norm2() const { double n2 = 0.; for(int i = 0; i < D; ++i) n2 += (*this)[i]*(*this)[i]; return n2; }
	inline double norm() const { return std::sqrt(norm2()); }
	inline V& normalize() { return *this *= 1. / norm(); }

	// Print
	friend std::ostream& operator<<(std::ostream &stream, const vec_base &v) {
		stream << '(' << v[0];
		for(int i = 1; i < D; ++i) stream << ", " << v[i];
		return stream << ')';
	}
};

struct vec2 : vec_base<2, vec2> {
	double x, y;
	vec2(double x=0., double y=0.): x(x), y(y) {}
};

struct vec3 : vec_base<3, vec3> {
	double x, y, z;
	vec3(double x=0., double y=0., double z=0.): x(x), y(y), z(z) {}
};

template<int n>
struct vec : vec_base<n, vec<n>> {
private:
	double tab[n];
};