#pragma once

#include <iostream>
#include <cmath>

template<int D, typename T, typename V>
struct vec_base {
private:
	// Casting to V
	inline V& toV() { return *reinterpret_cast<V*>(this); }
	inline const V& toV() const { return *reinterpret_cast<const V*>(this); }

public:
	// Coordinate access
	inline const T& operator[](int i) const { return reinterpret_cast<const T*>(this)[i]; }
	inline T& operator[](int i) { return reinterpret_cast<T*>(this)[i]; }

	// Operators with scalar
	inline V& operator*=(T x) { for(int i = 0; i < D; ++i) (*this)[i] *= x; return toV(); }
	inline V operator*(T x) const { return V(toV()) *= x; }
	inline friend V operator*(T x, const vec_base &v) { return v * x; }

	// Operators with vectors
	inline V& operator-=(const V& other) { for(int i = 0; i < D; ++i) (*this)[i] -= other[i]; return toV(); }
	inline V operator-(const V& other) const { return V(toV()) -= other; }

	// Dot product
	inline T operator*(const V& other) { T d = 0.; for(int i = 0; i < D; ++i) d += (*this)[i]*other[i]; return d; }

	// Norm
	inline T norm2() const { T n2 = 0.; for(int i = 0; i < D; ++i) n2 += (*this)[i]*(*this)[i]; return n2; }
	inline T norm() const { return std::sqrt(norm2()); }
	inline V& normalize() { return *this *= 1. / norm(); }

	// Print
	friend std::ostream& operator<<(std::ostream &stream, const vec_base &v) {
		stream << '(' << v[0];
		for(int i = 1; i < D; ++i) stream << ", " << v[i];
		return stream << ')';
	}
};

struct vec2 : vec_base<2, double, vec2> {
	double x, y;
	vec2(double x=0., double y=0.): x(x), y(y) {}
};

struct vec3 : vec_base<3, double, vec3> {
	double x, y, z;
	vec3(double x=0., double y=0., double z=0.): x(x), y(y), z(z) {}
};

template<int n>
struct vec : vec_base<n, double, vec<n>> {
private:
	double tab[n];
};