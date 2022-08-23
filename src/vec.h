#pragma once

#include <iostream>
#include <cmath>
#include <tuple>

template<int N, typename T, typename V>
struct vec_base {
#define _vecFOR for(int i = 0; i < N; ++i)
private:
	// Casting to V
	inline V& toV() { return *reinterpret_cast<V*>(this); }
	inline const V& toV() const { return *reinterpret_cast<const V*>(this); }

public:
	// Constructor
	vec_base() = default;
	template<typename U, typename W>
	vec_base(const vec_base<N, U, W> &other) { _vecFOR (*this)[i] = other[i]; }

	// Coordinate access
	inline const T& operator[](int i) const { return reinterpret_cast<const T*>(this)[i]; }
	inline T& operator[](int i) { return reinterpret_cast<T*>(this)[i]; }

	// Unary minus
	inline V operator-() const { V v; _vecFOR v[i] = -(*this)[i]; return v; }

	// Operators with scalar
	inline V& operator*=(T x) { _vecFOR (*this)[i] *= x; return toV(); }
	inline V operator*(T x) const { return V(toV()) *= x; }
	inline friend V operator*(T x, const vec_base &v) { return v * x; }
	inline V& operator/=(T x) { _vecFOR (*this)[i] /= x; return toV(); }
	inline V operator/(T x) const { return V(toV()) /= x; }

	// Operators with vectors
	template<typename W>
	inline V& operator+=(const W& other) { _vecFOR (*this)[i] += other[i]; return toV(); }
	template<typename U, typename W>
	inline auto operator+(const vec_base<N, U, W>& other) const {
		using TU = std::common_type_t<T, U>;
		if constexpr (std::is_same_v<TU, T>) return V(toV()) += other;
		if constexpr (std::is_same_v<TU, U>) return W(*this) += other;
	}
	template<typename W>
	inline V& operator-=(const W& other) { _vecFOR (*this)[i] -= other[i]; return toV(); }
	template<typename U, typename W>
	inline auto operator-(const vec_base<N, U, W>& other) const {
		using TU = std::common_type_t<T, U>;
		if constexpr (std::is_same_v<TU, T>) return V(toV()) -= other;
		if constexpr (std::is_same_v<TU, U>) return W(*this) -= other;
	}

	// Dot product
	template<typename U, typename W>
	inline auto operator*(const vec_base<N, U, W>& other) const { std::common_type_t<T, U> d = 0.; _vecFOR d += (*this)[i]*other[i]; return d; }

	// Equality
	inline bool operator==(const V& other) { _vecFOR if((*this)[i] != other[i]) return false; return true; }
	inline bool operator!=(const V& other) { _vecFOR if((*this)[i] != other[i]) return true; return false; }

	// Norm
	inline T norm2() const { T n2 = 0.; _vecFOR n2 += (*this)[i]*(*this)[i]; return n2; }
	inline T norm() const { return std::sqrt(norm2()); }
	inline V& normalize() { return *this *= 1. / norm(); }

	// Print
	friend std::ostream& operator<<(std::ostream &stream, const vec_base &v) {
		stream << '(' << v[0];
		for(int i = 1; i < N; ++i) stream << ", " << v[i];
		return stream << ')';
	}

	// Casting
	inline auto asTuple() const { return tuple_cast(std::make_index_sequence<N>{}); }
	inline auto asTuple() { return tuple_cast(std::make_index_sequence<N>{}); }
	inline operator auto() const { return asTuple(); }
	inline operator auto() { return asTuple(); }

private:
	template<std::size_t... I>
	inline auto tuple_cast(std::index_sequence<I...>) const { return std::tie(((const T *)this)[I]...); }
	template<std::size_t... I>
	inline auto tuple_cast(std::index_sequence<I...>) { return std::tie(((T*)this)[I]...); }
};

template <typename T>
struct vec2T : vec_base<2, T, vec2T<T>> {
	T x, y;
	vec2T() = default;
	vec2T(T x, T y=0.): x(x), y(y) {}
	template<typename U, typename W>
	vec2T(const vec_base<2, U, W> &other): vec_base<2, T, vec2T>(other) {}
	vec2T& rotate90(int r) {
		if(r&1) std::swap(x, y);
		if((r+1)&2) x = -x;
		if(r&2) y = -y;
		return *this;
	}
};
typedef vec2T<double> vec2;
typedef vec2T<int> vec2i;
typedef vec2T<bool> vec2b;

struct vec3 : vec_base<3, double, vec3> {
	double x, y, z;
	vec3() = default;
	vec3(double x, double y=0., double z=0.): x(x), y(y), z(z) {}
	template<typename U, typename W>
	vec3(const vec_base<3, U, W> &other): vec_base<3, double, vec3>(other) {}
};
