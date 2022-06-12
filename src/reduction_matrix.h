#pragma once

#include "obj.h"

#include <vector>
#include <numeric>
#include <cstdio>
#include <cmath>

struct Coeff {
	int index;
	double a;
	static constexpr int ONE = -1;
	static constexpr double EPS = 1e-8;
	Coeff() = default;
	Coeff(int index, double a): index(index), a(a) {}
	inline bool isConstant() const { return index == ONE; }
	inline bool isNegligeable() const { return std::abs(a) < EPS; }
	inline Coeff operator-() const { return Coeff(index, -a); } 
};

struct LinExpr {
	LinExpr() = default;
	LinExpr(int i): coeffs(1, Coeff(i, 1.)) {}

	inline size_t size() const { return coeffs.size(); }
	inline void resize(size_t n) { return coeffs.resize(n); }
	inline void reserve(size_t n) { return coeffs.reserve(n); }
	
	inline Coeff& operator[](int i) { return coeffs[i]; }
	inline const Coeff& operator[](int i) const { return coeffs[i]; }

	typedef std::vector<Coeff>::iterator iterator;
	typedef std::vector<Coeff>::const_iterator const_iterator;
	inline iterator begin() { return coeffs.begin(); }
	inline iterator end() { return coeffs.end(); }
	inline const_iterator begin() const { return coeffs.begin(); }
	inline const_iterator end() const { return coeffs.end(); }

	inline bool isNull() const { return coeffs.empty(); }
	inline bool isConstant() const { return isNull() || (coeffs.size() == 1 && coeffs[0].isConstant()); }

	// Be carefull, the LinExpr must be ordered
	template<typename... Args>
	inline Coeff& emplace_back(Args&&... args) { return coeffs.emplace_back(std::forward<Args>(args)...); }
	inline void pop_back() { coeffs.pop_back(); }

	LinExpr operator+(const LinExpr &e) const;
	LinExpr operator-(const LinExpr &e) const;
	// inline LinExpr& operator+=(const LinExpr &e) { return (*this) = std::move(LinExpr(*this) + e); }
	// inline LinExpr& operator-=(const LinExpr &e) { return (*this) = std::move(LinExpr(*this) - e); }

	// LinExpr& operator+=(double x);
	// inline LinExpr& operator*=(double a) { if(a == 0.) clear(); else for(Coeff &c : *this) c.a *= a; return *this; }
	// LinExpr operator+(double x) const { return LinExpr(*this) += x; }
	// inline friend LinExpr operator*(double a, const LinExpr &e) {
	// 	if(a == 0.) return LinExpr();
	// 	LinExpr ae; ae.reserve(e.size());
	// 	for(const Coeff &c : e) ae.emplace_back(c.index, a*c.a);
	// 	return ae;
	// }

	// inline bool operator==(const LinExpr &e) const {
	// 	if(size() != e.size()) return false;
	// 	FOR(i, (int) size()) if((*this)[i] != e[i]) return false;
	// 	return true;
	// }
	// inline bool operator!=(const LinExpr &e) const { return !(*this == e); }

	// inline friend std::ostream& operator<<(std::ostream& os, const LinExpr& obj) {
	// 	FOR(i, (int) obj.size()) {
	// 		os << (i ? " + " : "") << obj[i].a;
	// 		if(obj[i].index != Coeff::ONE) os << ".X_" << obj[i].index;
	// 	}
	// 	return os;
	// }
private:
	std::vector<Coeff> coeffs;

	template<bool SUB> friend LinExpr add(const LinExpr &e1, const LinExpr &e2);
};

struct ImpossibleEquality : std::exception {
	ImpossibleEquality(double v) { sprintf(msg, "You tried to set an expression to zero while its value is already set to %f", v); }
	const char* what() const noexcept override { return msg; }
private:
	char msg[100];
};

struct ReductionBuilder {
	std::vector<LinExpr> lines;

	ReductionBuilder() = default;
	ReductionBuilder(int n): lines(n), refSize(n, 1) { iota(lines.begin(), lines.end(), 0); }

	inline int size() const { return lines.size(); }
	// inline void clear() { lines.clear(); refSize.clear(); }

	// inline void sub(LinExpr &e) { sub(e, 0); }
	inline void simplify(int v) { if(!isVar(v)) sub(lines[v], refSize[v]); }
	void addEquality(LinExpr &e);
	inline void addEquality(LinExpr &&e) { addEquality(e); }
	// inline bool isFixed(LinExpr &e) { sub(e); return e.empty() || (e.size() == 1 && e[0].index == Coeff::ONE); }

	// SparseMatrix getMatrix();


private:
	std::vector<int> refSize;

	inline bool isVar(int v) { return v == Coeff::ONE || (lines[v].size() == 1 && lines[v][0].index == v); } 
	void sub(LinExpr &e, int ref);
	// std::pair<int, int> compact();
};

//////////////////////////////////////////////////////

struct CutGraph {
	std::vector<bool> isCut;
	std::vector<int> jump;
	std::vector<int> valence;
	CutGraph(const Mesh &m): isCut(m.ncorners(), true), jump(m.ncorners()), valence(m.nverts()) {}
};

CutGraph compute_cut_graph(const Mesh &m, std::vector<vec2> &uv);

ReductionBuilder constructM(const Mesh &m, const CutGraph &cg);