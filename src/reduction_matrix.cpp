#include "reduction_matrix.h"

#include <algorithm>

using namespace std;

template<bool SUB>
LinExpr add(const LinExpr &e1, const LinExpr &e2) {
	LinExpr ans;
	int i = 0, j = 0;
	while(i < (int) e1.size() && j < (int) e2.size()) {
		if(e1[i].index < e2[j].index) ans.emplace_back(e1[i++]);
		else if(e1[i].index > e2[j].index) ans.emplace_back(SUB ? -e2[j++] : e2[j++]);
		else {
			const double a = SUB ? e1[i].a - e2[j].a : e1[i].a + e2[j].a;
			if(std::abs(a) > Coeff::EPS) ans.emplace_back(e1[i].index, a);
			++ i; ++ j;
		}
	}
	ans.coeffs.reserve(ans.size() + e1.size() + e2.size() - (i+j));
	ans.coeffs.insert(ans.end(), e1.begin()+i, e1.end());
	if(SUB) { while(j < (int) e2.size()) ans.emplace_back(-e2[j++]); }
	else ans.coeffs.insert(ans.end(), e2.begin()+j, e2.end());
	return ans;
}
LinExpr LinExpr::operator+(const LinExpr &e) const { return add<false>(*this, e); }
LinExpr LinExpr::operator-(const LinExpr &e) const { return add<true>(*this, e); }

void ReductionBuilder::sub(LinExpr &e, int ref) {
	LinExpr new_e;
	new_e.reserve(e.size());
	for(const Coeff &c : e) {
		if(isVar(c.index)) new_e.emplace_back(c);
		else {
			sub(lines[c.index], refSize[c.index]);
			refSize[c.index] -= ref;
			for(const Coeff &c2 : lines[c.index])
				new_e.emplace_back(c2.index, c.a * c2.a);
		}
	}
	sort(new_e.begin(), new_e.end(), [](const Coeff &a, const Coeff &b) { return a.index < b.index; } );
	int s = 0;
	for(int i = 0; i < (int) new_e.size();) {
		new_e[s] = new_e[i++];
		while(i < (int) new_e.size() && new_e[i].index == new_e[s].index) {
			new_e[s].a += new_e[i++].a;
			if(!new_e[s].isConstant()) refSize[new_e[s].index] -= ref;
		}
		if(!new_e[s].isNegligeable()) ++ s;
		else if(!new_e[s].isConstant()) refSize[new_e[s].index] -= ref;
	}
	new_e.resize(s);
	e = move(new_e);
}

void ReductionBuilder::addEquality(LinExpr &e) {
	sub(e, 0);
	if(e.isNull()) return;
	if(e.isConstant()) throw ImpossibleEquality(e[0].a);
	auto it = min_element(e.begin() + (e[0].isConstant() ? 1 : 0), e.end(),
				[&](const Coeff &a, const Coeff &b) { return refSize[a.index] < refSize[b.index]; }
			);
	for(; it+1 != e.end(); ++it) iter_swap(it, it+1);
	const int v = it->index;
	const double mul = -1. / it->a;
	e.pop_back();
	for(Coeff &c : e) {
		c.a *= mul;
		if(!c.isConstant()) refSize[c.index] += refSize[v];
	}
	lines[v] = move(e);
}