#include "reduction_matrix.h"

#include "obj.h"

#include <algorithm>
#include <cassert>

using namespace std;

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

//============================//
//  BRUSHING   AND            //
//     CUT GRAPH COMPUTATION  //
//============================//

vector<double> getAngleInFacet(const Mesh &m) {
	vector<double> angleInFacet(m.ncorners(), 0.);
	for(int f : m.facets()) {
		vec3 ref = m.points[m.v(f, 0)];
		ref.normalize();
		for(int i : {1, 2}) {
			const vec3 e = m.geom(m.h(f, i));
			angleInFacet[m.h(f, i)] = acos( (ref * e) / e.norm() );
		}
	}
	return angleInFacet;
}

vector<vec2> getAlpha(const Mesh &m, const vector<vec2> &uv, const std::vector<double> &angleInFacet) {
	std::vector<vec2> alpha(m.nfacets());
	for(int f : m.facets()) {
		const double l0 = m.geom(m.h(f, 0)).norm();
		const vec2 diff0 = uv[m.h(f, 1)] - uv[m.h(f, 0)];
		const vec2 diff1 = uv[m.h(f, 2)] - uv[m.h(f, 0)];
		const double ca = diff0[0] / l0;
		const double cb = diff0[1] / l0;
		const double l1 = - m.geom(m.h(f, 2)).norm();
		const double c1 = l1 * std::cos(angleInFacet[3*f+2]), s1 = l1 * std::sin(angleInFacet[3*f+2]);
		const double sa = (diff1[0] - ca*c1) / s1;
		const double sb = (diff1[1] - cb*c1) / s1;
		alpha[f].x = std::atan2(sa, ca);
		alpha[f].y = std::atan2(sb, cb);
		if(alpha[f].y <= alpha[f].x) alpha[f].y += 2.*M_PI;
		assert(alpha[f].x < alpha[f].y && alpha[f].y <= alpha[f].x + M_PI);
	}
	return alpha;
}

/*
void alpha2UV(Param &param, const std::vector<vec2> &alpha, const std::vector<double> &angleInFacet) {
	FOR(f, param.m.nfacets()) {
		const double ca = std::cos(alpha[f][0]), sa = std::sin(alpha[f][0]);
		const double cb = std::cos(alpha[f][1]), sb = std::sin(alpha[f][1]);
		const double l0 = param.sc.geom(3*f).norm();
		param.ff[f][0][0] = ca * l0;
		param.ff[f][0][1] = cb * l0;
		const double l1 = - param.sc.geom(3*f+2).norm();
		const double c1 = l1 * std::cos(angleInFacet[3*f+2]), s1 = l1 * std::sin(angleInFacet[3*f+2]);
		param.ff[f][1][0] = ca * c1 + sa * s1;
		param.ff[f][1][1] = cb * c1 + sb * s1;
	}
}

void compute_jumps0(Param &param, const std::vector<double> &angleInFacet, std::vector<vec2> &alpha) {
	param.zeroPJ.ptr->data.assign(param.m.ncorners(), false);
	std::vector<bool> seen(param.m.nfacets(), false);
	std::vector<int> Qring;
	std::vector<int> nz(param.m.nverts(), 0);
	for(int v : param.m.facets) ++ nz[v];
	const auto setZero = [&](int h)->void {
		param.jumps[h] = 0;
		param.zeroPJ[h] = true;
		int v = param.sc.from(h);
		if(--nz[v] == 1) Qring.push_back(v);
	};
	for(int f_seed = 0; f_seed < param.m.nfacets(); ++f_seed) if(!seen[f_seed]) {
		std::queue<int> Qtree;
		seen[f_seed] = true;
		Qtree.push(f_seed);
		while(!Qtree.empty()) {
			int f = Qtree.front();
			Qtree.pop();
			for(int fc = 0; fc < 3; ++fc) {
				int h = param.m.corner(f, fc);
				int h2 = param.sc.opposite(h);
				if(h2 == -1) {
					setZero(h);
					continue;
				}
				const int f2 = param.sc.facet(h2);
				const double theta = angleInFacet[h] - angleInFacet[h2] + M_PI;
				double best = 1e9;
				vec2 af = alpha[f] - vec2(theta, theta);
				FOR(j, 4) {
					const vec2 diff = (1. / (2. * M_PI)) * (af - alpha[f2]);
					const double p = std::round(.5 * (diff.x + diff.y));
					double d = std::abs(diff.x - p) + std::abs(diff.y - p);
					d = std::min(d, std::abs(diff.x - p-1) + std::abs(diff.y - p-1));
					d = std::min(d, std::abs(diff.x - p+1) + std::abs(diff.y - p+1));
					if(d < best) {
						best = d;
						param.jumps[h] = j;
					}
					std::swap(af.x, af.y);
					af.y += M_PI;
				}
				if(!seen[f2]) {
					if(param.jumps[h]&1) std::swap(alpha[f2][0], alpha[f2][1]);
					if((param.jumps[h]+1)&2) alpha[f2][0] -= M_PI;
					if(param.jumps[h]&2) alpha[f2][1] -= M_PI;
					if(param.jumps[h]==3) alpha[f2][0] -= 2.*M_PI;
					setZero(h);
					setZero(h2);
					seen[f2] = true;
					Qtree.push(f2);
				}
			}
		}
	}
	// Compute valences
	FOR(v, param.m.nverts()) {
		int h = param.sc.v2c[v], bh=-1, obh=-1;
		double ind = 2.*M_PI;
		do {
			const int ph = param.sc.prev(h);
			const double corner_angle = M_PI + angleInFacet[ph] - angleInFacet[h];
			ind += 2*M_PI * round(corner_angle / (2.*M_PI)) - corner_angle;
			const int oh = param.sc.opposite(h);
			if(oh == -1) bh = h;
			else {
				const int f = param.sc.facet(h), of = param.sc.facet(oh);
				const double theta = angleInFacet[h] - angleInFacet[oh] + M_PI;
				const double rot = alpha[f][0] - alpha[of][param.jumps[h]&1] - theta;
				const double pj = 2. * round(rot / M_PI) + (param.jumps[h]&1);
				ind -= theta + pj*M_PI_2;
			}
			if(param.sc.opposite(ph) == -1) obh = ph;
			h = param.sc.c2c[h];
		} while(h != param.sc.v2c[v]);
		if(bh != -1) {
			const int f = param.sc.facet(bh), of = param.sc.facet(obh);
			const double theta = angleInFacet[bh] - angleInFacet[obh] + M_PI;
			// TODO: compare the two branch orthogonal to the border
			const double rot = alpha[f][0] - alpha[of][0] - theta;
			ind -= theta + round(rot / M_PI_2)*M_PI_2;
		}
		ind /= 2.*M_PI;
		param.valence[v] = 4 - round(4.*ind);
	}
	// Remove some edges from cut graph
	while(!Qring.empty()) {
		int v = Qring.back();
		Qring.pop_back();
		if(param.valence[v] != 4 || param.sc.is_boundary_vert(v)) continue;
		int h = param.sc.v2c[v];
		while(param.zeroPJ[h]) h = param.sc.c2c[h];
		setZero(h);
		int h2 = param.sc.opposite(h);
		assert(h2 != -1);
		setZero(h2);
	}
}

void compute_jumps(Param &param) {
	vector<double> angleInFacet = getAngleInFacet(param.m, param.sc);
	vector<vec2> alpha = getAlpha(param, angleInFacet);
	compute_jumps0(param, angleInFacet, alpha);
	alpha2UV(param, alpha, angleInFacet);
}
*/