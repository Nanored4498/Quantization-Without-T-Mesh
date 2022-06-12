#include "reduction_matrix.h"

#include <algorithm>
#include <queue>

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

//============================//
//  BRUSHING   AND            //
//     CUT GRAPH COMPUTATION  //
//============================//

vector<double> getAngleInFacet(const Mesh &m) {
	vector<double> angleInFacet(m.ncorners(), 0.);
	for(int f : m.facets()) {
		vec3 ref = m.geom(m.h(f, 0));
		ref.normalize();
		for(int i : {1, 2}) {
			const vec3 e = m.geom(m.h(f, i));
			angleInFacet[m.h(f, i)] = acos( (ref * e) / e.norm() );
		}
		angleInFacet[m.h(f, 2)] *= -1.;
	}
	return angleInFacet;
}

vector<vec2> getAlpha(const Mesh &m, const vector<vec2> &uv, const vector<double> &angleInFacet) {
	vector<vec2> alpha(m.nfacets());
	for(int f : m.facets()) {
		const double l0 = m.geom(m.h(f, 0)).norm();
		const vec2 diff0 = uv[m.h(f, 1)] - uv[m.h(f, 0)];
		const double ca = diff0[0] / l0;
		const double cb = diff0[1] / l0;
		const double l1 = - m.geom(m.h(f, 2)).norm();
		const double c1 = l1 * cos(angleInFacet[m.h(f, 2)]), s1 = l1 * sin(angleInFacet[m.h(f, 2)]);
		const vec2 diff1 = uv[m.h(f, 2)] - uv[m.h(f, 0)];
		const double sa = (diff1[0] - ca*c1) / s1;
		const double sb = (diff1[1] - cb*c1) / s1;
		alpha[f].x = atan2(sa, ca);
		alpha[f].y = atan2(sb, cb);
		if(alpha[f].y <= alpha[f].x) alpha[f].y += 2.*M_PI;
	}
	return alpha;
}

CutGraph compute_cut_graph0(const Mesh &m, const std::vector<double> &angleInFacet, std::vector<vec2> &alpha, vector<vec2> &uv) {
	CutGraph cg(m);
	std::vector<bool> seen(m.nfacets(), false);
	std::vector<int> Qring;
	std::vector<int> nz(m.nverts(), 0); // nz[v] is the number of non cut graph half-edges starting at v
	for(int v : m.h2v) ++ nz[v];
	const auto setZero = [&](int h)->void {
		cg.isCut[h] = false;
		cg.jump[h] = 0;
		const int v = m.h2v[h];
		if(--nz[v] == 1) Qring.push_back(v);
	};
	for(const int f_seed : m.facets()) if(!seen[f_seed]) {
		queue<int> Qtree;
		seen[f_seed] = true;
		Qtree.push(f_seed);
		while(!Qtree.empty()) {
			const int f = Qtree.front(); Qtree.pop();
			for(int fc : Range(3)) {
				const int h = m.h(f, fc);
				const int h2 = m.opp(h);
				if(h2 == -1) {
					setZero(h);
					continue;
				}
				const int f2 = m.f(h2);
				const double theta = angleInFacet[h] - angleInFacet[h2] + M_PI;
				double best = numeric_limits<double>::max();
				vec2 af = alpha[f] - vec2(theta, theta);
				for(const int j : Range(4)) {
					const vec2 diff = (1. / (2. * M_PI)) * (af - alpha[f2]);
					const double p = std::round(.5 * (diff.x + diff.y));
					double d = std::abs(diff.x - p) + std::abs(diff.y - p);
					d = std::min(d, std::abs(diff.x - p-1) + std::abs(diff.y - p-1));
					d = std::min(d, std::abs(diff.x - p+1) + std::abs(diff.y - p+1));
					if(d < best) {
						best = d;
						cg.jump[h] = j;
					}
					std::swap(af.x, af.y);
					af.y += M_PI;
				}
				if(!seen[f2]) {
					if(cg.jump[h]&1) {
						swap(alpha[f2][0], alpha[f2][1]);
						for(const int i : Range(3)) swap(uv[m.h(f2, i)][0], uv[m.h(f2, i)][1]);
					}
					if((cg.jump[h]+1)&2) {
						alpha[f2][0] -= M_PI;
						for(const int i : Range(3)) uv[m.h(f2, i)][0] *= -1.;
					}
					if(cg.jump[h]&2) {
						alpha[f2][1] -= M_PI;
						for(const int i : Range(3)) uv[m.h(f2, i)][1] *= -1.;
					}
					if(cg.jump[h]==3) alpha[f2][0] -= 2.*M_PI;
					setZero(h);
					setZero(h2);
					seen[f2] = true;
					Qtree.push(f2);
				}
			}
		}
	}
	// Compute valences
	for(const int v : m.verts()) {
		int bh=-1, obh=-1;
		double ind = 2.*M_PI;
		for(const int h : m.one_ring(v)) {
			const int ph = m.prev(h);
			const double corner_angle = M_PI + angleInFacet[ph] - angleInFacet[h];
			ind += 2*M_PI * round(corner_angle / (2.*M_PI)) - corner_angle;
			const int oh = m.opp(h);
			if(oh == -1) bh = h;
			else {
				const int f = m.f(h), of = m.f(oh);
				const double theta = angleInFacet[h] - angleInFacet[oh] + M_PI;
				const double rot = alpha[f][0] - alpha[of][cg.jump[h]&1] - theta;
				const double pj = 2. * round(rot / M_PI) + (cg.jump[h]&1);
				ind -= theta + pj*M_PI_2;
			}
			if(m.opp(ph) == -1) obh = ph;
		}
		if(bh != -1) {
			const int f = m.f(bh), of = m.f(obh);
			const double theta = angleInFacet[bh] - angleInFacet[obh] + M_PI;
			// TODO: compare the two branch orthogonal to the border
			const double rot = alpha[f][0] - alpha[of][0] - theta;
			ind -= theta + round(rot / M_PI_2)*M_PI_2;
		}
		ind /= 2.*M_PI;
		cg.valence[v] = 4 - round(4.*ind);
	}
	// Remove some edges from cut graph
	while(!Qring.empty()) {
		const int v = Qring.back(); Qring.pop_back();
		if(cg.valence[v] != 4 || m.is_boundary_vert(v)) continue;
		int h = m.v2h(v);
		while(!cg.isCut[h]) h = m.next_around_vertex(h);
		setZero(h);
		const int h2 = m.opp(h);
		setZero(h2);
	}
	return cg;
}

CutGraph compute_cut_graph(const Mesh &m, vector<vec2> &uv) {
	vector<double> angleInFacet = getAngleInFacet(m);
	vector<vec2> alpha = getAlpha(m, uv, angleInFacet);
	CutGraph cg = compute_cut_graph0(m, angleInFacet, alpha, uv);
	return cg;
}

//============================//
//  CONSTRUCTION OF           //
//       REDUCTION MATRIX M   //
//============================//

ReductionBuilder constructM(const Mesh &m, const CutGraph &cg) {
	ReductionBuilder Mbuilder(2*m.ncorners());

	// Add equalities
	for(const int h : m.corners()) {
		int opp = m.opp(h);
		/*
		if(featureEdge[h] && opp < h) {
			const vec2 duv = ff_at_corner(sc.next(h)) - ff_at_corner(h);
			const int d = std::abs(duv.x) < std::abs(duv.y) ? 0 : 1;
			builder.addEquality(builder.lines[2*h+d] - builder.lines[2*sc.next(h)+d]);
		}
		*/
		if(opp == -1 || cg.isCut[h]) continue;
		opp = m.next(opp);
		for(int d : {0,1}) Mbuilder.addEquality(Mbuilder.lines[2*h+d] - Mbuilder.lines[2*opp+d]);
	}

	// Second step
	for(const int v : Range(Mbuilder.size())) Mbuilder.simplify(v);
	for(const int h : m.corners()) {
		Mbuilder.simplify(2*h);
		Mbuilder.simplify(2*h+1);
		if(!cg.isCut[h]) continue;
		const int opp = m.opp(h);
		if(opp < h) continue;
		const int nh = m.next(h);
		const int nopp = m.next(opp);
		LinExpr oppVecX = Mbuilder.lines[2*nopp]   - Mbuilder.lines[2*opp];
		LinExpr oppVecY = Mbuilder.lines[2*nopp+1] - Mbuilder.lines[2*opp+1];
		if(cg.jump[h]&1) swap(oppVecX, oppVecY);
		if((cg.jump[h]+1)&2) Mbuilder.addEquality(Mbuilder.lines[2*nh] - Mbuilder.lines[2*h] - oppVecX);
		else Mbuilder.addEquality(Mbuilder.lines[2*nh] - Mbuilder.lines[2*h] + oppVecX);
		if(cg.jump[h]&2) Mbuilder.addEquality(Mbuilder.lines[2*nh+1] - Mbuilder.lines[2*h+1] - oppVecY);
		else Mbuilder.addEquality(Mbuilder.lines[2*nh+1] - Mbuilder.lines[2*h+1] + oppVecY);
	}

	/*
	M = builder.getMatrix();
	int ml = 0;
	FOR(i, M.n()) ml = std::max(ml, M.offset[i+1] - M.offset[i]);
	std::cerr << M.m() << " / " << M.n() << "  nverts: " << m.nverts() << "  max len: " << ml << "  nCoeffs: " << M.mat.size() << std::endl;
	*/
	return Mbuilder;
}