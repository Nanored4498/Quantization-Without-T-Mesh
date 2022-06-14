#include "cut_graph.h"

#include <queue>

using namespace std;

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
	vector<bool> seen(m.nfacets(), false);
	vector<int> Qring;
	vector<int> nz(m.nverts(), 0); // nz[v] is the number of non cut graph half-edges starting at v
	for(int v : m.h2v) ++ nz[v];
	const auto setZero = [&](int h)->void {
		cg.isCut[h] = false;
		cg.jump[h] = 0;
		const int v = m.from(h);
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
					double d = abs(diff.x - p) + abs(diff.y - p);
					d = min(d, abs(diff.x - p-1) + abs(diff.y - p-1));
					d = min(d, abs(diff.x - p+1) + abs(diff.y - p+1));
					if(d < best) {
						best = d;
						cg.jump[h] = j;
					}
					swap(af.x, af.y);
					af.y += M_PI;
				}
				if(!seen[f2]) {
					if(cg.jump[h]&1) swap(alpha[f2][0], alpha[f2][1]);
					if((cg.jump[h]+1)&2) alpha[f2][0] -= M_PI;
					if(cg.jump[h]&2) alpha[f2][1] -= M_PI;
					if(cg.jump[h]==3) alpha[f2][0] -= 2.*M_PI;
					for(const int i : Range(3)) uv[m.h(f2, i)].rotate90(cg.jump[h]);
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