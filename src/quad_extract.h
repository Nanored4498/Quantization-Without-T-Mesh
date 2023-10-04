#pragma once

#include "mesh.h"
#include "projection.h"
#include <set>
#include <algorithm>
#include <array>
#include <map>

using namespace std;

vector<vec2> clip_poly_by_half_space(const vector<vec2> &poly, const vec2 &O, const vec2 &n) {
	constexpr double EPS = 1e-8;
	const int N = poly.size();
	vector<bool> in(N);
	for(const int i : Range(N)) in[i] = ((O - poly[i]) * n > EPS/2.);
	vector<vec2> ans;
	for(const int i : Range(N))
		if(in[i]) ans.push_back(poly[i]);
		else {
			for(const int j : {(i+N-1)%N, (i+1)%N}) if(in[j]) {
				const double c = clamp(((O - poly[j]) * n) / ((poly[i] - poly[j]) * n), 0., 1.);
				const vec2 P = (1. - c) * poly[j] + c * poly[i];
				if((P - poly[j]).norm2() > EPS*EPS) ans.push_back(P);
			}
		}
	if(ans.size() < 3) ans.clear();
	return ans;
}

vector<vec2> clip_poly_by_quad(const vector<vec2>& poly, const pair<int, int> &q) {
	vector<vec2> ans = poly;
	const vec2 P(q.first, q.second);
	const vec2 P2 = P + vec2(1., 1.);
	ans = clip_poly_by_half_space(ans, P, vec2(-1, 0));
	ans = clip_poly_by_half_space(ans, P, vec2(0, -1));
	ans = clip_poly_by_half_space(ans, P2, vec2(1, 0));
	ans = clip_poly_by_half_space(ans, P2, vec2(0, 1));
	return ans;
}

vec3 bary_coord(const vector<vec2> &tri, const vec2 &P) {
	vec3 C;
	for(const int e : Range(3)) {
		const vec2 u = tri[(e+1)%3] - P;
		const vec2 v = tri[(e+2)%3] - P;
		C[e] = max(1e-30, u.x*v.y - u.y*v.x);
	}
	return C /= (C[0]+C[1]+C[2]);
}

#include <iomanip>

QuadMesh extract_quads(const TriMesh &m, const vector<vec2> &uv) {
	vector<vec3> pts;
	vector<int> h2v, nxt;
	vector<bool> rmh;
	const double EPS = 5e-4;
	for(const int f : m.facets()) {
		set<pair<int, int>> qq;
		vector<pair<int, int>> Q;
		const int h0 = m.h(f, 0);
		if(abs(uv[h0].x - round(uv[h0].x)) < EPS) {
			for(const int x : {floorl(uv[h0].x-EPS), roundl(uv[h0].x)}) {
				if(abs(uv[h0].y - round(uv[h0].y)) < EPS) {
					Q.emplace_back(x, floorl(uv[h0].y-EPS));
					Q.emplace_back(x, roundl(uv[h0].y));
				} else Q.emplace_back(x, floorl(uv[h0].y));
			}
		} else {
			const int x = floorl(uv[h0].x);
			if(abs(uv[h0].y - round(uv[h0].y)) < EPS) {
				Q.emplace_back(x, floorl(uv[h0].y-EPS));
				Q.emplace_back(x, roundl(uv[h0].y));
			} else Q.emplace_back(x, floorl(uv[h0].y));
		}
		for(const auto &p : Q) qq.insert(p);
		vector<vec2> tri {uv[h0], uv[h0+1], uv[h0+2]};
		while(!Q.empty()) {
			const auto q = Q.back(); Q.pop_back();
			const vector<vec2> poly = clip_poly_by_quad(tri, q);
			if(poly.empty()) continue;
			for(const auto &q2 : {pair<int, int>{q.first-1, q.second}, {q.first+1, q.second}, {q.first, q.second-1}, {q.first, q.second+1}}) {
				if(qq.count(q2)) continue;
				qq.insert(q2);
				Q.push_back(q2);
			}
			const int h1 = h2v.size();
			for(const int i : Range(poly.size())) {
				const vec3 c = bary_coord(tri, poly[i]);
				h2v.push_back(pts.size());
				nxt.push_back(h2v.size());
				pts.push_back(m.points[m.h2v[h0]] * c[0] + m.points[m.h2v[h0+1]] * c[1] + m.points[m.h2v[h0+2]] * c[2]);
				rmh.push_back(true);
				const vec2 dp = poly[(i+1)%poly.size()] - poly[i];
				if(abs(dp.x) < 1e-8 && abs(poly[i].x - round(poly[i].x) < 1e-8)) rmh.back() = false;
				if(abs(dp.y) < 1e-8 && abs(poly[i].y - round(poly[i].y) < 1e-8)) rmh.back() = false;
			}
			nxt.back() = h1;
		}
	}

	//====================
	//== MERGE VERTICES ==
	//====================

	vector<int> g(pts.size(), -1);
	const auto comp = [](const vec3 &a, const vec3 &b) {
		return make_tuple(a.x, a.y, a.z) < make_tuple(b.x, b.y, b.z);
	};
	map<vec3, int, decltype(comp)> ps(comp);
	const auto merge = [&](int v, auto it) {
		const int u = it->second;
		auto node = ps.extract(it);
		node.key() = (pts[v] - g[u] * node.key()) / (1 - g[u]);
		ps.insert(++it, move(node));
		g[v] = u;
		-- g[u];
	};
	for(const int v : Range(pts.size())) {
		const vec3 &p = pts[v];
		const auto it0 = ps.lower_bound(p);
		for(auto it = it0; it != ps.end() && it->first.x < p.x+EPS; ++it)
			if((p - it->first).norm2() < EPS*EPS) {
				merge(v, it);
				break;
			}
		if(g[v] != -1) continue;
		for(auto it = it0; it != ps.begin() && (--it)->first.x > p.x-EPS;)
			if((p - it->first).norm2() < EPS*EPS) {
				merge(v, it);
				break;
			}
		if(g[v] != -1) continue;
		ps.emplace_hint(it0, p, v);
	}
	int nv = 0;
	for(const int v : Range(pts.size())) {
		if(g[v] < 0) g[v] = nv++;
		else g[v] = g[g[v]];
	}
	pts.resize(nv);
	for(int &v : h2v) v = g[v];
	for(const auto &[p, v] : ps) pts[g[v]] = p;
	nv = 0;
	g.resize(h2v.size(), -2);
	for(int h : Range(h2v.size())) if(g[h] == -2) {
		unordered_set<int> vs;
		const int h0 = h;
		bool ok = true;
		do {
			if(h2v[h] != h2v[nxt[h]]) {
				if(vs.count(h2v[h])) {
					ok = false;
					break;
				} else vs.insert(h2v[h]);
			}
			h = nxt[h];
		} while(h != h0);
		do {
			g[h] = ok && h2v[h] != h2v[nxt[h]] ? nv++ : -1;
			h = nxt[h];
		} while(h != h0);
	}
	for(int h : Range(h2v.size())) if(g[h] != -1) while(g[nxt[h]] == -1) nxt[h] = nxt[nxt[h]];
	for(int h : Range(h2v.size())) if(g[h] != -1) {
		h2v[g[h]] = h2v[h];
		nxt[g[h]] = g[nxt[h]];
		rmh[g[h]] = rmh[h];
	}
	h2v.resize(nv);
	nxt.resize(nv);
	rmh.resize(nv);

	{
	vector<bool> seenh(h2v.size(), false);
	ofstream out("out.obj");
	out << setprecision(numeric_limits<double>::max_digits10);
	for(const auto& p : pts) out << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
	for(int h : Range(h2v.size())) if(!seenh[h]) {
		out << "f ";
		while(!seenh[h]) {
			seenh[h] = true;
			out << h2v[h] + 1 << ' ';
			h = nxt[h];
		}
		out << "\n";
	}
	out.close();
	exit(0);
	}

	map<pair<int, int>, int> v2h;
	for(int h : Range(h2v.size())) if(rmh[h]) {
		rmh[h] = false;
		const int nh = nxt[h];
		const int u = h2v[h], v = h2v[nh];
		assert(u != v);
		if(v2h.count(make_pair(v, u))) {
			const int h2 = v2h[make_pair(v, u)];
			v2h.erase(make_pair(v, u));
			rmh[h] = rmh[h2] = true;
			const int nh2 = nxt[h2];
			int ph = nh, ph2 = nh2;
			while(nxt[ph] != h) ph = nxt[ph];
			while(nxt[ph2] != h2) ph2 = nxt[ph2];
			nxt[ph] = nh2;
			nxt[ph2] = nh;
		} else v2h[make_pair(u, v)] = h;
	} else {
		assert(h2v[h] != h2v[nxt[h]]);
		v2h[make_pair(h2v[h], h2v[nxt[h]])] = h;
	}


	{
	vector<bool> seenh(h2v.size(), false);
	ofstream out("out.obj");
	out << setprecision(numeric_limits<double>::max_digits10);
	for(const auto& p : pts) out << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
	for(int h : Range(h2v.size())) if(!seenh[h] && !rmh[h]) {
		out << "f ";
		while(!seenh[h]) {
			assert(!rmh[h]);
			seenh[h] = true;
			out << h2v[h] + 1 << ' ';
			h = nxt[h];
		}
		out << "\n";
	}
	out.close();
	exit(0);
	}

	for(int h : Range(h2v.size())) if(!rmh[h]) {
		int counter1 = 0;
		while(true) {
			if(++counter1 > 500) {
				cerr << "[Extraction] Error 1" << endl;
				exit(1);
			}
			const int h2 = nxt[h];
			const int u = h2v[h], v = h2v[h2], w = h2v[nxt[h2]];
			if(u == w) {
				rmh[h] = rmh[h2] = true;
				v2h.erase(make_pair(v, u));
				v2h.erase(make_pair(u, v));
				int h3 = nxt[h2];
				int counter2 = 0;
				while(nxt[h3] != h) {
					if(++counter2 > 200) {
						cerr << "[Extraction] Error 2" << endl;
						exit(1);
					}
					h3 = nxt[h3];
				}
				nxt[h3] = nxt[h2];
				h = h3;
				continue;
			}
			assert(v2h.count(make_pair(w, v)));
			const int h3 = v2h[make_pair(w, v)];
			const int h4 = nxt[h3];
			if(h2v[nxt[h4]] != u) break;
			rmh[h2] = rmh[h4] = true;
			v2h.erase(make_pair(v, w));
			v2h.erase(make_pair(v, u));
			v2h.erase(make_pair(u, v));
			v2h.erase(make_pair(w, v));
			nxt[h] = nxt[h2];
			nxt[h3] = nxt[h4];
			v2h[make_pair(u, w)] = h;
			v2h[make_pair(w, u)] = h3;
		}
	}

	vector<bool> rmv(pts.size(), true);
	for(int h : Range(h2v.size())) if(!rmh[h]) rmv[h2v[h]] = false;
	nv = 0;
	for(const int v : Range(pts.size())) if(!rmv[v]) pts[g[v] = nv++] = pts[v];
	for(int h : Range(h2v.size())) if(!rmh[h]) h2v[h] = g[h2v[h]];
	pts.resize(nv);


	// vector<bool> seenh(h2v.size(), false);
	// ofstream out("out.obj");
	// out << setprecision(numeric_limits<double>::max_digits10);
	// for(const auto& p : pts) out << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
	// for(int h : Range(h2v.size())) if(!seenh[h] && !rmh[h]) {
	// 	out << "f ";
	// 	while(!seenh[h]) {
	// 		assert(!rmh[h]);
	// 		seenh[h] = true;
	// 		out << h2v[h] + 1 << ' ';
	// 		h = nxt[h];
	// 	}
	// 	out << "\n";
	// }
	// out.close();
	// exit(0);

	QuadMesh qm;
	vector<bool> seenh(h2v.size(), false);
	qm.points = move(pts);
	for(int h : Range(h2v.size())) if(!seenh[h] && !rmh[h]) {
		const size_t s0 = qm.h2v.size();
		while(!seenh[h]) {
			assert(!rmh[h]);
			seenh[h] = true;
			qm.h2v.push_back(h2v[h]);
			h = nxt[h];
		}
		if(qm.h2v.size() != s0+4) {
			cerr << "[Extraction] Error 3" << endl;
			exit(1);
		}
	}
	qm.compute_opp();

	return qm;
}

void smooth_quads(QuadMesh &m, [[maybe_unused]] const TriMesh &m0) {
	BVH bvh(m0);
	for([[maybe_unused]] const int step : Range(10)) {
		const vector<vec3> P = m.points;
		for(const int v : m.verts()) {
			double tot_area = 0.;
			vec3 mean(0., 0., 0.);
			for(const int h : m.one_ring(v)) {
				const int f = m.f(h);
				vec3 g(0., 0., 0.);
				for(const int h : m.hs(f)) g += P[m.from(h)];
				g /= 4.;
				double area = 0.;
				for(const int h : m.hs(f)) area += cross(P[m.from(h)] - g, P[m.to(h)] - g).norm();
				tot_area += area;
				mean += area * g;
			}
			m.points[v] = bvh.project((5.*m.points[v] + mean / tot_area) / 6.);
			// m.points[v] = mean / tot_area;
		}
	}
}