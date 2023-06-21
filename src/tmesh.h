#include "mesh.h"
#include "cut_graph.h"
#include <queue>
#include <unordered_set>
#include <cassert>

using namespace std;

void tmesh(const TriMesh &m, vector<vec2> &uv/*, const int mti*/) {
	const double EPS = 1e-6;
	const double EPS_MERGE = 3e-1;
	CutGraph cg = compute_cut_graph(m, uv);
	using event = pair<double, vec2>;
	vector<vector<tuple<int, event, event>>> TL(m.nfacets());
	vector<tuple<int, int, double, vector<vec3>>> ls;
	using QEl = pair<double, int>;
	priority_queue<QEl, vector<QEl>, greater<QEl>> Q;
	vector<vec3> points;
	vector<bool> turnLeft;
	vector<vector<pair<double, int>>> steps;
	for(const int v : m.verts()) if(cg.isSingularity(v)) {
		unordered_set<int> vs;
		for(const int h : m.one_ring(v)) {
			const vec2 &a = uv[m.next(h)];
			const vec2 &b = uv[m.prev(h)];
			const vec2 &c = uv[h];
			for(const int d : Range(2)) {
				const double dx = b[d] - a[d];
				if(dx != 0.) {
					double t = (c[d] - a[d]) / dx;
					if(-EPS > t || t > 1.+EPS) continue;
					if(t < EPS) { if(vs.count(m.to(h))) continue; vs.insert(m.to(h)); t = EPS; }
					else if(t > 1-EPS) { if(vs.count(m.to(m.next(h)))) continue; vs.insert(m.to(m.next(h))); t = 1.-EPS; }
					const vec2 u1 = a * (1. - t) + b * t;
					const double t1 = abs(u1[d^1] - c[d^1]);
					TL[m.f(h)].emplace_back(ls.size(), event(0, c), event(t1, u1));
					Q.emplace(t1, ls.size());
					ls.emplace_back(m.next(h), d, t, vector<vec3>(1, m.points[v]));
					if(ls.size() >= 2 && get<0>(ls.back()) == get<0>(ls[ls.size()-2])) {
						if(get<2>(ls.back()) < get<2>(ls[ls.size()-2]))
							swap(ls.back(), ls[ls.size()-2]);
					}
					steps.emplace_back(1, make_pair(0., (int) points.size()));
				}
			}
		}
		points.push_back(m.points[v]);
		turnLeft.push_back(false);
	}
	// const double MT = .2*mti;
	while(!Q.empty()) {
		auto [ti, ind] = Q.top(); Q.pop();
		auto &[h, d, t, ps] = ls[ind];
		// Simulation
		{
			auto &tl = TL[m.f(h)];
			vector<double> stop(tl.size(), 1e9);
			vector<tuple<double, double, int, int>> inter;
			for(int i = 0; i < (int)tl.size(); ++i) {
				const double &tu0 = get<1>(tl[i]).first;
				const double tu = get<2>(tl[i]).first - tu0;
				const vec2 &u0 = get<1>(tl[i]).second;
				const vec2 u = get<2>(tl[i]).second - u0;
				const int d = abs(u.x) < abs(u.y);
				for(int j = 0; j < i; ++j) {
					const double &tv0 = get<1>(tl[j]).first;
					const double tv = get<2>(tl[j]).first - tv0;
					const vec2 v0 = get<1>(tl[j]).second;
					const vec2 v = get<2>(tl[j]).second - v0;
					const int d2 = abs(v.x) < abs(v.y);
					if(d == d2) {
						// continue;
						if((u[d] > 0) == (v[d] > 0)) continue;
						if(abs(u0[d^1]-v0[d^1]) > EPS_MERGE) continue;
						const double tt0 = max(tu0, tv0);
						const double tt1 = min(get<2>(tl[i]).first, get<2>(tl[j]).first);
						if(tt0 > tt1) continue;
						const double t = clamp((u0[d] + tv0/tv*v[d] - tu0/tu*u[d] - v0[d]) / (v[d]/tv - u[d]/tu), tt0, tt1);
						inter.emplace_back(t, t, i, j);
						inter.emplace_back(t, t, j, i);
						continue;
					}
					mat2 M(u, -v);
					const vec2 t12 = M.inv() * (v0-u0);
					if(-EPS > t12.x || t12.x > 1.+EPS) continue;
					if(-EPS > t12.y || t12.y > 1.+EPS) continue;
					assert((u0+t12.x*u - v0-t12.y*v).norm() < EPS);
					const double t1 = tu0 + clamp(t12.x, 0., 1.) * tu;
					const double t2 = tv0 + clamp(t12.y, 0., 1.) * tv;
					if(t1 < EPS && t2 < EPS) continue;
					assert(t1 != t2);
					if(t1 < t2) inter.emplace_back(t2, t1, j, i);
					else inter.emplace_back(t1, t2, i, j);
				}
			}
			sort(inter.begin(), inter.end());
			bool stp = false;
			for(const auto &[t1, t2, i, j] : inter) {
				if(t1 > stop[i] || t2 > stop[j]) continue;
				if(get<0>(tl[i]) == ind) {
					assert(get<2>(tl[i]).first == ti);
					stp = true;
					if(t1 == t2) {
						if(get<0>(tl[i]) < get<0>(tl[j])) ps.push_back(.5*(ps.back() + get<3>(ls[get<0>(tl[j])]).back()));
						else {
							ps.push_back(get<3>(ls[get<0>(tl[j])]).back());
							break;
						}
					} else {
						const vec3 &p0 = ps.back();
						const vec3 p = m.points[m.from(h)] * (1. - t) + m.points[m.to(h)] * t;
						const double tp = (t1 - get<1>(tl[i]).first) / (ti - get<1>(tl[i]).first);
						assert(0. <= tp && tp <= 1.);
						ps.push_back(p0 * (1. - tp) + p * tp);
					}
					steps[ind].emplace_back(t1, (int) points.size());
					steps[get<0>(tl[j])].emplace_back(t2, (int) points.size());
					const vec2 u = get<2>(tl[j]).second - get<1>(tl[j]).second;
					const vec2 v = get<1>(tl[i]).second - get<1>(tl[j]).second;
					points.push_back(ps.back());
					turnLeft.push_back(u.x * v.y - u.y * v.x > 0.);
					break;
				}
				stop[i] = t1;
			}
			if(stp) continue;
		}
		// if(ti > MT) {
		// 	const vec3 &p0 = ps.back();
		// 	const vec3 p = m.points[m.from(h)] * (1. - t) + m.points[m.to(h)] * t;
		// 	int i = TL[m.f(h)].size()-1;
		// 	while(get<0>(TL[m.f(h)][i]) != ind) --i;
		// 	const double tp = (MT - get<1>(TL[m.f(h)][i]).first) / (ti - get<1>(TL[m.f(h)][i]).first);
		// 	assert(0. <= tp && tp <= 1.);
		// 	ps.push_back(p0 * (1. - tp) + p * tp);
		// 	continue;
		// }
		ps.push_back(m.points[m.from(h)] * (1. - t) + m.points[m.to(h)] * t);
		h = m.opp(h);
		if(h == -1) continue;
		if(cg.jump[h]&1) d ^= 1;
		t = 1. - t;
		const vec2 &a = uv[h];
		const vec2 &b = uv[m.next(h)];
		const vec2 &c = uv[m.prev(h)];
		const vec2 x = a * (1. - t) + b * t;
		const double dx1 = a[d]-c[d];
		const double dx2 = c[d]-b[d];
		if(abs(dx1) > abs(dx2)) {
			t = (x[d] - c[d]) / dx1;
			if(-EPS > t || t > 1.+EPS) {
				t = (x[d] - b[d]) / dx2;
				h = m.next(h);
			} else h = m.prev(h);
		} else {
			t = (x[d] - b[d]) / dx2;
			if(-EPS > t || t > 1.+EPS) {
				t = (x[d] - c[d]) / dx1;
				h = m.prev(h);
			} else h = m.next(h);
		}
		assert(-EPS < t && t < 1.+EPS);
		t = clamp(t, EPS, 1.-EPS);
		const vec2 u1 = uv[h] * (1. - t) + uv[m.next(h)] * t;
		const double t1 = ti + abs(u1[d^1] - x[d^1]);
		assert(abs(u1[d]-x[d])<EPS);
		TL[m.f(h)].emplace_back(ind, event(ti, x), event(t1, u1));
		Q.emplace(t1, ind);
	}

	vector<int> h2v;
	vector<double> hl;
	vector<int> step_end(points.size(), -1);
	vector<pair<int, int>> succ;
	for(int si = 0; si < (int)steps.size(); ++si) {
		auto &ss = steps[si];
		sort(ss.begin(), ss.end());
		for(int i = 1; i < (int)ss.size(); ++i) {
			h2v.push_back(ss[i-1].second);
			h2v.push_back(ss[i].second);
			hl.push_back(ss[i].first - ss[i-1].first);
			ss[i-1].second = h2v.size()-2;
		}
		if(step_end[ss.back().second] == -1) step_end[ss.back().second] = si;
		else succ.emplace_back(steps[step_end[ss.back().second]].back().second, h2v.size()-1);
		ss.pop_back();
	}
	vector<int> nxt(h2v.size(), -1);
	vector<bool> fwd(h2v.size(), false);
	for(int si = 0; si < (int)steps.size(); ++si) {
		const auto &ss = steps[si];
		const int h0 = ss[0].second;
		if(si > 0 && h2v[h0] == h2v[steps[si-1][0].second]) nxt[h0^1] = steps[si-1][0].second;
		else {
			int sj = si;
			while(sj+1 < (int)steps.size() && h2v[h0] == h2v[steps[sj+1][0].second]) ++sj;
			nxt[h0^1] = steps[sj][0].second;
		}
		for(int i = 1; i < (int)ss.size(); ++i) {
			const int h = ss[i].second;
			const int v = h2v[h];
			const int sj = step_end[v];
			assert(sj != -1);
			const int h2 = steps[sj].back().second;
			if(turnLeft[v]) {
				nxt[h-2] = h2+1;
				nxt[h+1] = h-1;
				nxt[h2] = h;
				fwd[h+1] = true;
			} else {
				nxt[h-2] = h;
				nxt[h+1] = h2+1;
				nxt[h2] = h-1;
				fwd[h-2] = true;
			}
		}
	}
	vector<int> new_ind_h(h2v.size(), -1), new_ind_v(points.size(), 0);
	for(auto [a, b] : succ) {
		assert(a < b);
		new_ind_h[b] = a;
		new_ind_h[b^1] = a^1;
		new_ind_v[h2v[b]] = -1;
		h2v[a^1] = h2v[b^1];
		nxt[a] = nxt[b];
		fwd[a] = fwd[b];
		hl[a/2] += hl[b/2];
	}
	int H = 0, V = 0;
	for(int i = 0; i < (int) new_ind_h.size(); ++i)
		if(new_ind_h[i] == -1) {
			new_ind_h[i] = H;
			h2v[H] = h2v[i];
			nxt[H] = nxt[i];
			fwd[H] = fwd[i];
			hl[H/2] = hl[i/2];
			++ H;
		} else new_ind_h[i] = new_ind_h[new_ind_h[i]];
	for(int i = 0; i < (int) new_ind_v.size(); ++i)
		if(!new_ind_v[i]) {
			new_ind_v[i] = V;
			points[V] = points[i];
			++ V;
		}
	points.resize(V);
	h2v.resize(H);
	nxt.resize(H);
	fwd.resize(H);
	hl.resize(H/2);
	for(int &v : h2v) v = new_ind_v[v];
	for(int &h : nxt) h = new_ind_h[h];

	vector<int> h2f(H, -1);
	vector<int> f2h;
	for(int h = 0; h < H; ++h) if(h2f[h] == -1) {
		const int h0 = h;
		do {
			h2f[h] = f2h.size();
			h = nxt[h];
		} while(h != h0);
		f2h.push_back(h);
	}
	const int F = f2h.size();

	cerr << new_ind_v.size() << ' ' << new_ind_h.size()/2 << "  ==>>  " << V << ' ' << H/2 << ' ' << F << endl;


	//////////////////
	// QUANTIZATION //
	//////////////////

	vector<int> sides(2*F, 0);
	vector<int> x(H/2, 0);
	vector<int> h2s(H);
	vector<vector<int>> Rows(4*F);
	vector<double> weight(H);

	// vector<int> bfsIdx(H, 0), pred(H);
	// vector<double> dist(H);
	// int bfsID = 0;
	// const auto find_cycle = [&](int e, int a) {
	// 	++ bfsID;
	// 	using QEl = pair<double, int>;
	// 	priority_queue<QEl, vector<QEl>, greater<QEl>> Q;
	// 	Q.emplace(0., 2*e);
	// 	while(!Q.empty()) {
	// 		auto [d, h] = Q.top(); Q.pop();
	// 		if(h/2 == e) break;
	// 	}
	// };

	// TODO: Improve weights and energy
	const auto computeW = [&](int e) {
		const double diff = x[e] - hl[e];
		weight[2*e] = diff < -.5 ? 1. / (.5 - diff) : H * (1.5 + diff);
		weight[2*e+1] = diff > .5 ? 1. / (.5 + diff) : H * (1.5 - diff);
	};

	for(int f = 0; f < F; ++f) {
		int h = f2h[f];
		int r = 0;
		do {
			Rows[4*f+r].push_back(h);
			h2s[h] = r;
			if(!fwd[h]) r = (r+1)%4;
			h = nxt[h];
		} while(h != f2h[f]);
	}
	for(int e = 0; e < H/2; ++e) computeW(e);
	// int PN = F;


	{
		// ofstream out("out_" + to_string(mti) + ".obj");
		ofstream out("out.obj");
		int V = 1;
		for(const auto &l : ls) {
			for(const vec3 &v : get<3>(l)) out << "v " << v[0] << ' ' << v[1] << ' ' << v[2] << '\n';
			out << 'l';
			for(const int v : Range(V, V+get<3>(l).size())) out << ' ' << v;
			out << '\n';
			V += get<3>(l).size();
		}
		out.close();
	}

	{
		ofstream out("out2.obj");
		for(const vec3 &v : points) out << "v " << v[0] << ' ' << v[1] << ' ' << v[2] << '\n';
		for(int i = 0; i < (int)h2v.size(); i += 2) out << "l " << h2v[i]+1 << ' ' << h2v[i+1]+1 << '\n';
		vector<bool> seen(H, false);
		int vt = 0;
		for(int h = 0; h < H; ++h) if(!seen[h]) {
			const int h0 = h;
			vec2 pos(0., 0.), add(1., 0.);
			do {
				out << "vt " << pos.x << ' ' << pos.y << '\n';
				pos += hl[h/2] * add;
				if(!fwd[h]) add.rotate90(1);
				h = nxt[h];
			} while(h != h0);
			out << "f";
			do {
				seen[h] = true;
				out << ' ' << h2v[h]+1 << '/' << (++vt);
				h = nxt[h];
			} while(h != h0);
			out << '\n';
		}
		out.close();
	}

	if(false) {
		ofstream out("out3.obj");
		int V = 1;
		for(int h = 0; h < H; ++h) if(!fwd[h]) {
			const vec3 a = .5 * (points[h2v[h]] + points[h2v[h^1]]);
			const int h2 = nxt[h];
			const vec3 b = .5 * (points[h2v[h2]] + points[h2v[h2^1]]);
			out << "v " << a[0] << ' ' << a[1] << ' ' << a[2] << '\n';
			out << "v " << b[0] << ' ' << b[1] << ' ' << b[2] << '\n';
			out << "l " << V << ' ' << V+1 << '\n';
			V += 2;
		}
		out.close();
	}
}