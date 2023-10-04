// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#include "quantization.h"

#include <algorithm>
#include <random>
#include <cassert>
#include <numeric>
#include <functional>
#include <chrono>

using namespace std;
typedef long long ll;

template<typename T, typename C, typename ...U>
void heap_emplace(vector<T> &Q, const C &c, const U& ... u) {
	Q.emplace_back(u...); push_heap(Q.begin(), Q.end(), c);
}
template<typename T, typename C>
void heap_pop(vector<T> &Q, const C &c) {
    if(Q.size() > 1) {
	  typedef __decltype(c) _Cmp;
	  __gnu_cxx::__ops::_Iter_comp_iter<_Cmp> __cmp(_GLIBCXX_MOVE(c));
		std::__adjust_heap(Q.begin(), 0uL,
			 Q.size()-1, Q.back(), __cmp);
	}
	// pop_heap(Q.begin(), Q.end(), c);
	Q.pop_back();
}

void integrate(const TriMesh &m, const CutGraph &cg, vector<vec2i> &quv) {
	vector<bool> seen(m.ncorners(), false);
	function<void(int, vec2i)> dfs;
	dfs = [&](int h, vec2i val)->void {
		seen[h] = true;
		const vec2i add = quv[h];
		quv[h] = val;
		const int nh = m.next(h);
		if(!seen[nh]) dfs(nh, val + add);
		const int ph = m.prev_around_vertex(h);
		if(ph != -1 && !seen[ph]) dfs(ph, val.rotate90(4-cg.jump[h]));
	};
	for(const int h : m.corners()) if(!seen[h]) dfs(h, {0, 0});
}

vector<vec2i> quantize(const TriMesh &m, const CutGraph &cg, const vector<vec2> &uv, const vector<bool> &feature, bool coarsest) {
	vector<vec2i> quv(m.ncorners());
	mt19937 re;
	
	// Compute delta uv
	vector<vec2> duv(m.ncorners());
	for(const int h : m.corners()) duv[h] = uv[m.next(h)] - uv[h];
	
	// Has2BeNull
	vector<vec2b> has2BeNull(m.ncorners(), {false, false});
	for(const int h : m.corners()) if(feature[h])
		has2BeNull[h][int(abs(duv[h].y) < abs(duv[h].x))] = true;

	// DATA
	vector<int> bfsIdx(m.ncorners() << 2, 0);
	vector<int> pred(bfsIdx.size());
	vector<vec3> weight(8 * m.ncorners());
	vector<vec3> bfsDist(4 * m.ncorners());
	int bfsID = 0;

	// *****************
	// Usefull functions
	// *****************

	const auto getDet = [&](int h)->ll {
		const int nh = m.next(h);
		return (ll) quv[h].x * quv[nh].y - (ll) quv[h].y * quv[nh].x;
	};

	const auto getOp = [&](int oe, int d)->int {
		return (oe << 2) + (((d + cg.jump[oe]) & 0b11) ^ 0b10);
	};

	const vec2i addV[4] {{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
	const auto add = [&](int h, int d)->void { quv[h][d&1] += 1 - (d&2); };

	const auto getE = [&]()->double {
		double E = 0.;
		for(const int h : m.corners()) {
			const double dx = coarsest ? quv[h].x : quv[h].x - duv[h].x;
			const double dy = coarsest ? quv[h].y : quv[h].y - duv[h].y;
			const double duv_norm = max(2.e-4, duv[h].x*duv[h].x + duv[h].y*duv[h].y);
			E += (dx*dx + dy*dy) / duv_norm;
		}
		return E;
	};

	const auto computeW = [&](int h0)->void {
		const ll det0 = getDet(h0);
		for(const int h : {h0, m.next(h0), m.prev(h0)}) {
			// Check the update of det is valid
			for(const auto [h2, i] : { vec2i{m.next(h), 0}, vec2i{m.prev(h), 1} }) {
				const vec2 diff = coarsest ? vec2(quv[h2]) : quv[h2] - duv[h2];
				for(const int d : Range(4)) {
					const double dd = diff*addV[d];
					weight[((4*h+d)<<1)+i] = dd > .5 ? vec3{0., 0., 1. / (.5 + dd)} : vec3{0., (1. - dd), 0.};
					add(h, d);
					add(h2, d^2);
					const ll det1 = getDet(h);
					if(det0 <= 0 && det1 > det0) weight[((4*h+d)<<1)+i].x --;
					else if(det1 < min(det0, 1LL)) weight[((4*h+d)<<1)+i].x += 10;
					add(h2, d);
					add(h, d^2);
				}
			}
		}
	};

	// chrono::high_resolution_clock::duration emplDur {0};
	// chrono::high_resolution_clock::duration popDur {0};
	// chrono::high_resolution_clock::duration bfsDur {0};
	const auto bfs = [&](int ed0)->int {
		// bfsDur -= chrono::high_resolution_clock::now().time_since_epoch();
		++ bfsID;
		typedef pair<vec3, int> QEl;
		const auto Comp = [](const vec3 &a, const vec3 &b)->bool { return make_tuple(a.x, a.y, a.z) < make_tuple(b.x, b.y, b.z); };
		const auto Comp2 = [&](const QEl &a, const QEl &b)->bool { return !Comp(a.first, b.first); };
		static vector<QEl> Q; Q.clear();
		vec3 border_dist = { numeric_limits<double>::max(), 0., 0. };
		int border_opp = -1; // half-edge across which we leave the mesh
		Q.emplace_back(bfsDist[ed0] = {0., 0., 0.}, ed0);
		while(!Q.empty()) {
			// popDur -= chrono::high_resolution_clock::now().time_since_epoch();
			auto [dist, ed] = Q[0]; heap_pop(Q, Comp2);
			// popDur += chrono::high_resolution_clock::now().time_since_epoch();
			if(ed == -1) {
				// bfsDur += chrono::high_resolution_clock::now().time_since_epoch();
				return border_opp;
			}
			if(dist != bfsDist[ed]) continue;
			if(ed == ed0 && bfsIdx[ed] == bfsID) {
				// cout << dist << endl;
				// bfsDur += chrono::high_resolution_clock::now().time_since_epoch();
				return getOp(m.opp(ed>>2), ed&0b11);
			}
			// if(ed == getOp(m.opp(ed0>>2), ed0&0b11)) {
			// 	// cerr << "HERE" << endl;
			// 	return ed0;
			// }
			const int e = ed >> 2, d2 = (ed & 0b11)^0b10;
			for(const auto [e2, i] : { vec2i{m.next(e), 0}, vec2i{m.prev(e), 1} }) {
				if(has2BeNull[e2][d2&0b01]) continue;
				const vec3 new_dist = dist + weight[(ed<<1)+i];
				const int ed2 = (e2 << 2) + d2;
				const int oe2 = m.opp(e2);
				if(oe2 == -1) {
					if(border_dist.x < -5. || !Comp(new_dist, border_dist)) continue; // dist not lower
					pred[ed2] = ed;
					border_dist = new_dist;
					border_opp = ed2;
					// emplDur -= chrono::high_resolution_clock::now().time_since_epoch();
					heap_emplace(Q, Comp2, new_dist, -1);
					// emplDur += chrono::high_resolution_clock::now().time_since_epoch();
				} else {
					const int oed2 = getOp(oe2, d2);
					if(bfsIdx[oed2] == bfsID && (bfsDist[oed2].x < -5. || !Comp(new_dist, bfsDist[oed2]))) continue; // dist not lower
					pred[ed2] = ed;
					bfsIdx[oed2] = bfsID;
					bfsDist[oed2] = new_dist;
					// emplDur -= chrono::high_resolution_clock::now().time_since_epoch();
					heap_emplace(Q, Comp2, new_dist, oed2);
					// emplDur += chrono::high_resolution_clock::now().time_since_epoch();
				}
			}
		}
		// bfsDur += chrono::high_resolution_clock::now().time_since_epoch();
		return -1;
	};

	const auto getPath = [&](int ed0, int ed1, vector<int> &path)->bool {
		while(true) {
			if(bfsIdx[ed1] == -bfsID) {
				auto it = path.end()-2;
				while(*it != ed1) it -= 2;
				if(it != path.begin()) path.erase(path.begin(), it);
				return true;
			}
			path.push_back(ed1);
			bfsIdx[ed1] = -bfsID;
			path.push_back(ed1 = pred[ed1]);
			if(ed1 == ed0) return false;
			ed1 = getOp(m.opp(ed1>>2), ed1&0b11);
		}
	};

	// chrono::high_resolution_clock::duration findDur {0};
	const auto find_cycle = [&](int h, int d)->vector<int> {
		// findDur -= chrono::high_resolution_clock::now().time_since_epoch();
		int ed0 = (h << 2) + d;
		vector<int> path;
		int ed1 = bfs(ed0);
		if(ed1 == -1) { /*findDur += chrono::high_resolution_clock::now().time_since_epoch();*/ return {}; }
		if(getPath(ed0, ed1, path)) { /*findDur += chrono::high_resolution_clock::now().time_since_epoch();*/ return path; }
		const int ed0b = m.opp(h) == -1 ? -1 : getOp(m.opp(h), d);
		if(ed0b != -1 && ed1 != ed0b && ed1 != ed0) { // End on border
			for(const int ed : path) {
				add(ed>>2, ed&0b11);
				computeW(ed>>2);
			}
			ed1 = bfs(ed0b);
			for(const int ed : path) {
				add(ed>>2, (ed&0b11)^0b10);
				computeW(ed>>2);
			}
			if(ed1 == -1) return {};
			if(ed1 == ed0) path.clear();
			ed0 = ed0b;
			getPath(ed0, ed1, path);
		}
		{ /*findDur += chrono::high_resolution_clock::now().time_since_epoch();*/ return path; }
	};


	// chrono::high_resolution_clock::duration applyDur {0};
	const auto applyPath = [&](const vector<int> &path, double &E)->bool {
		if(path.empty()) return false;
		// applyDur -= chrono::high_resolution_clock::now().time_since_epoch();
		for(const int ed : path) add(ed>>2, ed&3);
		for(const int ed0 : path) if(getDet(ed0>>2) <= 0) {
			for(const int ed : path) add(ed>>2, (ed&3)^2);
			// applyDur += chrono::high_resolution_clock::now().time_since_epoch();
			return false;
		}
		const double E2 = getE();
		if(E2 < E) {
			for(const int ed : path) computeW(ed>>2);
			E = E2;
			// applyDur += chrono::high_resolution_clock::now().time_since_epoch();
			return true;
		}
		for(const int ed : path) add(ed>>2, (ed&3)^2);
		// applyDur += chrono::high_resolution_clock::now().time_since_epoch();
		return false;
	};

	// Init quantization
	double scale0 = 1.;
	const vector<vec2> duv0 = duv;
	const bool coarsest0 = coarsest;
	coarsest = false;
	while(true) {
		for(const int h : m.corners()) {
			duv[h] = scale0 * duv0[h];
			const int oh = m.opp(h);
			if(oh > h) continue;
			for(const int d : {0, 1}) quv[h][d] = round(duv[h][d]);
			if(quv[h] == vec2i{0, 0}) {
				if(abs(duv[h][0]) > abs(duv[h][1])) quv[h][0] = duv[h][0] < 0. ? -1 : 1; 
				else quv[h][1] = duv[h][1] < 0. ? -1 : 1; 
			}
			if(oh != -1) quv[oh] = - vec2i(quv[h]).rotate90(cg.jump[oh]);
		}
		vector<vec2i> sumF(m.nfacets(), {0, 0});
		for(const int h : m.corners()) sumF[m.f(h)] += quv[h];
		for(const int d0 : {0, 1}) for(const int f0 : m.facets()) {
			while(sumF[f0][d0] != 0) {
				const int fd0 = (f0<<2) | (sumF[f0][d0] < 0 ? 2 : 0) | d0;
				using QEl = pair<int, int>;
				vector<QEl> Q;
				vector<int> pred(4*m.nfacets()+1, -1);
				Q.emplace_back(0, fd0);
				pred[fd0] = -2;
				while(!Q.empty()) {
					const auto [dist, fd] = Q[0]; heap_pop(Q, greater<QEl>());
					const int f = fd >> 2, d = fd & 0b11;
					if(f == m.nfacets() || (((fd0^fd) != 0b10 || abs(sumF[f0][d0]) > 1) && ((d&0b10) ? sumF[f][d&0b01] > 0 : sumF[f][d&0b01] < 0))) {
						for(int hd = pred[fd]; hd != -2;) {
							const int h = hd >> 2, d = hd & 0b11;
							quv[h] += addV[d];
							sumF[m.f(h)] += addV[d];
							const int oh = m.opp(h);
							if(oh != -1) {
								const int d2 = (d + cg.jump[oh]) & 0b11;
								quv[oh] -= addV[d2];
								sumF[m.f(oh)] -= addV[d2];
							}
							hd = pred[(m.f(h)<<2) | (d^0b10)];
						}
						break;
					}
					for(const int h : m.hs(f)) {
						if(has2BeNull[h][d&1]) continue;
						if((quv[h] + addV[d^2]) == vec2i{0, 0}) continue;
						const int h2 = m.opp(h);
						const int f2 = h2 == -1 ? m.nfacets() : m.f(h2);
						const int fd2 = (f2<<2) | (h2 == -1 ? 0 : ((d+cg.jump[h2]) & 0b11));
						if(pred[fd2] != -1) continue;
						pred[fd2] = (h<<2) | (d^0b10);
						if(pred[fd] != -2) quv[m.opp(pred[fd]>>2)] += addV[d];
						quv[h] -= addV[d];
						const int det2 = getDet(h);
						if(pred[fd] != -2) quv[m.opp(pred[fd]>>2)] -= addV[d];
						quv[h] += addV[d];
						const int det = getDet(h);
						if(det2 <= 0 && det2 < det) heap_emplace(Q, greater<QEl>(), dist + (1-det2)*1000, fd2);
						else if(det <= 0 && det < det2) heap_emplace(Q, greater<QEl>(), dist-100*(1-det), fd2);
						else heap_emplace(Q, greater<QEl>(), dist+1, fd2);
					}
				}
			}
		}
		for(const int f : m.facets()) computeW(m.h(f, 0));
		ll invF = 0;
		for(const int f : m.facets()) invF += max(0LL, 1LL-getDet(m.h(f,0)));
		/*
		double E = getE();
		const auto applyPath0 = [&](const vector<int> &path, ll &invF, double &E)->bool {
			if(path.empty()) return false;
			for(const int ed : path) add(ed>>2, ed&3);
			ll invF2 = 0; double E2;
			for(const int f : m.facets()) invF2 += max(0LL, 1LL-getDet(m.h(f,0)));
			if(invF2 > invF) goto cancel_path;
			E2 = getE();
			if(invF2 < invF || E2 < E) {
				for(const int ed : path) computeW(ed>>2);
				invF = invF2;
				E = E2;
				return true;
			}
			cancel_path:
			for(const int ed : path) add(ed>>2, (ed&3)^2);
			return false;
		};
		int countBetter0 = 0, countBetter = 1;
		while(countBetter0 < countBetter) {
			countBetter0 = countBetter;
			for(const int f : m.facets()) if(getDet(m.h(f, 0)) <= 0) {
				for(const int h : m.hs(f)) for(const int d : Range(4)) if(getDet(m.h(f, 0)) <= 0 && !has2BeNull[h][d&1] && applyPath0(find_cycle(h, d), invF, E)) {
					cout << '\r' << scale0 << ' ' << invF << ' ' << E << "        ";
					if(((++ countBetter)%100) == 0) cout << '\n';
					break;
				}
			}
		}
		if(countBetter%100 != 0) cout << endl;
		*/
		if(invF == 0) break;
		scale0 *= sqrt(2.);
		if(scale0 > 1e3) {
			cerr << "Scaled snapping failed!!" << endl;
			exit(1);
		}
	}
	coarsest = coarsest0;
	duv = duv0;
	cout << "Scale: " << scale0 << endl;
	cerr << "SCALE: " << scale0 << endl;

	// Check features
	for(const int h : m.corners()) for(const int d : Range(2)) if(has2BeNull[h][d]) assert(quv[h][d] == 0);

	// Compute weights and E
	for(const int f : m.facets()) computeW(m.h(f, 0));
	double E = getE();
	cout << "Energy: " << E << endl;

	int countBetter0 = 0, countBetter = 1;
	vector<int> lastUpdt(m.ncorners(), 0);
	const auto update = [&](int h) {
		if(lastUpdt[h] == countBetter) return;
		lastUpdt[h] = countBetter;
		for(const int d : Range(4)) if(!has2BeNull[h][d&1])
			if(applyPath(find_cycle(h, d), E)) {
				cout << '\r' << E << "        ";
				if(((++ countBetter)%100) == 0) cout << '\n';
				#ifndef NDEBUG
				cerr << flush;
				#endif
				return;
			}
	};
	// random order for edges
	vector<int> order(m.ncorners()); iota(order.begin(), order.end(), 0);
	shuffle(order.begin(), order.end(), re);
	while(countBetter0 < countBetter) {
		// cout << "\rLOOP" << endl;
		countBetter0 = countBetter;
		shuffle(order.begin(), order.end(), re);
		for(const int h : order) update(h);
	}
	if(countBetter%100 != 0) cout << endl;
	// cout << "TIME FIND: " << findDur.count() << '\n';
	// cout << "TIME APPLY: " << applyDur.count() << '\n';
	// cout << "TIME EMPL: " << emplDur.count() << '\n';
	// cout << "TIME POP: " << popDur.count() << '\n';
	// cout << "TIME BFS: " << bfsDur.count() << '\n';

	// integrate quv
	integrate(m, cg, quv);

	return quv;
}