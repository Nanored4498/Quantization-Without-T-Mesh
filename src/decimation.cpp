#include "decimation.h"

#include <algorithm>
#include <numeric>

using namespace std;

void makeDelaunay(Mesh &m, CutGraph &cg, vector<vec2> &uv) {
	// Create a queue containing all haf-edges
	vector<int> Q(m.ncorners()); iota(Q.begin(), Q.end(), 0);
	vector<bool> inQ(m.ncorners(), true);
	// Process the queue
	while(!Q.empty()) {
		const int h = Q.back(); Q.pop_back();
		inQ[h] = false;

		/*
				b					 		     b
		 nh/       |\ph2                 ph2/        |\nh2
		  /_  /||    \                     /_   h2 \   \
		c	  h||h2  _ d       ===>      c     =====   _ d
		 \	   ||/   /                     \   \ h     /
		ph\|        /nh2			      nh\|        /ph
			   a                                 a
		*/

		// Early check
		const int h2 = m.opp(h);
		if(h2 == -1) continue; // Can't flip border
		const int ph = m.prev(h), ph2 = m.prev(h2);
		const int c = m.from(ph), d = m.from(ph2);
		if(c == d) continue; // Can't create flipped edge
		const auto existsHalfEdge = [&](int a, int b)->bool {
			return find_if(m.one_ring(a).begin(), m.one_ring(a).end(), [&](int h) { return m.to(h) == b; }) != m.one_ring(a).end();
		};
		if(existsHalfEdge(c, d) || existsHalfEdge(d, c)) continue; // Flipped edge already exist

		// We need to keep feature edges
		// if(uvExpr[h].x == uvExpr[nh].x || uvExpr[h].y == uvExpr[nh].y) continue; // can't flip feature

		// Check Delaunay criterion
		const auto getOppAngle = [&](int h)->double {
			vec2 u = uv[h];
			h = m.next(h);
			vec2 v = uv[h];
			h = m.next(h);
			u -= uv[h];
			v -= uv[h];
			return acos((u * v) / (u.norm() * v.norm()));
		};
		if(getOppAngle(h) + getOppAngle(h2) <= M_PI) continue;

		const int nh = m.next(h);
		const int nh2 = m.next(h2);

		// create a 0 jump between the two facets
		const int j = cg.jump[h];
		cg.jump[h] = cg.jump[h2] = 0;
		for(const int e : {nh2, ph2}) {
			const int oe = m.opp(e);
			if(oe == -1) continue;
			cg.jump[e ] = (cg.jump[e] + j) % 4;
			cg.jump[oe] = (4 - cg.jump[c]) % 4;
		}
		// if(j&1) vector<bool>::swap(has2BeInt[0].ptr->data[ph2], has2BeInt[1].ptr->data[ph2]);

		// Store new uvs
		const int a = m.from(h), b = m.from(h2);
		const vec2 aUV = uv[h];
		const vec2 bUV = uv[nh];
		const vec2 cUV = uv[ph];
		const vec2 dUV = bUV + (uv[ph2] - uv[h2]).rotate90(j);
		// const vec2Expr aEx = uvExpr[h];
		// const vec2Expr bEx = uvExpr[nh];
		// const vec2Expr cEx = uvExpr[ph];
		// const vec2Expr dEx = bEx + (uvExpr[ph2] -= uvExpr[h2]).rotate(j);
		// const bool aI[2] = { has2BeInt[0][h],   has2BeInt[1][h]   };
		// const bool bI[2] = { has2BeInt[0][nh],  has2BeInt[1][nh]  };
		// const bool cI[2] = { has2BeInt[0][ph],  has2BeInt[1][ph]  };
		// const bool dI[2] = { has2BeInt[0][ph2], has2BeInt[1][ph2] };

		// Flip and update uvs and jumps
		#define FLIP_UPDATE(_h_, _v_) m.h2v[_h_] = _v_; uv[_h_] = _v_##UV
		FLIP_UPDATE(h, d);
		FLIP_UPDATE(nh, c);
		FLIP_UPDATE(ph, a);
		FLIP_UPDATE(h2, c);
		FLIP_UPDATE(nh2, d);
		FLIP_UPDATE(ph2, b);
		#define FLIP_UPDATE_2(_h1_, _h2_) swap(cg.jump[_h1_],  cg.jump[_h2_]); swap(m.getOpp()[_h1_], m.getOpp()[_h2_])
		FLIP_UPDATE_2(ph, nh);
		FLIP_UPDATE_2(ph, ph2);
		FLIP_UPDATE_2(ph, nh2);
		for(const int e : {ph, ph2, nh, nh2}) m.getOpp()[m.opp(e)] = e;
		if(m.v2h(a) == h || m.v2h(a) == nh2) m.getV2H()[a] = ph;
		if(m.v2h(b) == nh || m.v2h(b) == h2) m.getV2H()[b] = ph2;
		if(m.v2h(c) == ph)  m.getV2H()[c] = nh;
		if(m.v2h(d) == ph2) m.getV2H()[d] = nh2;
	
		// Fill Q
		for(const int e : {ph, ph2, nh, nh2}) if(!inQ[e]) {
			inQ[e] = true;
			Q.push_back(e);
		}
	}
}