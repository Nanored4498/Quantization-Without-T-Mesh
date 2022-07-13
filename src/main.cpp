#include "mesh.h"
#include "cut_graph.h"
#include "decimation.h"
#include "reduction_matrix.h"
#include "quantization.h"

using namespace std;

ReductionBuilder constructM(const Mesh &m, const CutGraph &cg);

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

void writeEdges(const Mesh &m, const vector<bool> &show, const string &fileName) {
	Mesh out;
	for(const int h : m.corners()) if(show[h]) {
		out.h2v.push_back(out.points.size()); out.points.push_back(m.points[m.from(h)]);
		out.h2v.push_back(out.points.size()); out.points.push_back(m.points[m.to(h)]);
		out.h2v.push_back(out.points.size()); out.points.push_back(0.25 * (m.points[m.from(h)] + 3. * m.points[m.to(h)]));
	}
	vector<vec2> uv(out.ncorners());
	writeObj(fileName, out, uv);
} 

int main(int argc, const char* argv[]) {
	if(argc < 2) {
		cerr << "This executable requires one argument: the input seamless map file in obj format." << endl;
		return 1;
	}
	auto [m, seamless, feature] = readObj(argv[1]);
	m.compute_opp();
	CutGraph cg = compute_cut_graph(m, seamless);
	makeDelaunay(m, cg, seamless, feature);
	collapse(m, cg, seamless, feature);
	do { makeDelaunay(m, cg, seamless, feature); } while(collapse(m, cg, seamless, feature));
	writeObj("out.obj", m, seamless);
	vector<vec2i> quv = quantize(m, cg, seamless, feature);
	vector<vec2> quv2(m.ncorners());
	for(const int h : m.corners()) quv2[h] = quv[h];
	writeObj("q.obj", m, quv2);

	return 0;
}