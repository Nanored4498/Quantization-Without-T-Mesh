#include "cut_graph.h"
#include "decimation.h"
#include "reduction_matrix.h"
#include "quantization.h"
#include "inprint.h"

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

void help(const char* prog) {
	cerr << "Usage: " << prog << " [OPTION] seamless_map.obj" << endl;
	cerr << "OPTION:" << endl;
	cerr << "\t-h: show this help." << endl;
	cerr << "\t-s `scale`: scale the input seamless map by `scale`." << endl;
}

int main(int argc, const char* argv[]) {
	// Read arguments
	if(argc < 2) {
		cerr << "This executable requires at least one argument: the input seamless map file in obj format." << endl;
		help(argv[0]);
		return 1;
	}
	double scale = 1.;
	for(int i = 1; i+1 < argc; ++i) {
		if(string(argv[i]) == "-s") scale = atof(argv[++i]);
		else if(string(argv[i]) == "-h") {
			help(argv[0]);
			return 0;
		}
	}

	// Read input
	auto [m, seamless, feature] = readObj(argv[argc-1]);
	for(vec2 &v : seamless) v *= scale;
	m.compute_opp();

	// Get cut graph
	CutGraph cg = compute_cut_graph(m, seamless);
	const Mesh fine = m;
	const vector<vec2> f_uv = seamless;

	// Decimation
	do { makeDelaunay(m, cg, seamless, feature); } while(collapse(m, cg, seamless, feature));
	writeObj("out.obj", m, seamless);

	// Quantization
	vector<vec2i> quv0 = quantize(m, cg, seamless, feature);
	vector<vec2> quv(quv0.begin(), quv0.end());
	writeObj("q.obj", m, quv);

	// Inprinting
	auto [fineQ, uvQ] = transfert_coarse_to_fine(fine, f_uv, m, seamless, quv);
	writeObj("fq.obj", fineQ, uvQ);

	return 0;
}