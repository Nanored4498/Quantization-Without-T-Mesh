#include "decimation.h"
#include "quantization.h"
#include "inprint.h"

using namespace std;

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