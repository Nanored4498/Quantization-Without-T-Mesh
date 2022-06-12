#include "obj.h"
#include "reduction_matrix.h"

using namespace std;

int main(int argc, const char* argv[]) {
	if(argc < 2) {
		cerr << "This executable requires one argument: the input seamless map file in obj format." << endl;
		return 1;
	}
	auto [m, seamless] = readObj(argv[1]);
	m.compute_opp();
	compute_cut_graph(m, seamless);

	writeObj("out.obj", m, seamless);

	return 0;
}