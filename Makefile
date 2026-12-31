CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -march=native -Wall -Wextra -Wno-unused-parameter -pthread
INC = -Iinclude
HDR = $(wildcard include/perseus/*.hpp)

all: perseus

perseus: src/perseus.cpp $(HDR)
	$(CXX) $(CXXFLAGS) $(INC) src/perseus.cpp -o perseus

portable: src/perseus.cpp $(HDR)
	$(CXX) $(subst -march=native,,$(CXXFLAGS)) $(INC) src/perseus.cpp -o perseus

test: perseus
	python3 tests/run_tests.py

# the discrete-gradient and planar cubical engines against the classic one (barcodes over F_2, F_3, F_5, Q;
# certificates)
test-cubical: tests/t_cubical_morse.cpp tests/t_cubical_planar.cpp $(HDR)
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_cubical_morse.cpp -o t_cubical_morse
	./t_cubical_morse 300
	PERSEUS_LONG_COLUMN=0 ./t_cubical_morse 100
	$(CXX) -std=c++17 -O2 -Wall $(INC) tests/t_bitcol.cpp -o t_bitcol
	./t_bitcol 100
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_cubical_planar.cpp -o t_cubical_planar
	./t_cubical_planar 400
	PERSEUS_PLANAR_COMPRESS=1 ./t_cubical_planar 200 2
	$(CXX) -std=c++17 -O2 -Wall $(INC) tests/t_cubes.cpp -o t_cubes
	./t_cubes 600

# chain complexes over Z, simplicial sets, integral outputs, magnitude homology, Laurent coefficients, dense Smith forms
test-chain: tests/t_chain.cpp tests/t_magnitude.cpp tests/t_laurent.cpp tests/t_howell.cpp tests/t_smith.cpp $(HDR)
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_chain.cpp -o t_chain
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_magnitude.cpp -o t_magnitude
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_laurent.cpp -o t_laurent
	./t_chain 200 && ./t_magnitude && ./t_laurent 60
	$(CXX) -std=c++17 -O2 -Wall $(INC) tests/t_exact.cpp -o t_exact
	./t_exact 2000
	$(CXX) -std=c++17 -O2 -Wall -Wextra $(INC) tests/t_howell.cpp -o t_howell
	./t_howell 2000
	$(CXX) -std=c++17 -O2 -Wall -Wextra $(INC) tests/t_smith.cpp -o t_smith
	./t_smith 1500

# Cech / alpha filtrations in R^3 against a brute-force Cech complex over F_2, F_3 and Q (generic, lattice,
# cospherical, coplanar, collinear and duplicated inputs), d o d = 0 over Z, invariances
test-cech: tests/t_cech_robust.cpp tests/t_cech_plane.cpp tests/t_cech_dense.cpp tests/t_cech_h1.cpp tests/t_cech3.cpp tests/t_cechd.cpp $(HDR)
	$(CXX) -std=c++17 -O2 -Wall -Wno-psabi -pthread $(INC) tests/t_cech_h1.cpp -o t_cech_h1
	./t_cech_h1 200
	$(CXX) -std=c++17 -O2 -Wall -Wno-psabi -pthread $(INC) tests/t_cech_plane.cpp -o t_cech_plane
	./t_cech_plane 60
	$(CXX) -std=c++17 -O2 -Wall -Wno-psabi -pthread $(INC) tests/t_cech_dense.cpp -o t_cech_dense
	./t_cech_dense 12
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_cech3.cpp -o t_cech3
	./t_cech3 60
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_cechd.cpp -o t_cechd
	./t_cechd 6
	$(CXX) -std=c++17 -O2 -Wall -Wno-psabi -pthread $(INC) tests/t_cech_robust.cpp -o t_cech_robust
	./t_cech_robust 1200

test-rips-components: tests/t_rips_components.cpp tests/t_collapse_demand.cpp tests/t_h1_classes.cpp tests/t_h2_table.cpp tests/t_live.cpp $(HDR)
	$(CXX) -std=c++17 -O2 -pthread $(INC) $< -o t_rips_components
	./t_rips_components
	$(CXX) -std=c++17 -O2 -pthread $(INC) tests/t_collapse_demand.cpp -o t_collapse_demand
	./t_collapse_demand
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_h1_classes.cpp -o t_h1_classes
	./t_h1_classes
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_h2_table.cpp -o t_h2_table
	./t_h2_table
	$(CXX) -std=c++17 -O2 -Wall -pthread $(INC) tests/t_live.cpp -o t_live
	./t_live

# representative cycles against an independent definition-level checker (the Python module must be importable)
test-cycles: perseus
	PERSEUS=$(CURDIR)/perseus python3 tests/test_cycles.py

# the drop-in for ripser.py against ripser.py (needs the Python module, ripser, scipy, scikit-learn)
test-ripser:
	python3 tests/test_ripser_compat.py

# finite solvable groups: Anick resolution, integral homology, mod-p cohomology rings (closed forms, Kunneth,
# universal coefficients, HAP and Green-King ground truth)
test-pcgroup: tests/t_pcgroup.cpp $(HDR)
	$(CXX) -std=c++17 -O2 -Wall $(INC) tests/t_pcgroup.cpp -o t_pcgroup
	./t_pcgroup

.PHONY: examples test-cycles test-ripser
# every example in examples/ (command line and Python; the Python module must be importable)
examples: perseus
	PERSEUS=$(CURDIR)/perseus sh examples/run_all.sh

clean:
	rm -f perseus t_cech_robust t_cech3 t_rips_components t_collapse_demand t_h1_classes t_h2_table t_live t_cubical_morse t_bitcol t_cubical_planar t_chain t_magnitude t_laurent t_exact t_howell t_smith t_pcgroup
