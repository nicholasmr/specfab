# N. M. Rathmann <rathmann@nbi.ku.dk> and D. A. Lilien, 2019-

### Compiler

COMPILER=gfortran -ffree-line-length-none -m64 -Wall -fPIC -Wno-integer-division -Wno-unused-dummy-argument
# -mcmodel=medium might be needed if L>20 truncation is sought
OPTS=-O2 -mcmodel=small -lm -llapack -lblas
OPTSNETCDF=-lnetcdff -I/usr/include -L/usr/lib 

PYVERS=3
#PYVERS=3.8 3.9 3.10 3.11 3.12 3.13 3.14

F2PY_VERBOSE=--quiet

### Paths 

PATHSPECFABPY=specfabpy
PATHTEST=../tests

### Modules

SPECFAB=specfab
CONSTANTS=constants
TENPROD=tensorprod
IRREP=irrep
REDUCED=reducedrep
STATE=state
MOMENTS=moments
KINEMATICS=kinematics
DYNAMICS=dynamics
MEMORY=memory
VISCOPLASTIC=viscoplastic
ELASTIC=elastic
WAVEPROP=waveprop
GOLF=golf

### Lists

DEPLESS=$(CONSTANTS).o $(TENPROD).o $(IRREP).o
WITHDEPS=$(STATE).o $(REDUCED).o $(MOMENTS).o $(KINEMATICS).o $(DYNAMICS).o $(VISCOPLASTIC).o $(ELASTIC).o $(WAVEPROP).o $(GOLF).o $(MEMORY).o

OBJCORE=$(DEPLESS) $(WITHDEPS)
SRCCORE=$(OBJCORE:.o=.f90)

### Collect all lists

OBJALL=$(SPECFAB).o   $(OBJCORE)
SRCALL=$(SPECFAB).f90 $(SRCCORE)

### CASES ###

all: specfabpy

# Linux and Mac
install: specfabpy
	#python3 setup.py install --user # old
	python3 -m pip install --user .
	# alternative on mac, run: pip3 install .

devinstall: specfabpy
	python3 setup-dev.py install --user

# Firedrake/icepack docker enviroment
icepack: specfabpy
	@echo "*** Alternatively: pip3 install specfabpy ***"
	pip3 install cmasher tabulate termcolor cartopy scipy
	python3 setup.py install
	#pip3 install . 
	
### Python interface (f2py)

# Fortran modules (non-private parts) exposed in the python package specfabpy
PYMODS=$(CONSTANTS) $(IRREP) $(STATE) $(MOMENTS) $(DYNAMICS) $(KINEMATICS) $(VISCOPLASTIC) $(ELASTIC) $(WAVEPROP) $(TENPROD) $(REDUCED) $(MEMORY) $(GOLF)

# Routines tagged "! nopy" on their function/subroutine line (src/*.f90, no subdirectories) are not wrapped by f2py
F2PYSKIP := $(shell awk 'tolower($$0) ~ /^[ \t]*([a-z0-9_(),=* \t]*[ \t])?(function|subroutine)[ \t]+[a-z0-9_]+/ && tolower($$0) !~ /^[ \t]*end/ && tolower($$0) ~ /![ \t]*nopy([^a-z0-9_]|$$)/ { l = tolower($$0); match(l, /(function|subroutine)[ \t]+[a-z0-9_]+/); s = substr($$0, RSTART, RLENGTH); sub(/^[A-Za-z]+[ \t]+/, "", s); print s }' *.f90)

print-skip:
	@echo "F2PYSKIP=$(F2PYSKIP)"

# Name of the compiled extension inside the python package (private; accessed via specfabpy/__init__.py)
F2PYEXT=_specfab
	
specfabpy: $(SPECFAB).o
	@echo "*** Archiving objects into $(PWD)/libspecfab.a";
	rm -f $(PWD)/libspecfab.a;
	ar rcs $(PWD)/libspecfab.a $(OBJALL);
	for pyver in $(PYVERS); do \
		rm -f $(F2PYEXT).pyf; \
		python$$pyver -m numpy.f2py $(F2PY_VERBOSE) --no-lower -m $(F2PYEXT) -h $(F2PYEXT).pyf $(PYMODS:=.f90) skip: $(F2PYSKIP) :; \
		python$$pyver -m numpy.f2py -lm -llapack -lblas -lspecfab -I$(PWD) -I$(PWD)/include -L$(PWD) $(OBJALL) -c $(F2PYEXT).pyf --f90flags="-ffree-line-length-none -mcmodel=small" $(F2PY_VERBOSE); \
	done
	@echo "*** Moving python *.so modules to src/$(PATHSPECFABPY)"
	@mv -f $(F2PYEXT).cpython* $(PATHSPECFABPY)/

### Cleaning

clear:
	rm -f $(SPECFAB).o $(SPECFAB).mod *.so *.pyf $(PATHSPECFABPY)/*.so
	rm -f -r build/lib

clean: clear
	rm -f *.o *.mod *.so libspecfab.a

### Tests

PYTESTS = $(PATHTEST)/*.py
TESTLOG = $(PATHTEST)/tests.log
CPASS   = \033[38;5;28m
CFAIL   = \033[38;5;124m
CRESET  = \033[0m

tests:
	@np=0; nf=0; : > $(TESTLOG); \
	for t in $(PYTESTS); do \
		echo "===== $$t" >> $(TESTLOG); \
		if ( cd $$(dirname $$t) && python3 $$(basename $$t) ) >> $(TESTLOG) 2>&1; \
		then np=$$((np+1)); printf "  $(CPASS)%-8s$(CRESET) %s\n" PASSED $$t; \
		else nf=$$((nf+1)); printf "  $(CFAIL)%-8s$(CRESET) %s\n" FAILED $$t; fi; \
	done; \
	if [ $$nf -eq 0 ]; then printf "$(CPASS)All %i tests passed$(CRESET)\n" $$np; \
	else printf "$(CFAIL)%i of %i tests failed$(CRESET) (see $(TESTLOG))\n" $$nf $$((np+nf)); exit 1; fi

### Top level objects

.PHONY: tests 
#specfabpy

lib$(SPECFAB).so: $(SRCALL) $(OBJALL)
	$(COMPILER) $(OPTS) -shared $(SRCALL) -o $@

$(SPECFAB).o: $(SPECFAB).f90 $(OBJCORE)
	$(COMPILER) $(OPTS) -c $<

$(DEPLESS): %.o: %.f90
	$(COMPILER) $(OPTS) -c $<
	
### Modules with dependencies

$(STATE).o: $(STATE).f90 $(CONSTANTS).o $(MOMENTS).o
	$(COMPILER) $(OPTS) -c $<

$(REDUCED).o: $(REDUCED).f90 $(CONSTANTS).o $(DYNAMICS).o
	$(COMPILER) $(OPTS) -c $<

$(MOMENTS).o: $(MOMENTS).f90 $(CONSTANTS).o $(TENPROD).o $(IRREP).o
	$(COMPILER) $(OPTS) -c $(MOMENTS).f90

$(KINEMATICS).o: $(KINEMATICS).f90 $(CONSTANTS).o $(TENPROD).o $(IRREP).o 
	$(COMPILER) $(OPTS) -c $<

$(DYNAMICS).o: $(DYNAMICS).f90 $(CONSTANTS).o $(TENPROD).o $(STATE).o
	$(COMPILER) $(OPTS) -c $<
	
$(MEMORY).o: $(MEMORY).f90 $(CONSTANTS).o $(STATE).o $(DYNAMICS).o $(REDUCED).o
	$(COMPILER) $(OPTS) -c $<
	
$(VISCOPLASTIC).o: $(VISCOPLASTIC).f90 $(CONSTANTS).o $(TENPROD).o $(IRREP).o $(MOMENTS).o 
	$(COMPILER) $(OPTS) -c $<

$(ELASTIC).o: $(ELASTIC).f90 $(CONSTANTS).o $(TENPROD).o $(MOMENTS).o
	$(COMPILER) $(OPTS) -c $<

$(WAVEPROP).o: $(WAVEPROP).f90 $(CONSTANTS).o $(TENPROD).o $(MOMENTS).o $(IRREP).o $(STATE).o $(ELASTIC).o
	$(COMPILER) $(OPTS) -c $<

$(GOLF).o: $(GOLF).f90 $(CONSTANTS).o $(IRREP).o $(VISCOPLASTIC).o 
	$(COMPILER) $(OPTS) -c $<

