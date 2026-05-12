CC    = icpx
MPICC = mpicxx

CCOPTS    = -I${MKLROOT}/include -Iinclude -fPIC
LINK      = -L${MKLROOT}/lib/intel64 -lmkl_intel_lp64 -lmkl_core -lmkl_sequential -lpthread -ldl 

CCOPTS-MT = -I${MKLROOT}/include -Iinclude -fPIC
LINK-MT   = -L${MKLROOT}/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -ldl 

LIB_SEQ_NAME    = librks.so
LIB_SEQ-MT_NAME = librks-mt.so

LIB_PAR_NAME    = libprks.so
LIB_PAR-MT_NAME = libprks-mt.so

MKDIR_P = mkdir -p
.PHONY: obj_dir 

all: obj_dir seq seq-mt par par-mt

obj_dir:
	${MKDIR_P} obj/ lib/

SEQ = obj/BlasWrapper.o \
	obj/LapackWrapper.o \
	obj/SparseBlasWrapper.o \
	obj/InnerProduct.o \
	obj/FOMPencil.o \
	obj/RAD.o \
	obj/Utils.o \
	obj/ContinuationPair.o \
	obj/SeqTemplates.o \
	obj/InternalData.o \
	obj/DiagMatrix.o \
	obj/MKLCSRPencilFD.o \
	obj/RationalArnoldi.o 

SEQ-MT = obj/BlasWrapper-mt.o \
	obj/LapackWrapper-mt.o \
	obj/SparseBlasWrapper-mt.o \
	obj/InnerProduct-mt.o \
	obj/FOMPencil-mt.o \
	obj/RAD-mt.o \
	obj/Utils-mt.o \
	obj/ContinuationPair-mt.o \
	obj/SeqTemplates-mt.o \
	obj/InternalData-mt.o \
	obj/DiagMatrix-mt.o \
	obj/MKLCSRPencilFD-mt.o \
	obj/RationalArnoldi-mt.o 


PAR = obj/pBlasWrapper.o \
	obj/pLapackWrapper.o \
	obj/pSparseBlasWrapper.o \
	obj/pInnerProduct.o \
	obj/pFOMPencil.o \
	obj/pRAD.o \
	obj/pUtils.o \
	obj/pContinuationPair.o \
	obj/pSeqTemplates.o \
	obj/pInternalData.o \
	obj/pDiagMatrix.o \
	obj/pMKLCSRPencilFD.o \
	obj/pRationalArnoldi.o \
	obj/pParTemplates.o \
	obj/pPRationalArnoldi.o 

PAR-MT = obj/pBlasWrapper-mt.o \
	obj/pLapackWrapper-mt.o \
	obj/pSparseBlasWrapper-mt.o \
	obj/pInnerProduct-mt.o \
	obj/pFOMPencil-mt.o \
	obj/pRAD-mt.o \
	obj/pUtils-mt.o \
	obj/pContinuationPair-mt.o \
	obj/pSeqTemplates-mt.o \
	obj/pInternalData-mt.o \
	obj/pDiagMatrix-mt.o \
	obj/pMKLCSRPencilFD-mt.o \
	obj/pRationalArnoldi-mt.o \
	obj/pParTemplates-mt.o \
	obj/pPRationalArnoldi-mt.o 

seq: $(SEQ)
	$(CC) -shared -Wl,-soname,$(LIB_SEQ_NAME) -o lib/$(LIB_SEQ_NAME)  $(SEQ) $(LINK)

seq-mt: $(SEQ-MT)
	$(CC) -shared -Wl,-soname,$(LIB_SEQ-MT_NAME) -o lib/$(LIB_SEQ-MT_NAME)  $(SEQ-MT) $(LINK-MT)

par: $(PAR)
	$(MPICC) -shared -Wl,-soname,$(LIB_PAR_NAME) -o lib/$(LIB_PAR_NAME)  $(PAR) $(LINK)

par-mt: $(PAR-MT)
	$(MPICC) -shared -Wl,-soname,$(LIB_PAR-MT_NAME) -o lib/$(LIB_PAR-MT_NAME)  $(PAR-MT) $(LINK-MT)

obj/%.o : src/%.cpp
	$(CC) $(CCOPTS) -O3 -o $@ -c $<

obj/%-mt.o : src/%.cpp
	$(CC) $(CCOPTS-MT) -O3 -o $@ -c $<

obj/p%.o : src/%.cpp
	$(MPICC) $(CCOPTS) -O3 -o $@ -c $<

obj/p%-mt.o : src/%.cpp
	$(MPICC) $(CCOPTS-MT) -O3 -o $@ -c $<

EXRPATH = -Wl,-rpath,'$$ORIGIN/../lib'

examples: seq seq-mt par par-mt
	$(CC) $(CCOPTS) -qopenmp -O3 -o examples/d_tridiag.o -c examples/d_tridiag.cpp
	$(CC) -qopenmp -O3 examples/d_tridiag.o -Llib -lrks $(LINK) $(EXRPATH) -o examples/d_tridiag
	$(CC) $(CCOPTS-MT) -qopenmp -O3 -o examples/d_tridiag-mt.o -c examples/d_tridiag.cpp
	$(CC) -qopenmp -O3 examples/d_tridiag-mt.o -Llib -lrks-mt $(LINK-MT) $(EXRPATH) -o examples/d_tridiag_mt
	$(MPICC) $(CCOPTS) -fopenmp -O3 -o examples/pd_tridiag.o -c examples/pd_tridiag.cpp
	$(MPICC) -fopenmp -O3 examples/pd_tridiag.o -Llib -lprks $(LINK) $(EXRPATH) -o examples/pd_tridiag
	$(MPICC) $(CCOPTS-MT) -fopenmp -O3 -o examples/pd_tridiag-mt.o -c examples/pd_tridiag.cpp
	$(MPICC) -fopenmp -O3 examples/pd_tridiag-mt.o -Llib -lprks-mt $(LINK-MT) $(EXRPATH) -o examples/pd_tridiag_mt

clean:
	rm -f obj/*.o examples/*.o examples/d_tridiag examples/d_tridiag_mt examples/pd_tridiag examples/pd_tridiag_mt
