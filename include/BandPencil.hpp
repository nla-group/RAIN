// This file is part of RAIN, released under the terms of the MIT license.

#ifndef MKLCSRPENCILFD_HEADER
#define MKLCSRPENCILFD_HEADER

#include <string.h>

#include "Types.hpp"
#include "AbstractPencil.hpp"
#include "BlasWrapper.hpp"
#include "SparseBlasWrapper.hpp"

namespace RKS
{ 
  enum BandType { Gneral,  
                  HPD };

  // Instance of AbstractPencil representing a general band pencil (A, B)
  // built on top of MKL's Sparse BLAS and PARDISO. The matrices A and B are 
  // represented in CSR format with 1-based indexing. For each row, stored 
  // matrix values have to be ordered increasingly by column index.
  template<typename F>
  class BandPencilFD : public AbstractPencil<F>
  {
  public:
    // Minimal interface to be satisfied for AbstractPencil.
    void multiply(F eta, F rho, F* in, F* out);
    void solve(F mu, F nu, F* in, F* out);
    int  size() const;


  private: 
    void init(int _N, int _mt);
    void set_identity(char mat);
    void allocate_c();
    void form_c(F mu, F nu);  

  private:
    int  N; 

    F*  A;
    int kla, kua, lda;

    F*  B;
    int klb, kub, ldb;

    F*  C;
    int klc, kuc, ldc;

    bool _lu;
    F _mu, _nu;   

    BandType type;

    // For BandSolver.
    int* ipiv;
  };

} // namespace RKS

#endif // MKLCSRPENCILFD_HEADER
