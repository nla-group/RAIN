// This file is part of RAIN, released under the terms of the MIT license.

#include "SparseBlasWrapper.hpp"

namespace RKS
{
  // Helpers to convert old-style parameters to new Inspector-Executor API.
  static sparse_operation_t to_operation(char trans)
  {
    switch(trans) {
      case 'T': case 't': return SPARSE_OPERATION_TRANSPOSE;
      case 'C': case 'c': return SPARSE_OPERATION_CONJUGATE_TRANSPOSE;
      default:            return SPARSE_OPERATION_NON_TRANSPOSE;
    }
  }

  static struct matrix_descr to_descr(char matdescra[6])
  {
    struct matrix_descr d;
    switch(matdescra[0]) {
      case 'S': case 's': d.type = SPARSE_MATRIX_TYPE_SYMMETRIC;  break;
      case 'H': case 'h': d.type = SPARSE_MATRIX_TYPE_HERMITIAN;  break;
      case 'T': case 't': d.type = SPARSE_MATRIX_TYPE_TRIANGULAR; break;
      case 'D': case 'd': d.type = SPARSE_MATRIX_TYPE_DIAGONAL;   break;
      default:            d.type = SPARSE_MATRIX_TYPE_GENERAL;     break;
    }
    switch(matdescra[1]) {
      case 'U': case 'u': d.mode = SPARSE_FILL_MODE_UPPER; break;
      case 'L': case 'l': d.mode = SPARSE_FILL_MODE_LOWER; break;
      default:            d.mode = SPARSE_FILL_MODE_FULL;   break;
    }
    switch(matdescra[2]) {
      case 'U': case 'u': d.diag = SPARSE_DIAG_UNIT;     break;
      default:            d.diag = SPARSE_DIAG_NON_UNIT;  break;
    }
    return d;
  }

  static sparse_index_base_t to_indexing(char matdescra[6])
  {
    return (matdescra[3] == 'C' || matdescra[3] == 'c') ?
      SPARSE_INDEX_BASE_ZERO : SPARSE_INDEX_BASE_ONE;
  }

  // Performs y:= alpha*A*x + beta*y.
  template <> void mkl_csrmv
  (char trans, int m, int k, single alpha, char matdescra[6], 
   single* val, int* col, int* ptrb, int* ptre, 
   single* x, single beta, single* y)
  {
    sparse_matrix_t A;
    mkl_sparse_s_create_csr(&A, to_indexing(matdescra), m, k, ptrb, ptre, col, val);
    mkl_sparse_s_mv(to_operation(trans), alpha, A, to_descr(matdescra), x, beta, y);
    mkl_sparse_destroy(A);
  }
  
  template <> void mkl_csrmv
  (char trans, int m, int k, double alpha, char matdescra[6], 
   double* val, int* col, int* ptrb, int* ptre, 
   double* x, double beta, double* y)
  {
    sparse_matrix_t A;
    mkl_sparse_d_create_csr(&A, to_indexing(matdescra), m, k, ptrb, ptre, col, val);
    mkl_sparse_d_mv(to_operation(trans), alpha, A, to_descr(matdescra), x, beta, y);
    mkl_sparse_destroy(A);
  }
  
  template <> void mkl_csrmv
  (char trans, int m, int k, scmplx alpha, char matdescra[6], 
   scmplx* val, int* col, int* ptrb, int* ptre, 
   scmplx* x, scmplx beta, scmplx* y)
  {
    sparse_matrix_t A;
    mkl_sparse_c_create_csr(&A, to_indexing(matdescra), m, k, ptrb, ptre, col, val);
    mkl_sparse_c_mv(to_operation(trans), alpha, A, to_descr(matdescra), x, beta, y);
    mkl_sparse_destroy(A);
  }
  
  template <> void mkl_csrmv
  (char trans, int m, int k, dcmplx alpha, char matdescra[6], 
   dcmplx* val, int* col, int* ptrb, int* ptre, 
   dcmplx* x, dcmplx beta, dcmplx* y)
  {
    sparse_matrix_t A;
    mkl_sparse_z_create_csr(&A, to_indexing(matdescra), m, k, ptrb, ptre, col, val);
    mkl_sparse_z_mv(to_operation(trans), alpha, A, to_descr(matdescra), x, beta, y);
    mkl_sparse_destroy(A);
  }

  // Performs y := alpha*inv(A)*x.
  template <> void mkl_csrsv
  (char trans, int m, single alpha, char matdescra[6], 
   single* val, int* col, int* ptrb, int* ptre,
   single* x, single* y)
  {
    sparse_matrix_t A;
    mkl_sparse_s_create_csr(&A, to_indexing(matdescra), m, m, ptrb, ptre, col, val);
    mkl_sparse_s_trsv(to_operation(trans), alpha, A, to_descr(matdescra), x, y);
    mkl_sparse_destroy(A);
  }
  
  template <> void mkl_csrsv
  (char trans, int m, double alpha, char matdescra[6], 
   double* val, int* col, int* ptrb, int* ptre,
   double* x, double* y)
  {
    sparse_matrix_t A;
    mkl_sparse_d_create_csr(&A, to_indexing(matdescra), m, m, ptrb, ptre, col, val);
    mkl_sparse_d_trsv(to_operation(trans), alpha, A, to_descr(matdescra), x, y);
    mkl_sparse_destroy(A);
  }
    
  template <> void mkl_csrsv
  (char trans, int m, scmplx alpha, char matdescra[6], 
   scmplx* val, int* col, int* ptrb, int* ptre,
   scmplx* x, scmplx* y)
  {
    sparse_matrix_t A;
    mkl_sparse_c_create_csr(&A, to_indexing(matdescra), m, m, ptrb, ptre, col, val);
    mkl_sparse_c_trsv(to_operation(trans), alpha, A, to_descr(matdescra), x, y);
    mkl_sparse_destroy(A);
  }

  template <> void mkl_csrsv
  (char trans, int m, dcmplx alpha, char matdescra[6], 
   dcmplx* val, int* col, int* ptrb, int* ptre,
   dcmplx* x, dcmplx* y)
  {
    sparse_matrix_t A;
    mkl_sparse_z_create_csr(&A, to_indexing(matdescra), m, m, ptrb, ptre, col, val);
    mkl_sparse_z_trsv(to_operation(trans), alpha, A, to_descr(matdescra), x, y);
    mkl_sparse_destroy(A);
  }

  // Perform C := A+beta*op(B).
  template <> void mkl_csradd
  (char trans, int request, int sort, int m, int n, 
   single* a, int* ja, int* ia, single beta, 
   single* b, int* jb, int* ib, 
   single* c, int* jc, int* ic, int nzmax, int* info)
  { mkl_scsradd(&trans, &request, &sort, &m, &n, 
                a, ja, ia, &beta, b, jb, ib, c, jc, ic, &nzmax, info); }

  template <> void mkl_csradd
  (char trans, int request, int sort, int m, int n, 
   double* a, int* ja, int* ia, double beta, 
   double* b, int* jb, int* ib, 
   double* c, int* jc, int* ic, int nzmax, int* info)
  { mkl_dcsradd(&trans, &request, &sort, &m, &n, 
                a, ja, ia, &beta, b, jb, ib, c, jc, ic, &nzmax, info); }

  template <> void mkl_csradd
  (char trans, int request, int sort, int m, int n, 
   scmplx* a, int* ja, int* ia, scmplx beta, 
   scmplx* b, int* jb, int* ib, 
   scmplx* c, int* jc, int* ic, int nzmax, int* info)
  { mkl_ccsradd(&trans, &request, &sort, &m, &n, 
                a, ja, ia, &beta, b, jb, ib, c, jc, ic, &nzmax, info); }

  template <> void mkl_csradd
  (char trans, int request, int sort, int m, int n, 
   dcmplx* a, int* ja, int* ia, dcmplx beta, 
   dcmplx* b, int* jb, int* ib, 
   dcmplx* c, int* jc, int* ic, int nzmax, int* info)
  { mkl_zcsradd(&trans, &request, &sort, &m, &n, 
                a, ja, ia, &beta, b, jb, ib, c, jc, ic, &nzmax, info); }

} // namespace RKS
