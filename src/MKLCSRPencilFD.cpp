// This file is part of RAIN, released under the terms of the MIT license.

#include "MKLCSRPencilFD.hpp"

namespace RKS
{ 
  template<typename F>
  void MKLCSRPencilFD<F>::multiply(F eta, F rho, F* in, F* out)
  {
    if(rho != F(0.0))
      mkl_csrmv('N', this->size(), this->size(), rho,  this->descra, 
                this->vala, this->cola, this->rowa, &(this->rowa[1]), 
                in, F(0.0), out);    
     
    if(eta != F(0.0) && rho != F(0.0))
      mkl_csrmv('N', this->size(), this->size(), -eta,  this->descrb,
                this->valb, this->colb, this->rowb, &(this->rowb[1]), 
                in, F(1.0), out);  

    else if(eta != F(0.0) && rho == F(0.0))
      mkl_csrmv('N', this->size(), this->size(), -eta,  this->descrb,
                this->valb, this->colb, this->rowb, &(this->rowb[1]), 
                in, F(0.0), out);  
  }

  template<typename F>
  void MKLCSRPencilFD<F>::solve(F mu, F nu, F* in, F* out)
  {
    // Form C := nu*A - mu*B.
    if(mu != _mu || nu != _nu)
      { 
        _mu = mu;
        _nu = nu;

        form_c(_mu, _nu);

        _phase = 12;
      }
  
    // Get LU factorization.
    if(_phase != 33)
      {            
        pardiso(pt, &maxfct, &mnum, &mtype, &_phase,
                &N, valc, rowc, colc, 
                perm, &nrhs, iparm, &msglvl, in, out, &error);

        if(error != 0) EXIT_INT(error);

        _phase = 33;
      }

    // Perform backward/forward substitutions.
    pardiso(pt, &maxfct, &mnum, &mtype, &_phase,
            &N, valc, rowc, colc, 
            perm, &nrhs, iparm, &msglvl, in, out, &error);

    if(error != 0) EXIT_INT(error);
  
    return;
  }

  template<typename F>
  int MKLCSRPencilFD<F>::size() const {return N;}

  // The following routines provide pointer access to internal data 
  // representing A and/or B; the descriptor gets copied.
  template<typename F>
  void MKLCSRPencilFD<F>::get_a
  (F* val, int* col, int* row) const
  { val = vala; col = cola; row = rowa; }  

  template<typename F>
  void MKLCSRPencilFD<F>::get_a
  (F* val, int* col, int* row, char descr[6]) const
  { get_a(val, col, row); 
    memcpy(descr, descra, 6*sizeof(char)); }

  template<typename F>
  void MKLCSRPencilFD<F>::get_b
  (F* val, int* col, int* row) const
  { val = valb; col = colb; row = rowb; }
  
  template<typename F>
  void MKLCSRPencilFD<F>::get_b
  (F* val, int* col, int* row, char descr[6]) const
  { get_b(val, col, row); 
    memcpy(descr, descrb, 6*sizeof(char)); }

  template<typename F>
  void MKLCSRPencilFD<F>::set_a
  (F* val, int* col, int* row, char descr[6])
  { vala = val; cola = col; rowa = row;
    memcpy(descra, descr, 6*sizeof(char)); }
  
  template<typename F>
  void MKLCSRPencilFD<F>::set_b
  (F* val, int* col, int* row, char descr[6])
  { valb = val; colb = col; rowb = row;
    memcpy(descrb, descr, 6*sizeof(char)); }
  
  // Return number of elements stored in A or B, respectively.
  template<typename F>
  int MKLCSRPencilFD<F>::nnza() const 
  {return rowa != NULL ? rowa[N]-rowa[0] : -1;};

  template<typename F>
  int MKLCSRPencilFD<F>::nnzb() const 
  {return rowb != NULL ? rowb[N]-rowb[0] : -1;};

  // Allows to modify the internal parameter array for PARDISO.
  // The variable index is 1-based.
  template<typename F>
  int& MKLCSRPencilFD<F>::operator[] (int index) 
  { 
    if (index >= 1 && index <= 64) return iparm[index-1];
    else {EXIT_FL; return iparm[0];}
  }
  
  template<typename F>
  void MKLCSRPencilFD<F>::init(int _N, int _mt)
  {
    N = _N; 
    
    vala = NULL; cola = NULL; rowa = NULL;
    valb = NULL; colb = NULL; rowb = NULL;
    valc = NULL; colc = NULL; rowc = NULL; max_nnzc = 0;
    
    identity = 'n';
    
    mtype  = _mt;
    perm   = NULL;
    msglvl = 0;
    error  = 0;
    maxfct = mnum = nrhs = 1;
    for(int j = 0;  j < 64; ++j)
      pt[j] = NULL;
    
    // Need to verify if this needs to be allocated always or not.
    perm = (int*) malloc (N*sizeof(int)); 
    if(perm == NULL) EXIT_FL;          
    
    _mu = F(0.0);
    _nu = F(0.0);
    _phase = 0;
      return;
  }  

  template<typename F>
  MKLCSRPencilFD<F>::MKLCSRPencilFD
  (int _N, int _mt, 
   F* val, int* col, int* row, char descr[6])  
  {
    init(_N, _mt);
    set_a(val, col, row, descr);
    set_identity('b');
    pardisoinit(pt, &mtype, iparm);
    allocate_c();
  };
  
  template<typename F>
  MKLCSRPencilFD<F>::MKLCSRPencilFD
  (int _N, int _mt, 
   F* val, int* col, int* row, char descr[6], 
   int _iparm[64])    
  {
    init(_N, _mt);
    set_a(val, col, row, descr);
    set_identity('b');
    memcpy(iparm, _iparm, 64*sizeof(int));
    allocate_c();
  };
  
  template<typename F>
  MKLCSRPencilFD<F>::MKLCSRPencilFD
  (F* val, int* col, int* row, char descr[6],
   int _N, int _mt)
  {
    init(_N, _mt);
    set_identity('a');
    set_b(val, col, row, descr);
    pardisoinit(pt, &mtype, iparm);
    allocate_c();
  };
  
  template<typename F>
  MKLCSRPencilFD<F>::MKLCSRPencilFD
  (F* val, int* col, int* row, char descr[6],
   int _N, int _mt, 
   int _iparm[64])
  {
    init(_N, _mt);
    set_identity('a');
    set_b(val, col, row, descr);
    memcpy(iparm, _iparm, 64*sizeof(int));
    allocate_c();
  };
  
  
  template<typename F>
  MKLCSRPencilFD<F>::MKLCSRPencilFD
  (int _N, int _mt,
   F* val1, int* col1, int* row1, char descr1[6],
   F* val2, int* col2, int* row2, char descr2[6])
  {
    init(_N, _mt);
    set_a(val1, col1, row1, descr1);
    set_b(val2, col2, row2, descr2);
    pardisoinit(pt, &mtype, iparm);
    allocate_c();
  };

  template<typename F>
  MKLCSRPencilFD<F>::MKLCSRPencilFD
  (int _N, int _mt,
   F* val1, int* col1, int* row1, char descr1[6],
   F* val2, int* col2, int* row2, char descr2[6],
   int _iparm[64])
  {
    init(_N, _mt);
    set_a(val1, col1, row1, descr1);
    set_b(val2, col2, row2, descr2);
    memcpy(iparm, _iparm, 64*sizeof(int));
    allocate_c();
  };

  template<typename F>
  MKLCSRPencilFD<F>::~MKLCSRPencilFD()
  { 
    int phase = -1; 

    if(identity == 'a' || identity == 'A')
      {  
        if(vala != NULL) free(vala);
        if(rowa != NULL) free(rowa);
        //if(cola != NULL) free(cola);
      }

    if(identity == 'b' || identity == 'B')
      {  
        if(valb != NULL) free(valb);
        if(rowb != NULL) free(rowb);
        //if(colb != NULL) free(colb);
      }
   
    pardiso(pt, &maxfct, &mnum, &mtype, &phase,
            &N, valc, rowc, colc, 
            perm, &nrhs, iparm, &msglvl, NULL, NULL, &error);
  
    if(error != 0) EXIT_INT(error);
  
    if(valc != NULL) free(valc);
    if(colc != NULL) free(colc);
    if(rowc != NULL) free(rowc);
  
    if(perm != NULL) free(perm);
  }

  // Allocated maximal possible memory needed for the CSR representation 
  // of C := nu*A - mu*B, where A nad B are given.
  template<typename F>
  void MKLCSRPencilFD<F>::allocate_c()
  {
    int ca, cb;

    rowc = (int*) calloc (N+1, sizeof(int));
    if(rowc == NULL) EXIT_FL;

    for(int ir = 0; ir < N; ++ir)
      {
        ca = rowa[ir]-1;
        cb = rowb[ir]-1;

        while(ca < rowa[ir+1]-1 && cb < rowb[ir+1]-1)
          {
            if(cola[ca] < colb[cb])
              { max_nnzc += 1; ca++; }
            else if(cola[ca] > colb[cb])
              { max_nnzc += 1; cb++; }
            else
              { max_nnzc += 1; ca++; cb++; }
          }
      
        max_nnzc += (rowa[ir+1]-1-ca + rowb[ir+1]-1-cb);
      }
  
    colc = (int*) malloc (max_nnzc*sizeof(int));
    if(colc == NULL) EXIT_FL;
  
    valc = (F*) malloc (max_nnzc*sizeof(F));
    if(valc == NULL) EXIT_FL;
    
    return;
  }

  // Forms the C := nu*A - mu*B represented in CSR format assuming all the
  // needed memory is allocated.
  template<typename F>
  void MKLCSRPencilFD<F>::form_c(F mu, F nu)
  {
    int ca, cb, cc = 0;

    bool symm =  
      mtype != RealNonSymm &&
      mtype != ComplexNonSymm;

    rowc[0] = 1;
    // Need to set valc, colc and rowc. Memory is allocated.
    for(int ir = 0; ir < N; ++ir)
      {
        rowc[ir+1] = rowc[ir];

        ca = rowa[ir]-1;
        cb = rowb[ir]-1;

        while(ca < rowa[ir+1]-1 && cb < rowb[ir+1]-1)        
          if(cola[ca] < colb[cb])             
            if(nu*vala[ca] != F(0.0) || (symm && cola[ca] == ir+1))
              {
                valc[cc] =  nu*vala[ca]; 
                colc[cc] = cola[ca]; 
                rowc[ir+1] += 1; 
                ca++; cc++; 
              }
            else
              ca++;                 
          else if(cola[ca] > colb[cb])
            if(mu*valb[cb] != F(0.0) || (symm && colb[cb] == ir+1))
              { 
                valc[cc] = -mu*valb[cb]; 
                colc[cc] = colb[cb]; 
                rowc[ir+1] += 1; 
                cb++; cc++; 
              }
            else
              cb++;
          else
            if(nu*vala[ca]-mu*valb[cb]!=F(0.0) || (symm && cola[ca]==ir+1))
              { 
                valc[cc] =  nu*vala[ca] - mu*valb[cb]; 
                colc[cc] = cola[ca]; 
                rowc[ir+1] += 1; 
                ca++; cb++; cc++; 
              }
            else
              {
                ca++; cb++;
              }        

        while(ca < rowa[ir+1]-1)
          if(nu*vala[ca] != F(0.0) || (symm && cola[ca] == ir+1))
            {
              valc[cc] =  nu*vala[ca];
              colc[cc] = cola[ca];
              rowc[ir+1] += 1;
              ca++; cc++;
            }
          else
            ca++;

        while(cb < rowb[ir+1]-1)
          if(mu*valb[cb] != F(0.0) || (symm && colb[cb] == ir+1))
            {
              valc[cc] = -mu*valb[cb];
              colc[cc] = colb[cb];
              rowc[ir+1] += 1;
              cb++; cc++;
            }
          else
            cb++;
      }

    return;
  }

  // Set A or B to identity matrix.
  template<typename F>
  void MKLCSRPencilFD<F>::set_identity(char mat)
  {
    F*   val = NULL;
    int* col = NULL;
    int* row = NULL;
    char*  descr = NULL;

    if(mat == 'a' || mat == 'A') 
      { val = vala; col = cola; row = rowa; descr = descra; };
    if(mat == 'b' || mat == 'B') 
      { val = valb; col = colb; row = rowb; descr = descrb; };

    if(val != NULL || col != NULL || row != NULL) 
      EXIT_STR("MKLCSRPencilFD<F>::set_identity failed.");

    val = (F*)       malloc (sizeof(F)*N);
    row = (int*) malloc (sizeof(int)*(N+1));
    /*col = (int*) malloc (sizeof(int)*N);*/

    if(val == NULL || /*col == NULL ||*/ row == NULL) 
      EXIT_STR("MKLCSRPencilFD<F>::set_identity failed (malloc).");

    strcpy(descr, "DLUF ");
    for(int j = 0; j < N; ++j)
      {
        val[j] = F(1.0);
        row[j] = /*col[j] =*/ j+1;
      }
    row[N] = N+1;

    col = row; /* Added for the overlap. */

    if(mat == 'a' || mat == 'A') 
      { vala = val; cola = col; rowa = row; 
        memcpy(descra, descr, 6*sizeof(char)); };
    if(mat == 'b' || mat == 'B') 
      { valb = val; colb = col; rowb = row; 
        memcpy(descrb, descr, 6*sizeof(char)); }; 

    identity = mat;
  }
  
  // Explicit instantiations.
  template class MKLCSRPencilFD<single>;
  template class MKLCSRPencilFD<double>;
  template class MKLCSRPencilFD<scmplx>;
  template class MKLCSRPencilFD<dcmplx>;

} // namespace RKS
