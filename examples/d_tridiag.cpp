// This file is part of RAIN, released under the terms of the MIT license.
// Build with: make examples

#include <iostream>
#include <cstdio>
#include <cstdlib>
#include <getopt.h>

#include <complex>
#include <string>

#include "Types.hpp"
#include <omp.h>

#include "MKLCSRPencilFD.hpp"
#include "FOMPencil.hpp"
#include "InnerProduct.hpp"
#include "InternalData.hpp"
#include "RationalArnoldi.hpp"
#include "RAD.hpp"
#include "Utils.hpp"

using namespace std;
using namespace RKS;

int main(int argc, char *argv[])
{  
  int N = 1000, m = 8, mtype = 2;

  AbstractPencil<double>* inexact_pencil = NULL;
  MKLCSRPencilFD<double>* pencil = NULL;
  InnerProduct<double>*   ip     = NULL;
  
  double val[2*N-1];
  int    col[2*N-1];
  int    row[N+1];
  char   descr[7]  = "SUNFxx";

  double xi[m];

  double V[N*(m+1)];
  double K[m*(m+1)];
  double H[m*(m+1)];

  int param_pardiso[64];
  int param_arnoldi[32];

  for(int j = 0; j < N-1; ++j)
    {
      val[2*j]   =  2.0;
      val[2*j+1] = -1.0;
      col[2*j]   = j+1;
      col[2*j+1] = j+2;
      row[j]     = 2*j+1;
      V[j]       = 1.0;
    }

  val[2*N-2] = 2.0;
  col[2*N-2] = N;
  row[N-1]   = 2*N-1;
  row[N]     = 2*N;
  V[N-1]     = 1.0;

  pencil = new MKLCSRPencilFD<double>(N, mtype, val, col, row, descr);

  for(int j = 0; j < m; j+=2)
    {
      xi[j]   = -1.0-j;
      xi[j+1] = -1.0-j;
    }

  rational_arnoldi_init_param(param_arnoldi);

  ///////////////////////////
  // Run rational Arnoldi. //
  ///////////////////////////

  InternalData<double> data(m, omp_get_wtime);

  rational_arnoldi(*pencil, V, N, K, m+1, H, m+1, xi, m,
		   param_arnoldi, 0, ip, inexact_pencil, &data);
  
  cout << "% ";
  data.total_print();
  data.partial_print();

  /////////////////////
  // Check residual. //
  /////////////////////

  cout << endl;
  cout << "% || A V K - B V H ||_F / ( ||K||_F + || H ||_F ) = " 
       << rad_residual(*pencil, V, N, K, m+1, H, m+1, m) << endl;
  cout << "% || I - inner_product(V, V) ||_F                 = " 
       << orthonormality(N, m, V, N, ip) << endl;

  // print_matrix("K", m+1, m, K, m+1);
  // print_matrix("H", m+1, m, H, m+1);

  if(pencil != NULL) delete pencil;    
  if(ip     != NULL) delete ip;    

  return EXIT_SUCCESS;
}
