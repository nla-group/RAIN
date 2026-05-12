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
#include "PRationalArnoldi.hpp"
#include "RAD.hpp"
#include "Utils.hpp"

using namespace std;
using namespace RKS;

int main(int argc, char *argv[])
{
  MPI_Init(&argc, &argv);
  
  int N = 20, m = 8, mtype = 2;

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


  int p, rank, ncycle;

  if(MPI_Comm_size(MPI_COMM_WORLD, &p)    != MPI_SUCCESS) MPI_FILE_LINE;
  if(MPI_Comm_rank(MPI_COMM_WORLD, &rank) != MPI_SUCCESS) MPI_FILE_LINE;  
  ncycle = ceil(((double)m)/p);  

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
      xi[j+1] = -2.0-j;
    }

  rational_arnoldi_init_param(param_arnoldi);
  param_arnoldi[Orth] = MGS;
  param_arnoldi[Reorth] = 1;
  param_arnoldi[Strategy] = Last;  

  ///////////////////////////
  // Run rational Arnoldi. //
  ///////////////////////////

  InternalData<double> data(m, MPI_Wtime);

  MPI_Barrier(MPI_COMM_WORLD);

  p_rational_arnoldi(*pencil, V, N, K, m+1, H, m+1, xi, m, MPI_COMM_WORLD,
                     param_arnoldi, 0, ip, inexact_pencil, &data);

  if(rank == 0)
    {
      cout << "% ";
      data.total_print();
      data.partial_print(6, m, p);
    }
  
  // size_t n3 = (m+1)*(m+1);
  // size_t n4 = m*m;

  // double* R   = (double*) malloc (n3*sizeof(double));
  // double* T   = (double*) malloc (n4*sizeof(double));
  // double* eta = (double*) malloc ( m*sizeof(double));
  // double* rho = (double*) malloc ( m*sizeof(double));
  // double* mu  = (double*) malloc ( m*sizeof(double));
  // double* nu  = (double*) malloc ( m*sizeof(double));

  // // Bcast data.
  // ncycle = ceil(((double)m)/p);    
  // data.get_data(R, T, eta, rho, mu, nu);
  
  // for(int i = 0; i < ncycle; i++)        
  //   for(int j = 0; j < p; ++j)
  //     {
  //       MPI_Bcast(R+(m+1)*(i*p + j + 1), i*p + j + 2,
  //                 MPI_GetDataType<double>(), j, MPI_COMM_WORLD);
  //       MPI_Bcast(T+m*(i*p + j), i*p + j + 1,
  //                 MPI_GetDataType<double>(), j, MPI_COMM_WORLD);
  //       MPI_Bcast(eta + i*p+j, 1, MPI_GetDataType<double>(), j, MPI_COMM_WORLD);
  //       MPI_Bcast(rho + i*p+j, 1, MPI_GetDataType<double>(), j, MPI_COMM_WORLD);
  //       MPI_Bcast(mu  + i*p+j, 1, MPI_GetDataType<double>(), j, MPI_COMM_WORLD);
  //       MPI_Bcast(nu  + i*p+j, 1, MPI_GetDataType<double>(), j, MPI_COMM_WORLD);
  //     }                
  
  /////////////////////
  // Check residual. //
  /////////////////////

  if(rank == 0)
    {
      cout << endl;
      cout << "% || A V K - B V H ||_F / ( ||K||_F + || H ||_F ) = " 
           << rad_residual(*pencil, V, N, K, m+1, H, m+1, m) << endl;

      cout << "% || I - inner_product(V, V) ||_F                 = " 
	     << orthonormality(N, m, V, N, ip) << endl;
    }

  if(pencil != NULL) delete pencil;    
  if(ip     != NULL) delete ip;    

  MPI_Finalize();
  return EXIT_SUCCESS;
}
