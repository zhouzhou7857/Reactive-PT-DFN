/*
 * LinearSystem.cpp
 *
 *  Created on: Jul 24, 2013
 *      Author: roubinet
 */

#include "LinearSystem.h"

#include <iostream>
#include <vector>
#include <umfpack.h>

using namespace std;

// return the solution x of the linear system Ax = b (A = mat_syst, b = vect_syst and x = vect_sol)
ublas_vector LinearSystemSolving(ublas_matrix mat_syst, ublas_vector vect_syst){

	// 1. Variables definition
	int Ny = static_cast<int>(vect_syst.size());
	ublas_vector X(Ny);
	for (int i=0;i<Ny;i++){
		X(i)=0.0;
	}

	// function implemented for 2D matrix
	if (mat_syst.size2()==vect_syst.size() && mat_syst.size1()==vect_syst.size()){
		mat_syst.complete_index1_data();
		std::vector<int> Ti;
		std::vector<int> Tj;
		std::vector<double> Tx;
		Ti.reserve(mat_syst.nnz());
		Tj.reserve(mat_syst.nnz());
		Tx.reserve(mat_syst.nnz());

		for (ublas_matrix::const_iterator1 it1 = mat_syst.begin1(); it1 != mat_syst.end1(); ++it1){
			for (ublas_matrix::const_iterator2 it2 = it1.begin(); it2 != it1.end(); ++it2){
				Ti.push_back(static_cast<int>(it2.index1()));
				Tj.push_back(static_cast<int>(it2.index2()));
				Tx.push_back(*it2);
			}
		}

		int nz = static_cast<int>(Tx.size());
		std::vector<int> Ap(Ny+1,0);
		std::vector<int> Ai(nz,0);
		std::vector<double> Ax(nz,0.0);
		int status = umfpack_di_triplet_to_col(Ny,Ny,nz,Ti.data(),Tj.data(),Tx.data(),Ap.data(),Ai.data(),Ax.data(),NULL);
		if (status!=UMFPACK_OK){
			cout << "WARNING in LinearSystemSolving (LinearSystem.cpp): umfpack_di_triplet_to_col failed with status " << status << endl;
			return X;
		}

		void* Symbolic = NULL;
		void* Numeric = NULL;
		status = umfpack_di_symbolic(Ny,Ny,Ap.data(),Ai.data(),Ax.data(),&Symbolic,NULL,NULL);
		if (status!=UMFPACK_OK){
			cout << "WARNING in LinearSystemSolving (LinearSystem.cpp): umfpack_di_symbolic failed with status " << status << endl;
			return X;
		}
		status = umfpack_di_numeric(Ap.data(),Ai.data(),Ax.data(),Symbolic,&Numeric,NULL,NULL);
		umfpack_di_free_symbolic(&Symbolic);
		if (status!=UMFPACK_OK){
			cout << "WARNING in LinearSystemSolving (LinearSystem.cpp): umfpack_di_numeric failed with status " << status << endl;
			return X;
		}

		std::vector<double> B(Ny,0.0);
		std::vector<double> Xraw(Ny,0.0);
		for (int i=0;i<Ny;i++){
			B[i]=vect_syst(i);
		}
		status = umfpack_di_solve(UMFPACK_A,Ap.data(),Ai.data(),Ax.data(),Xraw.data(),B.data(),Numeric,NULL,NULL);
		umfpack_di_free_numeric(&Numeric);
		if (status!=UMFPACK_OK){
			cout << "WARNING in LinearSystemSolving (LinearSystem.cpp): umfpack_di_solve failed with status " << status << endl;
			return X;
		}
		for (int i=0;i<Ny;i++){
			X(i)=Xraw[i];
		}
	}
	else{cout << "WARNING in LinearSystemSolving (LinearSystem.cpp): system not well defined" << endl;}

	return X;
}
