#include "solver.h"

/***************************************************************************************************
 * void femSolver::solve()
 * Driver routine for the femSolver
***************************************************************************************************/
void femSolver::solve()
{
    explicitSolver();

    cout << endl << "Total execution time is " << fixed << (float)clock()/CLOCKS_PER_SEC 
                 << " seconds." << endl;

    return;
}


/***************************************************************************************************
 * void femSolver::explicitSolver()
 * This routine solves the equation system using explicit integration.
***************************************************************************************************/
void femSolver::explicitSolver()
{
    int ne        = stngs->getNe();     // number of elements
    int nn        = stngs->getNn();     // number of nodes
    int nen       = elems->getNen();    // Number of element nodes
    int nts       = stngs->getNIter();  // number of time steps from input file
    double dT     = stngs->getDt();     // time step size from input file
    double mass;                        // nodal mass
    double Tnew;                        // New temperature value
    double RMSerror;                    // RMS error
    double* M;                          // pointer to element mass matrix
    double* F;                          // pointer to element forcing vector
    double* K;                          // pointer to element stiffness matrix

    int* conn  = new int[nen];          // connectivity of selected element
    double* T  = new double[nen];       // temporary array for current values of temperature
    double* MT = new double[nn];        // accumulated RHS

    for (int its = 0; its < nts; ++its)
    {
        // Clear RHS vecor
        for (int in = 0; in < nn; ++in) MT[in] = 0.0;

        // First, loop over elements to calculate the contributions to right hand side.
        for (int ie = 0; ie < ne; ++ie)
        {
            M = elems->getMptr(ie);
            F = elems->getFptr(ie);
            K = elems->getKptr(ie);

            // Collect connectivity and temperature values for selected element
            for (int ien = 0; ien < nen; ien++)
            {
                conn[ien] = elems->getConn(ie, ien);
                T[ien]    = nodes->getT(conn[ien]);
            }

            // Calculate conntribution of each element to nodal RHS
            MT[conn[0]] += M[0]*T[0] + dT*(F[0]-(K[0]*T[0]+K[1]*T[1]+K[2]*T[2]));
            MT[conn[1]] += M[1]*T[1] + dT*(F[1]-(K[3]*T[0]+K[4]*T[1]+K[5]*T[2]));
            MT[conn[2]] += M[2]*T[2] + dT*(F[2]-(K[6]*T[0]+K[7]*T[1]+K[8]*T[2]));
        }

        // Now, loop over nodes to calculate the new temperatures
        RMSerror = 0.0;
        for (int in = 0; in < nn; in++)
        {
            if (nodes->getBCtype(in) != 1)
            {
                mass = nodes->getMass(in);
                Tnew = MT[in]/mass;
                RMSerror = RMSerror + pow(nodes->getT(in)-Tnew, 2);
                nodes->setT(in, Tnew);
            }
        }
        RMSerror = sqrt(RMSerror/nn);

        if(its%1000==0)
            cout << fixed      << "Time step : " << its << '\t'
                 << scientific << "RMS Error : "  << RMSerror << endl;

    }

    return;
}

