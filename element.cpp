#include "element.h"
#include "utility.h"

/***************************************************************************************************
 * void element::createElements()
 * This routine calls private methods to read mien and mrng file.
 **************************************************************************************************/
void element::createElements(setting* settings, node* nodes)
{
    // Initialize all private variables
    for (int i = 0; i < ne*nen; i++)
    {
        conn[i] = 0;
        M[i]    = 0.0;
        F[i]    = 0.0;
    }
    for (int i = 0; i < ne*nef;     i++)    FG[i]  = 0;
    for (int i = 0; i < ne*nen*nen; i++)    K[i]   = 0.0;

    // Start element operations
    readMien(settings);
    readMrng(settings);
    calculateJacobian(nodes);
    calculateElementMatrices(settings, nodes);
    applyBoundaryConditions(settings, nodes);

    return;
}


/***************************************************************************************************
 * void element::readMien()
 * This routine reads mien file.
 **************************************************************************************************/
void element::readMien(setting* settings)
{
    ifstream    file;           // file name obj
    string      dummy;          // dummy string to hold names
    char*       readStream;     // temperory var used for strings read from files

    dummy = settings->getMienFile();
    file.open(dummy.c_str(), ios::in|ios::binary|ios::ate);
    if (file.is_open()==false)
    {
        cout << "Unable to open file : " << dummy << endl;
        exit(0);
    }
    readStream = new char [nen*sizeof(int)];
    file.seekg (0, ios::beg);
    for(size_t i=0; i<ne; i++)
    {
        file.read (readStream, nen*sizeof(int));
        utility::swapBytes(readStream, nen, sizeof(int));
        for(int j=0; j<nen; j++)
            conn[i*nen+j] = *((int*)readStream+j)-1;
    }
    cout << "> File read is completed: " << dummy << endl;
    file.close();

    return;
}


/***************************************************************************************************
 * void element::readMrng()
 * This routine reads mrng file.
 **************************************************************************************************/
void element::readMrng(setting* settings)
{
    ifstream    file;           // file name obj
    string      dummy;          // dummy string to hold names
    char*       readStream;     // temperory var used for strings read from files

    dummy = settings->getMrngFile();
    file.open(dummy.c_str(), ios::in|ios::binary|ios::ate);
    if (file.is_open()==false)
    {
        cout << "Unable to open file : " << dummy << endl;
        exit(0);
    }
    readStream = new char [nef*sizeof(int)];
    file.seekg (0, ios::beg);
    for(size_t i=0; i<ne; i++)
    {
        file.read (readStream, nef*sizeof(int));
        utility::swapBytes(readStream, nef, sizeof(int));
        for(ptrdiff_t j=0; j<nef; j++)
            FG[i*nef+j] = *((int*)readStream+j);
    }
    cout << "> File read is completed: " << dummy << endl;
    file.close();

    return;
}


/***************************************************************************************************
 * void element::calculateJacobian()
 * This routine calculates the Jacobian determinant and derivatives for each GQP.
 **************************************************************************************************/
void element::calculateJacobian(node* nodes)
{
    double x[nen];      // x values for all the nodes of an element
    double y[nen];      // y values for all the nodes of an element

    double J[2][2];     // Jacobian matrix for an element
    double invJ[2][2];  // inverse of Jacobian matrix for an element

    for (size_t ie=0; ie<ne; ie++)
    {
        // collect element node coordinates in x[3] and y[3] matrices
        for (size_t ien=0; ien<nen; ien++)
        {
            x[ien] = nodes->getX(getConn(ie,ien));
            y[ien] = nodes->getY(getConn(ie,ien));
        }

        // for all GQ points detJ, dSDx[3] and dSdy[3] are determined.
        for (int p=0; p<nGQP; p++)
        {
            // Calculate Jacobian
            J[0][0] = getDSdKsi(p, 0)*x[0] + getDSdKsi(p, 1)*x[1] + getDSdKsi(p, 2)*x[2];
            J[0][1] = getDSdKsi(p, 0)*y[0] + getDSdKsi(p, 1)*y[1] + getDSdKsi(p, 2)*y[2];
            J[1][0] = getDSdEta(p, 0)*x[0] + getDSdEta(p, 1)*x[1] + getDSdEta(p, 2)*x[2];
            J[1][1] = getDSdEta(p, 0)*y[0] + getDSdEta(p, 1)*y[1] + getDSdEta(p, 2)*y[2];

            //Calculate determinant of Jacobian and store at quadrature point.
            setDetJ(ie, p, J[0][0]*J[1][1] - J[0][1]*J[1][0]);

            // Calculate inverse of Jacobian
            invJ[0][0] =  J[1][1]/getDetJ(ie, p);
            invJ[0][1] = -J[0][1]/getDetJ(ie, p);
            invJ[1][0] = -J[1][0]/getDetJ(ie, p);
            invJ[1][1] =  J[0][0]/getDetJ(ie, p);

            // Calculate dSdx and dSdy and store in element object
            setDSdx(ie, p, 0, invJ[0][0]*getDSdKsi(p, 0) + invJ[0][1]*getDSdEta(p, 0));
            setDSdx(ie, p, 1, invJ[0][0]*getDSdKsi(p, 1) + invJ[0][1]*getDSdEta(p, 1));
            setDSdx(ie, p, 2, invJ[0][0]*getDSdKsi(p, 2) + invJ[0][1]*getDSdEta(p, 2));
            setDSdy(ie, p, 0, invJ[1][0]*getDSdKsi(p, 0) + invJ[1][1]*getDSdEta(p, 0));
            setDSdy(ie, p, 1, invJ[1][0]*getDSdKsi(p, 1) + invJ[1][1]*getDSdEta(p, 1));
            setDSdy(ie, p, 2, invJ[1][0]*getDSdKsi(p, 2) + invJ[1][1]*getDSdEta(p, 2));
        }
    }

    return;
}


/***************************************************************************************************
 * void element::calculateElementMatrices()
 * This routine calculates element mass, stiffness and forcing matrices
 * as well as nodal mass.
 **************************************************************************************************/
void element::calculateElementMatrices(setting* settings, node* nodes)
{
    double D      = settings->getD();
    double source = settings->getSource();

    int myNode;     // temporary node number
    double totalM;  // Total mass 
    double totalDM; // Total diagonal mass

    // Allocate memory for temporary matrices
    double*  f = new double[nen];   // temporary forcing matrix
    double** m = new double*[nen];  // temporary mass matrix
    double** k = new double*[nen];  // temporary stiffness matrix
    for (int i = 0; i < nen; ++i)
    {
        m[i] = new double[nen];
        k[i] = new double[nen];
    }

    // Lets loop over all elements
    for (size_t ie=0; ie<ne; ie++)
    {
        // Init: Fill temporary matrices with zero
        for (int i = 0; i < nen; ++i)
        {
            f[i] = 0.0;
            for (int j = 0; j < nen; ++j)
            {
                m[i][j] = 0.0;
                k[i][j] = 0.0;
            }
        }

        // Init: Zero temporary mass variables
        totalM = 0.0;
        totalDM = 0.0;

        // Calculate the temporary m, k, f matrices
        for(int p=0; p<nGQP; p++)
        {
            for(int i=0; i<nen; i++)
            {
                for(int j=0; j<nen; j++)
                {
                    // Consistent mass matrix
                    m[i][j] +=  getS(p, i) * getS(p, j) * getDetJ(ie, p) * getWeight(p);

                    // Stiffness matrix
                    k[i][j] += D * getDetJ(ie, p) * getWeight(p) *
                                 (getDSdx(ie,p,i) * getDSdx(ie,p,j) + getDSdy(ie,p,i) * getDSdy(ie,p,j));
                }
            // Forcing matrix
            f[i] += source * getS(p,i) * getDetJ(ie,p) * getWeight(p);
            }
        }

        // For the explicit solution, it is necessary to have a diagonal mass matrix and for this,
        // lumping of the mass matrix is necessary. In order to lump the mass matrix, we first need to
        // calculate the total mass and the total diagonal mass:
        for(int i=0; i<nen; i++)
        {
            for(int j=0; j<nen; j++)
            {
                totalM = totalM + m[i][j];
                if (i==j)
                    totalDM = totalDM + m[i][j];
            }
        }

        // Now the diagonal lumping can be done
        for(int i=0; i<nen; i++)
        {
            for(int j=0; j<nen; j++)
            {
                if (i==j)
                    m[i][j] *= totalM / totalDM;
                else
                    m[i][j] = 0.0;
            }
        }

        //Total mass at each node is necessary for the calculations:
        for(int i=0; i<nen; i++)
        {
            myNode = getConn(ie, i);
            nodes->addMass(myNode, m[i][i]);
        }

        // At this point we have the necessary K, M, F matrices as a member of femSolver object.
        // They must be hard copied to the corresponding triElement variables.
        for(int i=0; i<nen; i++)
        {
            setF(ie, i, f[i]);
            setM(ie, i, m[i][i]);

            for(int j=0; j<nen; j++)
                setK(ie, i, j, k[i][j]);
        }
    }

    return;
}


/***************************************************************************************************
 * void element::applyBoundaryConditions()
 * Applies Drichlet and Neumann boundary conditions.
 **************************************************************************************************/
void element::applyBoundaryConditions(setting* settings, node* nodes)
{
    int iFG;            // Temporary int* for face group numbers
    int BCtype;         // Boundary condition type: Drichlet=1, Neumann=2, Robin=3
    double BCvalue1;
    double BCvalue2;
    int enl[2];         // edge node local
    int eng[2];         // edge node global
    double x[2];        // edge node x values
    double y[2];        // edge node y values
    double edgeLength;  // edge length
    double fact1, fact2;// BC factors for mixed BC (aL/3, aL/6)

    for (int ie = 0; ie < ne; ++ie)
    {
        for(int edge=0; edge<nef; edge++)
        {
            iFG = getFG(ie, edge);                          // Get face group number for an edge
            BCtype = settings->getBC(iFG)->getType();       // Get BC type for that face group
            BCvalue1 = settings->getBC(iFG)->getValue1();   // Get BC value 1 for that face group
            BCvalue2 = settings->getBC(iFG)->getValue2();   // Get BC value 2 for that face group

            // Determine the local node numbering for an edge
            if (nen == 3)
            {
                enl[0] = edgeNodesTri[edge][0];
                enl[1] = edgeNodesTri[edge][1];
            }
            else
            {
                cout << "Unsupported element type!" << endl;
                exit(0);
            }

            // INTERNAL FACE: nothing to do
            if(BCtype == 0)
            {
                // la la
            }

            // DRICHLET BC
            else if(BCtype == 1)
            {
                for(int node=0; node<2; node++)
                {
                    eng[node] = getConn(ie, enl[node]);     // Get global node number for selected node
                    nodes->setT(eng[node], BCvalue1);       // Set node temperature to BC Value 1
                    nodes->setBCtype(eng[node], 1);         // Set BC type to Type 1
                    setF(ie, enl[node], BCvalue1);          // Set RHS to BC Value 1
                    for(int col=0; col<3; col++)
                        setK(ie, enl[node], col, 0.0);      // Modify corresponding entries in 
                    setK(ie, enl[node],enl[node],1.0);      //   stiffness matrix
                }
            }

            // NEUMANN BC
            else if(BCtype == 2)
            {
                for(int node=0; node<2; node++)
                {
                    eng[node] = getConn(ie, enl[node]);
                    nodes->setBCtype(eng[node], 2);
                    x[node] = nodes->getX(eng[node]);
                    y[node] = nodes->getY(eng[node]);
                }
                edgeLength = sqrt(pow((x[0]-x[1]),2)+pow((y[0]-y[1]),2));
                addF(ie, enl[0], 0.5*BCvalue1*edgeLength);
                addF(ie, enl[1], 0.5*BCvalue1*edgeLength);
            }

            // ROBIN BC
            else if(BCtype == 3)
            {
                for(int node=0; node<2; node++)
                {
                    eng[node] = getConn(ie, enl[node]);
                    nodes->setBCtype(eng[node], 3);
                    x[node] = nodes->getX(eng[node]);
                    y[node] = nodes->getY(eng[node]);
                }
                edgeLength = sqrt(pow((x[0]-x[1]),2)+pow((y[0]-y[1]),2));
                addF(ie, enl[0], 0.5*BCvalue2*edgeLength);
                addF(ie, enl[1], 0.5*BCvalue2*edgeLength);
                fact1 = -BCvalue1 * edgeLength / 3.0;
                fact2 = -BCvalue1 * edgeLength / 6.0;
                addK(ie, enl[0], enl[0], fact1);
                addK(ie, enl[1], enl[1], fact1);
                addK(ie, enl[1], enl[0], fact2);
                addK(ie, enl[0], enl[1], fact2);
            }

            // It is not possible to have any other case.
            else
            {
                cout << endl << "Unsupported boundary condition type!!" << endl;
                cout << endl << BCtype << endl;
                exit(0);
            }
        }
    }

    return;
}
