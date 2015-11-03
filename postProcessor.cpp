#include "postProcessor.h"

//==================================================================================================
// preProcessorControl
//==================================================================================================

void postProcessor::postProcessorControl(setting* stngs, node* nodes, element* elems)
{
    cout << endl;
    cout << "====== Post-processing ======================================================" << endl;

    evaluateLimits(stngs, nodes);
    vtkVisualization(stngs, nodes, elems);

    return;
}

//==================================================================================================
// Evaluates the maximum and minimum temperatures in the field
//==================================================================================================
void postProcessor::evaluateLimits(setting* stngs, node* nodes)
{
    int nn = stngs->getNn();
    double T;
    minT = std::numeric_limits<double>::max();
    maxT = std::numeric_limits<double>::min();

    for (int i = 0; i < nn; i++)
    {
        T = nodes->getT(i);
            if(T < minT)
                minT = T;
            if(T > maxT)
                maxT = T;
    }
    cout << "Tmin = " << minT << endl;
    cout << "Tmax = " << maxT << endl;

    return;
}

//==================================================================================================
// Main visualization function
//==================================================================================================
void postProcessor::vtkVisualization(setting* stngs, node* nodes, element* elems)
{
    int nn  = stngs->getNn();
    int ne  = stngs->getNe();
    int nen = elems->getNen();
    string dummy;

//  Create a VTK unstructured grid 
    vtkSmartPointer<vtkUnstructuredGrid> grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints> nodePoints     = vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkDoubleArray> coords    = vtkSmartPointer<vtkDoubleArray>::New();
    coords->SetNumberOfComponents(3);
    coords->SetNumberOfTuples(nn);

//  Populate node coordinates
    for (int i = 0; i < nn; i++) 
    {
        double tuple[3] = {nodes->getX(i), nodes->getY(i), 0.0};
        coords->SetTupleValue(i, tuple);
    }

    nodePoints->SetData(coords);
    grid->SetPoints(nodePoints);

//  Populate cell connectivity
    vtkIdType pts[nenTri];
    for (int ie = 0; ie < ne; ie++)
    {
        for (int ien = 0; ien < nen; ien++)
        {
            pts[ien] = elems->getConn(ie, ien);
        }
        grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
    }

//  Assign scalar value
    vtkDoubleArray* temperature = vtkDoubleArray::New();
    temperature->SetName("temperature");
    temperature->SetArray(nodes->getTptr(), nn, 1);
    grid->GetPointData()->AddArray(temperature);

//  Create writer
    vtkSmartPointer<vtkXMLUnstructuredGridWriter> writer = vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();
    dummy = stngs->getTitle();
    dummy.append(".vtu");
    writer->SetFileName(dummy.c_str());
    #if VTK_MAJOR_VERSION <= 5
        writer->SetInput(grid);
    #else
        writer->SetInputData(grid);
    #endif

//  Write :)
    writer->Write();

    return;
}
