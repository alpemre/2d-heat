#ifndef POSTPROCESSOR_H_
#define POSTPROCESSOR_H_

#include "node.h"
#include "element.h"

#include <vtkCellArray.h>
#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkIntArray.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkCellData.h>
#include <vtkDataSetMapper.h>
#include <vtkXMLDataSetWriter.h>
#include <vtkSmartPointer.h>
#include <vtkXMLUnstructuredGridReader.h>
#include <vtkXMLUnstructuredGridWriter.h>
#include <vtkUnstructuredGrid.h>

class postProcessor
{
    private:
        // VARIABLES
        double minT;       // min value of the Temperature field
        double maxT;       // max value of the Temperature field

        // METHODS
        void evaluateLimits(setting*, node*);
        void vtkVisualization(setting*, node*, element*);
    protected:

    public:
        void postProcessorControl(setting*, node*, element*);
};


#endif /* POSTPROCESSOR_H_ */
