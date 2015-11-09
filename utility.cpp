#include "utility.h"

namespace utility
{

    /***********************************************************************************************
    void swapBytes(char* array, int nelem, int elsize)
    ************************************************************************************************
    Byte swapping for endianness.
    ***********************************************************************************************/
    void swapBytes (char *array, int nelem, int elsize)
    {
    register int sizet, sizem, i, j;
    char *bytea, *byteb;
    sizet = elsize;
        sizem = sizet - 1;
    bytea = new char [sizet];
        byteb = new char [sizet];
    for (i = 0; i < nelem; i++)
        {
        memcpy((void *)bytea, (void *)(array+i*sizet), sizet);
        for (j = 0; j < sizet; j++) 
                byteb[j] = bytea[sizem - j];
        memcpy((void *)(array+i*sizet), (void *)byteb, sizet);
    }
    free(bytea); 
        free(byteb);

    return;
    }

    /***********************************************************************************************
    void quickSort()
    ************************************************************************************************
    Necessary while forming of the local connectivity array. 
    ***********************************************************************************************/
    void quickSort(int* arr, int* index, int left, int right)
    {
        int i = left, j = right;
        int tmp, tmpIndex;
        int pivot = arr[(left + right) / 2];

        /* partition */
        while (i <= j) 
        {
            while (arr[i] < pivot)
                i++;
            while (arr[j] > pivot)
                j--;
            if (i <= j)
            {
                tmp = arr[i];		tmpIndex = index[i];
                arr[i] = arr[j];	index[i] = index[j];
                arr[j] = tmp;		index[j] = tmpIndex;
                i++;
                j--;
            }
        };

        /* recursion */
        if (left < j)
            quickSort(arr, index, left, j);
        if (i < right)
            quickSort(arr, index, i, right);
        
        return;
    }

}
