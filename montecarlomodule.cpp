#include <Python.h>
#include <numpy/arrayobject.h>
#include "montecarlo.hpp" 

extern "C"
{
    PyObject *simulatePy(PyObject *self, PyObject *args, PyObject *keywds)
    {
        Py_Initialize();
        _import_array();
        double g, mu_s;
        static char *kwlist[] = {"g", "mu_s", NULL};
        PyArg_ParseTupleAndKeywords(args, keywds, "dd", kwlist, &g, &mu_s);

        Detector detector(Vector(1, 0), 0.1);
        Results res = simulate(g, mu_s, detector);

        // Convert res.tcspc to a numpy array
        int *tcspc_data;
        npy_intp tcspc_length = res.tcspc.size();
        tcspc_data = (int *)malloc(tcspc_length * sizeof(int));
        npy_intp tcspc_dims[1] = {tcspc_length};
        for (std::size_t i = 0; i < tcspc_length; ++i)
        {
            tcspc_data[i] = res.tcspc[i];
        }
        PyObject *tcspc_obj = PyArray_SimpleNewFromData(1, tcspc_dims, NPY_INT, (void *)tcspc_data);
        PyArray_ENABLEFLAGS((PyArrayObject*)tcspc_obj, NPY_ARRAY_OWNDATA);
        // Convert res.cos_angle to a numpy array
        int *cos_angle_data;
        npy_intp cos_angle_length = res.cos_angle.size();
        cos_angle_data = (int *)malloc(cos_angle_length * sizeof(int));
        npy_intp cos_angle_dims[1] = {cos_angle_length};
        for (std::size_t i = 0; i < cos_angle_length; ++i)
        {
            cos_angle_data[i] = res.cos_angle[i];
        }
        PyObject *cos_angle_obj = PyArray_SimpleNewFromData(1, cos_angle_dims, NPY_INT, (void *)cos_angle_data);
        PyArray_ENABLEFLAGS((PyArrayObject*)cos_angle_obj, NPY_ARRAY_OWNDATA);

        // Convert res.dl to a numpy array
        int *dl_data;
        npy_intp dl_length = res.dl.size();
        dl_data = (int *)malloc(dl_length * sizeof(int));
        npy_intp dl_dims[1] = {dl_length};
        for (std::size_t i = 0; i < dl_length; ++i)
        {
            dl_data[i] = res.dl[i];
        }
        PyObject *dl_obj = PyArray_SimpleNewFromData(1, dl_dims, NPY_INT, (void *)dl_data);
        PyArray_ENABLEFLAGS((PyArrayObject*)dl_obj, NPY_ARRAY_OWNDATA);
        // Convert res.photons_z_t_position to a numpy array
        PyObject* photons_list = PyList_New(res.photons_z_t_position.size());

        for (std::size_t i = 0; i < res.photons_z_t_position.size(); ++i) {
            const auto& photon_track = res.photons_z_t_position[i];
            npy_intp dims[2] = {static_cast<npy_intp>(photon_track.size()), 2};

            double* track_data = (double*)malloc(photon_track.size() * 2 * sizeof(double));
            for (std::size_t j = 0; j < photon_track.size(); ++j) {
                track_data[j * 2 + 0] = photon_track[j][0];  // z
                track_data[j * 2 + 1] = photon_track[j][1];  // t
            }

            PyObject* track_array = PyArray_SimpleNewFromData(2, dims, NPY_DOUBLE, (void*)track_data);
            PyArray_ENABLEFLAGS((PyArrayObject*)track_array, NPY_ARRAY_OWNDATA);

            PyList_SetItem(photons_list, i, track_array);  // Steals reference
        }



        //PyObject* photons_obj = PyArray_SimpleNewFromData(3, dims, NPY_DOUBLE, (void*)photons_data);
        //PyArray_ENABLEFLAGS((PyArrayObject*)photons_obj, NPY_ARRAY_OWNDATA);
        
        PyObject *result = PyTuple_Pack(4, cos_angle_obj, tcspc_obj, dl_obj, photons_list);
        return result;
    }

    static PyMethodDef PyFunctionMethods[] =
        {
            {"simulate", (PyCFunction)(void (*)(void))simulatePy, METH_VARARGS | METH_KEYWORDS, "docstring"},
            {NULL, NULL}};

    static struct PyModuleDef functionmodule =
        {
            PyModuleDef_HEAD_INIT, "montecarlomodule", "montecarlomodule", -1, PyFunctionMethods};

    PyMODINIT_FUNC PyInit_montecarlomodule(void)
    {
        return PyModule_Create(&functionmodule);
    }

} // extern "C"

