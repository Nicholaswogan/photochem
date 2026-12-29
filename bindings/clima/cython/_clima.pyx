from numpy cimport ndarray, uint8_t
from libc.stdint cimport uintptr_t
from libcpp cimport bool as cbool
from cpython.object cimport PyObject_GenericSetAttr
import numpy as np
import ctypes as ct
import os
import photochem_clima_data

DEF S_STR_LEN = 20;
DEF ERR_LEN = 1024;

include "futils.pyx"
include "RTChannel.pyx"
include "ClimaRadtranWrk.pyx"
include "Radtran.pyx"
include "AdiabatClimate.pyx"
include "RCE.pyx"

# utils
cdef pystring2cstring(str pystring):
  # Add a null C character and convert to bytes.
  cdef bytes cstring = (pystring+'\0').encode('utf-8')
  return cstring

cdef c2stringarr(ndarray c_str_arr, int str_len, int arr_len):  
  bs = c_str_arr[:-1].tobytes()
  return [bs[i:i+str_len].decode().strip() for i in range(0, str_len*arr_len, str_len)]

cdef list2cstring(list arr, int str_len):
  arr_c = np.zeros(len(arr)*str_len + 1, 'S1')
  for i in range(len(arr)):
    if len(arr[i]) > str_len:
          raise ClimaException('A list entry exceeds the supported string length.')
    arr_c[i*str_len:(i+1)*str_len] = b' '
    arr_c[i*str_len:i*str_len+len(arr[i])] = np.array([elem.encode('utf-8') for elem in arr[i]])
  return arr_c

class ClimaException(Exception):
    """Error reported by the compiled Clima model or its Python wrapper."""

# Keep these public selectors synchronized with the authoritative constants in
# ``src/clima/clima_adiabat.f90``.
RCE_SOLVE_HYBRJ_ONLY = 1
RCE_SOLVE_PTC_THEN_HYBRJ = 2
RCE_SOLVE_HYBRJ_THEN_PTC_THEN_HYBRJ = 3
