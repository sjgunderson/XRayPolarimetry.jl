module XRayPolarimetry

import SpectralFitting as SF
using LinearAlgebra: mul!
using SparseArrays: SparseMatrixCSC, sparse

export IXPEFiles, IXPEObservation, load_ixpe, ConstantPolarization, ixpe_problem
export fitted_polarization, stokes_predictions

include("data.jl")
include("fitting.jl")

end
