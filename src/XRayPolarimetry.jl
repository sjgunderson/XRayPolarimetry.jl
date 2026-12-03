module XRayPolarimetry

import FITSFiles
import SpectralFitting as SF

export load_ixpe, ConstantPolarization, LinearPolarization, PowerLawPolarization
export build_ixpe_problem, ixpe_model, update_ixpe_models!, plot_stokes

include("data.jl")
include("models.jl")
include("fit-problem.jl")
include("plotting.jl")

end
